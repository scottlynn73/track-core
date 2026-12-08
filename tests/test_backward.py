# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""Back trajectories on synthetic meteorology: exact upwind displacement,
forward-backward round trips, NaN after arrival, and the well-mixed check for
backward particles with turbulence.

Run with pytest, or without it: python tests/run_tests.py backward
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

import synthetic as syn

R_EARTH = 6371000.0


def _one(calc, lat, lon, h, t, mode):
    return calc.calculate_single_particle({"lat": lat, "lon": lon, "height": h, "emission_time": t}, mode=mode)


def _many(calc, lat, lon, heights, t, mode):
    df = pd.DataFrame({"lat": lat, "lon": lon, "height": heights, "emission_time": float(t)})
    return calc._integrate(df, mode=mode)


def test_back_trajectory_goes_exactly_upwind():
    """Uniform wind (5, 2) m/s: a back trajectory arriving at hour 8 starts
    8 h upwind, has no positions after its arrival, and the forward
    trajectory from its start arrives back at the point."""
    arrays = syn.met(nt=13, u=5.0, v=2.0)
    calc = syn.calculator(arrays, hours=13)
    lat, lon = 27.0, 53.0
    back = _one(calc, lat, lon, 500.0, 8.0, "backward")
    assert np.allclose(back[8], [lat, lon, 500.0], atol=1e-9), back[8]
    assert np.isnan(back[9:]).all(), "positions after the arrival time"
    dy = -2.0 * 8 * 3600.0
    dx = -5.0 * 8 * 3600.0
    lat0 = lat + math.degrees(dy / R_EARTH)
    lon0 = lon + math.degrees(dx / (R_EARTH * math.cos(math.radians(0.5 * (lat + lat0)))))
    assert abs(back[0, 0] - lat0) < 2e-3 and abs(back[0, 1] - lon0) < 2e-3, (back[0], lat0, lon0)
    assert abs(back[0, 2] - 500.0) < 1e-6, "no vertical motion: height must not change"
    fwd = _one(calc, float(back[0, 0]), float(back[0, 1]), 500.0, 0.0, "forward")
    # 144 km path: the round trip closes to well under 0.1 % (the integration error)
    assert abs(fwd[8, 0] - lat) < 1e-3 and abs(fwd[8, 1] - lon) < 1e-3, (fwd[8], lat, lon)


def test_back_trajectory_round_trip_in_sheared_rotating_flow():
    """Wind that turns with latitude and changes with height and time: back
    then forward returns to the start within the integration error."""
    arrays = syn.met(nt=13, ny=121, nx=121, lat0=21.0, lon0=47.0, u=0.0, v=0.0)
    nt, nz, ny, nx1 = arrays["u"].shape
    jj = np.arange(ny)[None, None, :, None]
    kk = np.arange(nz)[None, :, None, None]
    tt = np.arange(nt)[:, None, None, None]
    arrays["u"] = np.ascontiguousarray((4.0 + 0.03 * (jj - ny / 2) + 0.15 * kk + 0.1 * tt + 0 * np.arange(nx1)).astype(np.float32))
    ny1 = arrays["v"].shape[2]
    ii = np.arange(arrays["v"].shape[3])[None, None, None, :]
    arrays["v"] = np.ascontiguousarray((1.5 - 0.03 * (ii - nx1 / 2) + 0 * np.arange(ny1)[None, None, :, None]
                                         + 0 * kk + 0 * tt).astype(np.float32))
    assert arrays["v"].shape[0] == nt and arrays["u"].shape[0] == nt
    calc = syn.calculator(arrays, hours=13)
    for h in (100.0, 900.0, 2500.0):
        back = _one(calc, 27.0, 53.0, h, 12.0, "backward")
        assert np.isfinite(back[0]).all(), f"left the domain from {h} m"
        fwd = _one(calc, float(back[0, 0]), float(back[0, 1]), float(back[0, 2]), 0.0, "forward")
        err_km = R_EARTH / 1000.0 * math.radians(math.hypot(fwd[12, 0] - 27.0,
                                                            (fwd[12, 1] - 53.0) * math.cos(math.radians(27.0))))
        path_km = sum(R_EARTH / 1000.0 * math.radians(math.hypot(back[t + 1, 0] - back[t, 0],
                      (back[t + 1, 1] - back[t, 1]) * math.cos(math.radians(27.0)))) for t in range(12))
        assert err_km < 0.005 * path_km, (h, err_km, path_km)


def test_backward_particles_stay_well_mixed():
    """Particles spread evenly through the boundary layer must stay evenly
    spread below its top when run backward, in convective and in stable
    conditions, and must leave it at the same rate as forward particles (the
    drift terms keep their sign; Flesch et al. 1995). Some particles overshoot
    the top into the entrainment layer in either direction: that is the
    forward scheme's behaviour, and the backward run must reproduce it."""
    rng = np.random.default_rng(3)
    for name, kw in (("convective", dict(hfx=200.0, ust=0.3)), ("stable", dict(hfx=-20.0, ust=0.25))):
        arrays = syn.met(nt=7, u=0.0, v=0.0, pblh=1000.0, **kw)
        calc = syn.calculator(arrays, hours=7, turb=1.0, dt_minutes=10)
        # the turbulent layer runs to the top of the entrainment zone (engine change, CORE_EDITS)
        from track_core.trajectory_utils import ZI_SCALE
        zi = 1000.0 * ZI_SCALE
        h0 = rng.uniform(1.0, zi - 1.0, 6000)
        zb = _many(calc, 27.0, 53.0, h0, 6.0, "backward")[:, 0, 2]
        zf = _many(calc, 27.0, 53.0, h0, 0.0, "forward")[:, 6, 2]
        above_b, above_f = np.mean(zb > zi), np.mean(zf > zi)
        assert abs(above_b - above_f) < 0.03, (name, above_b, above_f)
        inside = zb[(zb >= 0) & (zb <= zi)]
        counts, _ = np.histogram(inside, bins=5, range=(0.0, zi))
        expect = len(inside) / 5
        assert np.all(np.abs(counts - expect) < 0.1 * expect), (name, counts)


def test_backward_spread_matches_forward():
    """In horizontally uniform turbulence a backward ensemble spreads as fast
    as a forward one."""
    arrays = syn.met(nt=7, u=0.0, v=0.0, pblh=1000.0, hfx=150.0, ust=0.3)
    calc = syn.calculator(arrays, hours=7, turb=1.0, dt_minutes=10)
    h0 = np.full(4000, 300.0)
    back = _many(calc, 27.0, 53.0, h0, 6.0, "backward")[:, 0]
    fwd = _many(calc, 27.0, 53.0, h0, 0.0, "forward")[:, 6]
    sb, sf = np.nanstd(back[:, 1]), np.nanstd(fwd[:, 1])
    assert abs(sb / sf - 1.0) < 0.1, (sb, sf)
    zb, zf = np.nanmean(back[:, 2]), np.nanmean(fwd[:, 2])
    assert abs(zb - zf) < 60.0, (zb, zf)


def test_unknown_mode_refused():
    calc = syn.calculator(syn.met(nt=4), hours=4)
    try:
        _one(calc, 27.0, 53.0, 100.0, 2.0, "sideways")
    except ValueError as e:
        assert "backward" in str(e)
    else:
        raise AssertionError("an unknown mode should be refused")
