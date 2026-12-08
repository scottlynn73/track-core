# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""Regression tests on real WRF files (skipped when the files are absent):
trajectory mode and single-pollutant dispersion must reproduce the stored
reference exactly; consecutive WRF files must read
as one record identical to the single files."""

from __future__ import annotations

import os

import platform

import numpy as np

# The reference was made on x86-64 Linux. Other CPUs (Apple ARM) differ in the last bits (~4e-9 deg),
# so there the comparison allows that; the reference itself is
# exact on x86-64.
_X86 = platform.machine() in ("x86_64", "AMD64")
_RTOL = 1e-12 if _X86 else 1e-6


def _equal(a, b, equal_nan=True):
    if _X86:
        return np.array_equal(a, b, equal_nan=equal_nan)
    return np.array_equal(np.isnan(a), np.isnan(b)) and np.allclose(a, b, rtol=0, atol=1e-6, equal_nan=True)

import wrf_cases as W
from track_core import dispersion as D
from track_core.dispersion_run import run_dispersion
from track_core.particle_flow_calculator import ParticleFlowCalculator, load_wrf_arrays, wrf_file_plan


def _have(*paths):
    ok = all(os.path.exists(p) for p in paths)
    if not ok:
        print("    (skipped: WRF file or reference not found)")
    return ok


def test_trajectory_and_dispersion_match_reference():
    if not _have(W.WRF_FILE, W.REFERENCE):
        return
    ref = np.load(W.REFERENCE)
    calc = ParticleFlowCalculator(W.WRF_FILE, np.arange(W.HOURS, dtype=float), 1.0, 30)
    W.seed()
    traj, _ = calc.calculate_all_particles(W.schedule())
    assert _equal(traj, ref["traj"], equal_nan=True), "trajectory mode changed"
    for tag, kw in W.pollutant_specs():
        setup = D.DispersionSetup([D.Pollutant(**kw)], apportion=False)
        W.seed()
        run = run_dispersion(calc, setup, dict(W.GRID), schedule=W.schedule(), emission_frequency=1.0)
        r = run.result
        assert _equal(run.trajectories, ref[f"{tag}_traj"], equal_nan=True), f"{tag}: trajectories changed"
        assert _equal(run.mass_fraction, ref[f"{tag}_mass"], equal_nan=True), f"{tag}: masses changed"
        for key, new in (("conc", r.concentration[0]), ("dry", r.dry_deposition[0]), ("wet", r.wet_deposition[0])):
            old = ref[f"{tag}_{key}"]
            assert np.allclose(new, old, rtol=_RTOL, atol=0), (tag, key, np.abs(new - old).max())


def test_consecutive_files_read_as_one_record():
    if not _have(*W.WRF_PAIR):
        return
    files, slices, times = wrf_file_plan(list(reversed(W.WRF_PAIR)))
    assert files == W.WRF_PAIR and len(times) == 48
    assert times[0] == "2026-03-26_00:00:00" and times[-1] == "2026-03-27_23:00:00"
    both = load_wrf_arrays(W.WRF_PAIR)
    for k, f in enumerate(W.WRF_PAIR):
        one = load_wrf_arrays(f)
        for key in ("u", "v", "w", "z3d", "theta", "pblh", "ust", "linv"):
            assert np.array_equal(both[key][24 * k:24 * (k + 1)], one[key]), (f, key)
        assert np.array_equal(both["lat2d"], one["lat2d"])
    # A 30-hour run crossing midnight works on the pair.
    calc = ParticleFlowCalculator(W.WRF_PAIR, np.arange(30, dtype=float), 1.0, 30)
    traj, _ = calc.calculate_all_particles(W.schedule())
    assert np.isfinite(traj[:, 29]).any()


def test_files_with_a_gap_are_refused():
    if not _have(W.WRF_FILE, W.WRF_PAIR[0]):
        return
    try:
        wrf_file_plan([W.WRF_FILE, W.WRF_PAIR[0]])
    except ValueError as e:
        assert "hourly without gaps" in str(e)
    else:
        raise AssertionError("expected a gap error")


def test_schedule_config_keeps_the_callers_releases(tmp_path):
    """config 'schedule' (sources built by the caller): each release at its own
    time and count, forward and, as arrival times, backward; times outside the run are refused."""
    if not _have(W.WRF_FILE):
        return
    from track_core.particle_emission import EmissionSchedule, EmissionSource
    from track_core.run import _run_simulation

    def sched():
        s = EmissionSchedule()
        s.add_source(EmissionSource(lat=24.5, lon=54.5, height=0.0, height_top=800.0, name="cell", emission_times=[5.7],
                                    emission_counts=[13], area=(24.45, 24.55, 54.45, 54.55)))
        return s

    common = dict(config="schedule", wrf_file=W.WRF_FILE, hours=8, noise=1.0, particles_per_source=1,
                  emission_frequency=1, release_start_hour=0, release_end_hour=0, dt_minutes=10, point_csv="",
                  grid_csv="", height_m=10.0, output_prefix="s", output_dir=str(tmp_path),
                  clicked_lat=None, clicked_lon=None)
    for direction in ("forward", "backward"):
        out = _run_simulation(**common, direction=direction, schedule=sched())
        traj, t_span, df = ParticleFlowCalculator.load_trajectories(out.trajectory_npz)
        assert len(df) == 13 and np.allclose(df["emission_time"], 5.7), direction
        assert (df["height"] >= 0).all() and (df["height"] <= 800).all()
        assert df["lat"].between(24.45, 24.55).all() and df["lon"].between(54.45, 54.55).all()
        fin = np.isfinite(traj[:, :, 0]).any(axis=0)
        # forward: positions from hour 6 on; backward: from hour 5 back to 0
        assert (fin[6:].all() and not fin[:6].any()) if direction == "forward" else (fin[:6].all() and not fin[6:].any())
    try:
        _run_simulation(**common, direction="forward", schedule=EmissionSchedule([EmissionSource(
            lat=24.5, lon=54.5, height=10.0, name="late", emission_times=[9.0], emission_counts=[5])]))
    except ValueError as e:
        assert "outside the run's hours" in str(e)
    else:
        raise AssertionError("a release after the last hour was accepted")
