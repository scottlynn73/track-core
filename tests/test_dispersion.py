# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""Dispersion-mode tests on synthetic meteorology (exact answers): settling,
advection, mass budgets, decay, wet / dry removal, conversion, per-source
results, area sources, resuspension, dust emission, plume rise, statistics,
receptors and export.

Run with pytest, or without it: python tests/run_tests.py
"""

from __future__ import annotations

import math
import os
import tempfile

import numpy as np

import synthetic as syn
from track_core import dispersion as D
from track_core.dispersion_run import DustSource, run_dispersion
from track_core.particle_emission import EmissionSchedule, EmissionSource
from track_core import wesely as W
from track_core.trajectory_utils import (
    MFP_STP, MU_AIR, PRANDTL_NEUTRAL, RHO_STP, _air_density, _drag_correction, _settling,
)

KG = "kg"


def _schedule(sources, hours):
    s = EmissionSchedule()
    for src in sources:
        s.add_source(src)
    return s


def _source(name="S1", lat=26.0, lon=51.0, height=10.0, n=50, times=(0.0,), **kw):
    return EmissionSource(lat=lat, lon=lon, height=height, name=name, emission_rate=n,
                          emission_times=list(times), **kw)


def _grid(**kw):
    g = dict(center_lat=27.0, center_lon=53.0, spacing=0.1, span_lat=6.0, span_lon=6.0,
             level_tops=[20000.0], average_hours=1.0)
    g.update(kw)
    return g


def _run(arrays, pollutants, sources, hours=12, turb=0.0, conversions=(), apportion=True, resusp=0.0,
         freq=1.0, dust=None, **gridkw):
    calc = syn.calculator(arrays, hours=hours, turb=turb)
    setup = D.DispersionSetup(pollutants=list(pollutants), conversions=list(conversions), apportion=apportion,
                              resuspension_factor=resusp)
    return run_dispersion(calc, setup, _grid(**gridkw), schedule=_schedule(sources, hours) if sources else None,
                          emission_frequency=freq, dust=dust)


def _grid_mass(result, arr_name="conc"):
    """Mass in the grid per period (concentration x volume), per pollutant."""
    area = D.cell_areas(result.lats, result.lats[1] - result.lats[0])[:, None]
    depth = np.diff(np.concatenate([[0.0], result.level_tops]))
    c = result.concentration  # (npol, nper, nlev, ny, nx)
    return (c * area * depth[None, None, :, None, None]).sum(axis=(2, 3, 4))


def _dep_mass(result, which):
    area = D.cell_areas(result.lats, result.lats[1] - result.lats[0])[:, None]
    arr = {"dry": result.dry_deposition, "wet": result.wet_deposition}[which]
    return (arr * area).sum(axis=(1, 2, 3))




# ---------------------------------------------------------------------------
# Settling
# ---------------------------------------------------------------------------

def test_settling_small_particles_are_hysplit_stokes():
    for d_um, rho in ((1.0, 1000.0), (10.0, 2500.0), (20.0, 2650.0)):
        d = d_um * 1e-6
        cc = 1.0 + 2.0 * MFP_STP / d * (1.26 + 0.4 * math.exp(-1.1 * d / (2.0 * MFP_STP)))
        vg = d * d * 9.81 * (rho - RHO_STP) / (18.0 * MU_AIR)
        vs, c = _settling(d, rho, 1.0, RHO_STP)
        assert abs(vs - vg * cc) <= 1e-12 * vg * cc, (d_um, vs, vg * cc)
        assert abs(c - cc) < 1e-12
    # 10 µm at 2.5 g/cm3 in air at 0 C, 1 atm: 0.7737 cm/s by hand.
    assert abs(_settling(10e-6, 2500.0, 1.0, RHO_STP)[0] * 100 - 0.77373) < 1e-5


def test_settling_large_particles_continuous_and_drag_law():
    ds = np.arange(1.0, 300.0, 0.05) * 1e-6
    v = np.array([_settling(d, 2650.0, 1.0, RHO_STP)[0] for d in ds])
    assert np.all(np.diff(v) > 0), "settling velocity must grow with size"
    # No jump where the non-Stokes correction starts (Re = 0.1): neighbouring
    # sizes differ by no more than the d^2 growth of Stokes settling.
    ratio = v[1:] / v[:-1]
    stokes_ratio = (ds[1:] / ds[:-1]) ** 2
    assert np.all(ratio <= stokes_ratio * (1 + 1e-9))
    assert np.all(ratio >= 1.0)
    # Against the full sphere drag law (Ganser, sphericity 1) solved directly.
    for d in (60e-6, 100e-6, 200e-6):
        rho_p = 2650.0
        cc = 1.0 + 2.0 * MFP_STP / d * (1.26 + 0.4 * math.exp(-1.1 * d / (2.0 * MFP_STP)))
        lo, hi = 1e-6, 10.0
        for _ in range(200):  # bisection on the force balance
            vm = 0.5 * (lo + hi)
            re = RHO_STP * vm * d / MU_AIR
            drag = 3 * math.pi * MU_AIR * d * vm * _drag_correction(re) / cc
            weight = math.pi / 6 * d ** 3 * (rho_p - RHO_STP) * 9.81
            lo, hi = (vm, hi) if drag < weight else (lo, vm)
        v_full = 0.5 * (lo + hi)
        v_model = _settling(d, rho_p, 1.0, RHO_STP)[0]
        assert abs(v_model / v_full - 1) < 0.03, (d, v_model, v_full)


# ---------------------------------------------------------------------------
# Transport and budgets
# ---------------------------------------------------------------------------

def test_mean_wind_advection_exact():
    arrays = syn.met(u=5.0)
    run = _run(arrays, [D.Pollutant(units=KG)], [_source(n=1)], hours=7)
    traj = run.trajectories[0]
    lat = traj[0, 0]
    expect = 51.0 + 5.0 * 6 * 3600 * 180.0 / (math.pi * 6371000.0 * math.cos(math.radians(lat)))
    assert abs(traj[6, 1] - expect) < 1e-6, (traj[6, 1], expect)
    assert abs(traj[6, 0] - 26.0) < 1e-9


def test_gas_mass_in_grid_equals_released_mass():
    arrays = syn.met(u=4.0, v=1.0)
    hours = 10
    run = _run(arrays, [D.Pollutant(units=KG, emission_rate=2.0)],
               [_source(n=40, times=[float(t) for t in range(6)])], hours=hours, turb=1.0)
    m = _grid_mass(run.result)[0]
    expect = np.minimum(np.arange(1, hours), 6) * 2.0  # 2 kg released at the start of each of hours 0..5
    assert np.allclose(m, expect, rtol=1e-9), (m, expect)
    assert abs(run.result.emitted_mass - 12.0) < 1e-12


def test_a_source_with_its_own_release_interval_emits_its_rate_for_each_window():
    """A source releasing every 4 hours in a run set to release every hour carries 4 hours of mass per release;
    the run's other source keeps one hour per release."""
    arrays = syn.met(u=4.0)
    run = _run(arrays, [D.Pollutant(units=KG, emission_rate=2.0)],
               [_source(name="Every 4 h", n=20, times=[0.0, 4.0], window_hours=4),
                _source(name="Every hour", n=20, times=[0.0, 1.0, 2.0])], hours=10, freq=1.0)
    assert abs(run.result.emitted_mass - (2.0 * 4 * 2 + 2.0 * 3)) < 1e-12, run.result.emitted_mass


def test_radioactive_decay_exact():
    arrays = syn.met()
    hl_days = 0.25
    run = _run(arrays, [D.Pollutant(units="Bq", emission_rate=100.0, half_life_days=hl_days)],
               [_source(n=5)], hours=8)
    lam = math.log(2) / (hl_days * 86400)
    f = run.mass_fraction[0]
    expect = np.exp(-lam * np.arange(8) * 3600)
    assert np.allclose(f, expect, rtol=1e-12), (f, expect)






def test_dry_deposition_budget_closes():
    arrays = syn.met(u=3.0)
    pol = D.Pollutant(units=KG, emission_rate=10.0, dry_method=D.DRY_EXPLICIT, dry_velocity=0.02)
    calc = syn.calculator(arrays, hours=12, turb=1.0)
    setup = D.DispersionSetup([pol])
    run = run_dispersion(calc, setup, _grid(), schedule=_schedule([_source(n=200, height=5.0)], 12))
    r = run.result
    area = D.cell_areas(r.lats, 0.1)[:, None]
    dep = (r.dry_deposition * area).sum()
    mass0 = 10.0 / 200
    airborne = float(np.nansum(run.mass_fraction[:, -1])) * mass0
    assert dep > 1.0, dep
    assert abs(dep + airborne - 10.0) < 1e-4 * 10.0, (dep, airborne)
    assert r.wet_deposition.sum() == 0


def test_wet_removal_particles_and_gas():
    arrays = syn.met(u=3.0, precip_mm_h=2.0, cloud=(800.0, 3000.0))
    part = D.Pollutant(name="PM", units=KG, emission_rate=10.0, bins=[(5.0, 100.0)], density=2.0,
                       in_cloud=8e-5, below_cloud=8e-5)
    run = _run(arrays, [part], [_source(n=100, height=1500.0, height_top=None)], hours=8, turb=1.0)
    r = run.result
    area = D.cell_areas(r.lats, 0.1)[:, None]
    wet = (r.wet_deposition * area).sum()
    airborne = float(np.nansum(run.mass_fraction[:, -1])) * 0.1
    assert wet > 0.5, wet
    assert abs(wet + airborne - 10.0) < 1e-4 * 10.0, (wet, airborne)
    # Gas: Henry's law removal below the cloud top when it rains; none when dry.
    gas = D.Pollutant(name="G", units=KG, emission_rate=10.0, henry=1e3)
    r_wet = _run(arrays, [gas], [_source(n=50)], hours=6).result
    r_dry = _run(syn.met(u=3.0), [gas], [_source(n=50)], hours=6).result
    assert r_wet.wet_deposition.sum() > 0 and r_dry.wet_deposition.sum() == 0


def test_conversion_conserves_and_follows_first_order_rate():
    arrays = syn.met(u=3.0)
    a = D.Pollutant(name="SO2", units=KG, emission_rate=10.0)
    b = D.Pollutant(name="SO4", units=KG, emission_rate=0.0)
    rate, factor = 0.2, 1.5
    run = _run(arrays, [a, b], [_source(n=60)], hours=10,
               conversions=[D.Conversion(0, 1, rate, factor)])
    m = _grid_mass(run.result)  # (2, nper)
    assert np.allclose(m[0] + m[1] / factor, 10.0, rtol=1e-9), m
    # Period-average SO2 against exp(-rate t) averaged over each hour (the
    # kernel samples the end of each step, so allow a few per cent).
    k = np.arange(m.shape[1])
    expect = 10.0 * (np.exp(-rate * k) - np.exp(-rate * (k + 1))) / rate
    assert np.allclose(m[0], expect, rtol=0.03), (m[0], expect)
    assert np.allclose(run.result.emitted, [10.0, 0.0])


def test_converted_particles_deposit_with_their_own_properties():
    arrays = syn.met(u=3.0)
    a = D.Pollutant(name="SO2", units=KG, emission_rate=10.0)
    b = D.Pollutant(name="SO4", units=KG, emission_rate=0.0, bins=[(0.5, 100.0)], density=1.8,
                    dry_method=D.DRY_EXPLICIT, dry_velocity=0.01)
    run = _run(arrays, [a, b], [_source(n=60, height=5.0)], hours=10, turb=1.0,
               conversions=[D.Conversion(0, 1, 0.3, 1.5)])
    r = run.result
    area = D.cell_areas(r.lats, 0.1)[:, None]
    dep = (r.dry_deposition * area).sum(axis=(1, 2, 3))
    assert dep[0] == 0 and dep[1] > 0
    last = _grid_mass(r)[:, -1]
    # Budget in SO2 units at the end of the run (last period average is close
    # to the end state; the deposit is exact): within 5 %.
    assert abs(last[0] + last[1] / 1.5 + dep[1] / 1.5 - 10.0) < 0.5, (last, dep)


def test_per_source_results_add_up_and_separate():
    arrays = syn.met(u=3.0)
    srcs = [_source("North", lat=28.5, n=30), _source("South", lat=25.0, n=30)]
    r = _run(arrays, [D.Pollutant(units=KG)], srcs, hours=6).result
    assert r.groups == ["North", "South"]
    total = r.conc_by.sum(axis=1)
    assert np.allclose(total, r.concentration)
    north = r.conc_by[0, 0].sum(axis=(0, 1))
    south = r.conc_by[0, 1].sum(axis=(0, 1))
    mid = np.searchsorted(r.lats, 26.75)
    assert north[:mid].sum() == 0 and south[mid:].sum() == 0
    assert north.sum() > 0 and south.sum() > 0
    # Without apportionment, or with too many sources, one group.
    r1 = _run(arrays, [D.Pollutant(units=KG)], srcs, hours=4, apportion=False).result
    assert r1.groups == [D.ALL_SOURCES] and np.allclose(r1.concentration, r.concentration[:, :3])
    many = [_source(f"S{i}", lat=25 + 0.1 * i, n=2) for i in range(D.MAX_GROUPS + 1)]
    assert _run(arrays, [D.Pollutant(units=KG)], many, hours=3).result.groups == [D.ALL_SOURCES]


def test_two_emitted_pollutants_and_kinds():
    arrays = syn.met()
    p1 = D.Pollutant(name="NOx", units=KG, emission_rate=3.0)
    p2 = D.Pollutant(name="PM", units=KG, emission_rate=1.0, bins=[(2.5, 40.0), (10.0, 60.0)])
    run = _run(arrays, [p1, p2], [_source(n=30, times=[0.0, 1.0])], hours=5)
    assert np.allclose(run.result.emitted, [6.0, 2.0])
    kinds = run.particles_df.groupby("emission_time")["kind"].value_counts()
    assert set(run.particles_df["kind"]) == {0, 1, 2}
    m = _grid_mass(run.result)
    assert np.allclose(m[:, -1], [6.0, 2.0], rtol=1e-9)
    # Too few particles for the kinds.
    try:
        _run(arrays, [p1, p2], [_source(n=2)], hours=3)
    except ValueError as e:
        assert "at least 3 particles" in str(e)
    else:
        raise AssertionError("expected a ValueError")


def test_area_source():
    arrays = syn.met()
    box = (25.0, 26.0, 51.0, 52.5)
    src = _source(n=400, area=box)
    run = _run(arrays, [D.Pollutant(units=KG, emission_rate=4.0)], [src], hours=3)
    df = run.particles_df
    assert df["lat"].between(25.0, 26.0).all() and df["lon"].between(51.0, 52.5).all()
    assert df["lat"].std() > 0.2 and df["lon"].std() > 0.3
    assert abs(run.result.emitted_mass - 4.0) < 1e-12


# ---------------------------------------------------------------------------
# Resuspension, dust, plume rise
# ---------------------------------------------------------------------------

def test_resuspension_follows_hysplit_rate():
    arrays = syn.met(ust=0.5)
    setup = D.DispersionSetup([D.Pollutant(name="PM", units=KG, bins=[(10.0, 100.0)], density=2.5)],
                              resuspension_factor=1e-4)
    g = D.ConcentrationGrid(center_lat=27.0, center_lon=53.0, spacing=0.1, span_lat=2.0, span_lon=2.0)
    lats, lons = g.nodes()
    edges = np.arange(9.0)
    res = np.zeros((1, 8, len(lats), len(lons)))
    res[0, 0, 5, 7] = 3.0  # kg deposited in the first hour
    ps, lifted = D.resuspension_set(res, setup, lats, lons, 0.1, edges, arrays, 400, ["All"], {D.RESUSPENSION_GROUP: 0})
    area = D.cell_areas(lats, 0.1)[5]
    rate = 1e-4 * 0.4 * 0.5 * 3600
    stock = 3.0
    expect = [0.0]
    for k in range(1, 8):
        expect.append(stock * (1 - math.exp(-rate)))
        stock -= expect[-1]
    assert np.allclose(lifted[0, :, 5, 7] * area, expect, rtol=1e-9)
    assert abs(ps.mass0.sum() - sum(expect)) < 1e-9
    assert (ps.df["height"] <= D.RESUSPENSION_HEIGHT).all()
    assert ps.emitted.sum() == 0


def test_resuspension_budget_end_to_end():
    arrays = syn.met(u=3.0, ust=0.6)
    pol = D.Pollutant(name="PM", units=KG, emission_rate=10.0, bins=[(20.0, 100.0)], density=2.5,
                      dry_method=D.DRY_SETTLING)
    run = _run(arrays, [pol], [_source(n=200, height=5.0)], hours=12, turb=1.0, resusp=1e-5)
    r = run.result
    assert D.RESUSPENSION_GROUP in run.particles_df["group"].values
    area = D.cell_areas(r.lats, 0.1)[:, None]
    dep = ((r.dry_deposition + r.wet_deposition) * area).sum()
    lifted = (r.resuspended * area).sum()
    m0 = np.where(run.particles_df["group"] == D.RESUSPENSION_GROUP, np.nan, 10.0 / 200)
    # Mass of each particle at release: equal shares (primary) / lifted shares (resuspended).
    is_res = (run.particles_df["group"] == D.RESUSPENSION_GROUP).to_numpy()
    m0[is_res] = lifted / is_res.sum()
    airborne = float(np.nansum(run.mass_fraction[:, -1] * m0))
    assert lifted > 0
    assert abs(airborne + dep - lifted - 10.0) < 1e-4 * 10.0, (airborne, dep, lifted)


def test_dust_emission_flux():
    ny = nx = 61
    lu = np.full((ny, nx), 10, dtype=np.int32)
    lu[20:30, 20:30] = 16  # desert block
    ustf = np.full((13, ny, nx), 0.2)
    ustf[:, 20:25, 20:30] = 0.5  # windy half of the desert
    arrays = syn.met(lu=lu, ust_field=ustf)
    met = arrays["disp_met"]
    em = D.dust_emissions(arrays, met, None, [0, 1])
    area = arrays["dx"] ** 2
    for cells, grams in em:
        assert len(cells) == 50
        assert np.allclose(grams, 0.01 * 0.5 ** 4 * area * 3600)
    setup = D.DispersionSetup([D.Pollutant(name="PM10", units=KG, bins=[(10.0, 100.0)], density=2.5)])
    ps, n_cells = D.dust_particle_set(arrays, met, setup, None, [0, 1], 300, 0.0, 10.0)
    assert n_cells == 100
    assert abs(ps.emitted[0] - 2 * 50 * 0.01 * 0.5 ** 4 * area * 3600 / 1000) < 1e-6 * ps.emitted[0]
    assert ps.df["lat"].between(arrays["lat2d"][20, 0] - 0.06, arrays["lat2d"][24, 0] + 0.06).all()
    # A box away from the desert emits nothing.
    try:
        D.dust_particle_set(arrays, met, setup, (24.0, 25.0, 50.0, 51.0), [0], 100, 0.0, 10.0)
    except ValueError as e:
        assert "No dust" in str(e)
    else:
        raise AssertionError("expected no dust")
    run = _run(arrays, [setup.pollutants[0]], [], hours=4,
               dust=DustSource(box=None, hours=[0, 1], particles_per_hour=200))
    assert run.result.groups == ["Dust"] and run.result.concentration.sum() > 0


def test_dust_schemes():
    ny = nx = 61
    lu = np.full((ny, nx), 16, dtype=np.int32)  # all desert
    ustf = np.full((13, ny, nx), 0.5)
    arrays = syn.met(lu=lu, ust_field=ustf)
    met = arrays["disp_met"]
    area = arrays["dx"] ** 2
    one = 0.01 * 0.5 ** 4 * area * 3600  # grams per cell-hour, HYSPLIT formula
    # Land-surface fields: one cell switched off by each check of the filtered scheme.
    met["isltyp"] = np.full((ny, nx), 6, dtype=np.int32)
    met["isltyp"][5, 5] = 15                      # bedrock
    met["vegfra"] = np.zeros((13, ny, nx)); met["vegfra"][:, 6, 6] = 40.0
    met["smois1"] = np.full((13, ny, nx), 0.1); met["smois1"][:, 7, 7] = 0.4
    met["snowc"] = np.zeros((13, ny, nx)); met["snowc"][:, 8, 8] = 1.0
    met["precip"] = np.zeros((13, ny, nx)); met["precip"][:, 9, 9] = 1e-6
    off = {np.ravel_multi_index((k, k), (ny, nx)) for k in (5, 6, 7, 8, 9)}

    rain = int(np.ravel_multi_index((9, 9), (ny, nx)))
    (c_h, g_h), = D.dust_emissions(arrays, met, None, [0], scheme="hysplit")
    # HYSPLIT simplified ignores the land surface but, like HYSPLIT, emits nothing where it rains
    assert len(c_h) == ny * nx - 1 and rain not in set(c_h) and np.allclose(g_h, one)
    (c_f, g_f), = D.dust_emissions(arrays, met, None, [0], scheme="filtered")
    assert set(c_h) - set(c_f) == off - {rain} and np.allclose(g_f, one)
    # P10F scales the threshold; the scale factor scales the mass.
    met_calm = dict(met)
    calm = syn.met(lu=lu, ust_field=np.full((13, ny, nx), 0.2))
    assert len(D.dust_emissions(calm, met_calm, None, [0])[0][0]) == 0
    (c_p, g_p), = D.dust_emissions(calm, met_calm, None, [0], threshold_factor=0.5)
    assert len(c_p) == ny * nx - 1 and np.allclose(g_p, 0.01 * 0.2 ** 4 * area * 3600)   # less the raining cell
    (_, g_s), = D.dust_emissions(arrays, met, None, [0], scale=0.25)
    assert np.allclose(g_s, 0.25 * one)

    # WRF scheme: the hour's emission field (kg/m2) times the cell area, in grams.
    try:
        D.dust_emissions(arrays, met, None, [0], scheme="wrf")
    except ValueError as e:
        assert "TOT_EDUST" in str(e)
    else:
        raise AssertionError("expected a missing TOT_EDUST error")
    met["edust"] = np.zeros((13, ny, nx))
    met["edust"][2, 30, 30] = 2e-4
    met["edust"][2, 31, 30] = 1e-4
    (c0, g0), (c2, g2) = D.dust_emissions(arrays, met, None, [0, 2], scheme="wrf")
    assert len(c0) == 0 and np.allclose(sorted(g2.tolist()), [0.1 * area, 0.2 * area])
    assert np.isclose(D.wrf_dust_grams(arrays, met, None, [0, 1, 2]), 0.3 * area)
    setup = D.DispersionSetup([D.Pollutant(name="PM10", units=KG, bins=[(10.0, 100.0)], density=2.5)])
    run = _run(arrays, [setup.pollutants[0]], [], hours=6,
               dust=DustSource(box=None, hours=[0, 1, 2], particles_per_hour=200, scheme="wrf"))
    assert abs(run.result.emitted[0] - 0.3 * area / 1000) < 1e-9 * run.result.emitted[0]
    assert any("WRF dust emission" in n for n in run.notes)
    run = _run(arrays, [setup.pollutants[0]], [], hours=6,
               dust=DustSource(box=None, hours=[2], particles_per_hour=200, scheme="filtered"))
    note = [n for n in run.notes if "scale factor of" in n]
    expect = 0.3 * area / (one * (ny * nx - 5))
    assert note and f"{expect:.3g}" in note[0], (run.notes, expect)
    try:
        D.dust_emissions(arrays, met, None, [0], scheme="nope")
    except ValueError:
        pass
    else:
        raise AssertionError("unknown scheme accepted")


def test_plume_rise_briggs():
    arrays = syn.met(u=5.0)
    # Stable (dtheta/dz = 0.003 K/m in the synthetic atmosphere).
    rise = D.briggs_rise(arrays, 26.0, 51.0, 50.0, 0.0, 10.0)
    k = int(np.searchsorted(0.5 * (syn.LEVELS[:-1] + syn.LEVELS[1:]), 50.0))
    th = 300.0 + 0.003 * 0.5 * (syn.LEVELS[k] + syn.LEVELS[k + 1])
    s = 9.81 / th * 0.003
    expect = 2.6 * (88.0 / (5.0 * s)) ** (1 / 3)
    assert abs(rise - expect) < 0.01 * expect, (rise, expect)
    # Unstable boundary layer (upward heat flux), F >= 55.
    arrays_u = syn.met(u=5.0, hfx=200.0)
    rise_u = D.briggs_rise(arrays_u, 26.0, 51.0, 50.0, 0.0, 10.0)
    assert abs(rise_u - 38.71 * 88.0 ** 0.6 / 5.0) < 1e-6
    # Applied to particles of sources with a heat release only.
    src = _source(n=4, height=50.0, heat_mw=10.0)
    df = _schedule([src, _source("cold", n=4, height=50.0)], 2).generate_particles()
    D.apply_plume_rise(df, arrays, [src, _source("cold", n=4, height=50.0)])
    assert np.allclose(df.loc[df.source_name == "S1", "height"], 50.0 + rise)
    assert np.allclose(df.loc[df.source_name == "cold", "height"], 50.0)


# ---------------------------------------------------------------------------
# Statistics, receptors, export
# ---------------------------------------------------------------------------

def test_statistics_helpers():
    x = np.arange(1.0, 11.0)
    assert np.allclose(D.rolling_mean(x, 3), [2, 3, 4, 5, 6, 7, 8, 9])
    assert np.allclose(D.rolling_mean(x, 1), x)
    assert D.percentile_nearest_rank(x[:, None], 90)[0] == 9.0
    assert D.percentile_nearest_rank(x[:, None], 100)[0] == 10.0
    assert D.percentile_nearest_rank(x[:, None], 99.79)[0] == 10.0


def test_aq_statistics_and_receptors():
    arrays = syn.met(u=3.0)
    run = _run(arrays, [D.Pollutant(units=KG, emission_rate=5.0)],
               [_source(n=40, times=[float(t) for t in range(8)])], hours=10, turb=1.0)
    r = run.result
    st = D.aq_statistics(r, window_hours=3, threshold=1.0, percentile=90)
    c = r.concentration[0][:, 0] * 1e9
    roll = D.rolling_mean(c, 3)
    assert np.allclose(st["max_period"], c.max(axis=0))
    assert np.allclose(st["max_rolling"], roll.max(axis=0))
    assert np.array_equal(st["exceedances"], (roll > 1.0).sum(axis=0))
    j, i = np.unravel_index(np.argmax(st["max_period"]), st["max_period"].shape)
    rec = [("Peak", float(r.lats[j]), float(r.lons[i])), ("Outside", 0.0, 0.0)]
    ts = D.receptor_series(r, rec)
    peak = ts[ts.receptor == "Peak"]
    col = [k for k in ts.columns if k.startswith("conc_0-")][0]
    assert np.allclose(peak[col].to_numpy(), c[:, j, i])
    assert ts[ts.receptor == "Outside"][col].isna().all()
    sm = D.receptor_summary(r, rec, window_hours=3, threshold=1.0, percentile=90)
    row = sm[sm.receptor == "Peak"].iloc[0]
    assert abs(row[[k for k in sm.columns if k.startswith("max period")][0]] - c[:, j, i].max()) < 1e-9 * c.max()
    assert not sm[sm.receptor == "Outside"].iloc[0]["inside_grid"]


def test_statistics_netcdf_holds_the_grid_statistics(tmp_path):
    """The statistics file holds aq_statistics for every cell and layer, and the run's total deposition, in the
    display units, so a viewer need not compute them."""
    import xarray as xr
    arrays = syn.met(u=3.0)
    run = _run(arrays, [D.Pollutant(units=KG, emission_rate=5.0, dry_method=D.DRY_EXPLICIT, dry_velocity=0.01)],
               [_source(n=40, times=[float(t) for t in range(8)])], hours=10, turb=1.0)
    r = run.result
    path = D.write_statistics_netcdf(r, str(tmp_path / "s.nc"), 3.0, threshold=1.0, percentile=90)
    st = D.aq_statistics(r, 0, 0, 3.0, 1.0, 90)
    with xr.open_dataset(path) as ds:
        assert ds.attrs["window_hours"] == 3.0 and ds.attrs["limit"] == 1.0 and ds.attrs["window_complete"] == 1
        assert ds["max_period"].dims == ("level", "lat", "lon") and ds["max_period"].attrs["units"] == "µg/m³"
        for key in ("max_period", "mean", "max_rolling", "exceedances", "percentile"):
            assert np.allclose(ds[key].isel(level=0).values, st[key], rtol=1e-6), key
        dry = r.dry_by[0].sum(axis=(0, 1)) * 1e6
        assert np.allclose(ds["dry_deposition_total"].values, dry, rtol=1e-6) and dry.max() > 0


def test_netcdf_and_csv_export():
    from netCDF4 import Dataset
    import pandas as pd

    arrays = syn.met(u=3.0)
    a = D.Pollutant(name="SO2", units=KG, emission_rate=10.0)
    b = D.Pollutant(name="SO4", units=KG, emission_rate=0.0, bins=[(0.5, 100.0)], dry_method=D.DRY_EXPLICIT,
                    dry_velocity=0.01)
    srcs = [_source("A", n=20), _source("B", lat=27.0, n=20)]
    r = _run(arrays, [a, b], srcs, hours=5, conversions=[D.Conversion(0, 1, 0.1, 1.5)]).result
    with tempfile.TemporaryDirectory() as tmp:
        nc_path = D.write_netcdf(r, os.path.join(tmp, "x.nc"))
        with Dataset(nc_path) as nc:
            assert np.allclose(nc["SO2_concentration"][:], r.concentration[0], rtol=1e-6, atol=0)
            assert np.allclose(nc["SO4_dry_deposition"][:], r.dry_deposition[1], rtol=1e-6)
            assert np.allclose(nc["SO2_concentration_by_source"][:], r.conc_by[0], rtol=1e-6)
            assert list(nc["source"][:]) == ["A", "B"]
        csv_path = D.write_csv(r, os.path.join(tmp, "x.csv"))
        df = pd.read_csv(csv_path)
        col = "SO2_conc_0-20000m_kg_per_m3"
        assert abs(df[col].sum() - r.concentration[0].sum()) < 1e-5 * r.concentration[0].sum()


def test_wesely_tables_seasons_and_land_use():
    # USGS 7 (grassland = Wesely range land) matches Wesely (1989) Table 3.
    for season, expect in ((1, (120, 2000, 100, 350, 200, 2000, 1000)),
                           (4, (1e10, 1e10, 10, 100, 3500, 1e10, 1000))):
        got = tuple(float(t[season - 1, 6]) for t in (W.RI, W.RLU, W.RAC, W.RGSS, W.RGSO, W.RCLS, W.RCLO))
        assert got == expect, (season, got)
    # MODIS categories map to USGS as in WRF-Chem (grassland, water, barren, lakes).
    cat = W.usgs_category(np.array([10, 17, 16, 21, 2, 0]), "MODIFIED_IGBP_MODIS_NOAH")
    assert cat.tolist() == [7, 16, 19, 16, 13, 25]
    assert W.usgs_category(np.array([7, 16]), "USGS").tolist() == [7, 16]
    lat = np.array([50.0, -40.0, 10.0, 50.0])
    assert W.season_of(1, lat).tolist() == [3, 1, 1, 3]
    assert W.season_of(7, lat).tolist() == [1, 3, 1, 1]
    assert W.season_of(4, lat).tolist() == [5, 2, 1, 5]
    assert W.season_of(1, lat, np.array([0.0, 0.0, 0.0, 1.0])).tolist() == [3, 1, 1, 4]


def test_wesely_surface_resistance():
    # SO2 over midsummer grass at noon (Wesely eq. 2-9 written out by hand).
    g, tc, hstar, f0, dr = 800.0, 25.0, 1e5, 0.0, 1.9
    rs = 120 * (1 + (200 / (g + 0.1)) ** 2) * 400 / (tc * (40 - tc))
    rm = 1 / (hstar / 3000 + 100 * f0)
    rlu = 2000 / (1e-5 * hstar + f0)
    rdc = 100 * (1 + 1000 / (g + 10))
    rcl = 1 / (1e-5 * hstar / 2000 + f0 / 1000)
    rgs = 1 / (1e-5 * hstar / 350 + f0 / 200)
    ice = 1000 * math.exp(-(tc + 4))
    expect = 1 / (1 / (rs * dr + rm) + 1 / (rlu + ice) + 1 / (rdc + rcl + ice) + 1 / (100 + rgs + ice))
    got = float(W.surface_resistance(np.array(7), np.array(1), g, tc + 273.15, hstar, f0, dr))
    assert abs(got - expect) < 1e-9 * expect, (got, expect)
    assert 50 < got < 200
    # Water takes up SO2 almost at once (Rc floor 1 s/m) but not O3; deserts take up little.
    assert abs(float(W.surface_resistance(np.array(16), np.array(1), g, 298.15, 1e5, 0.0, 1.9)) - 1.0) < 1e-6
    assert float(W.surface_resistance(np.array(16), np.array(1), g, 298.15, 0.01, 1.0, 1.6)) > 1500
    assert float(W.surface_resistance(np.array(19), np.array(1), g, 298.15, 1e5, 0.0, 1.9)) > 900
    # Stomata close at night and in cold, so forest O3 uptake falls; rain on leaves raises SO2 uptake.
    day = float(W.surface_resistance(np.array(11), np.array(1), g, 298.15, 0.01, 1.0, 1.6))
    night = float(W.surface_resistance(np.array(11), np.array(1), 0.0, 298.15, 0.01, 1.0, 1.6))
    assert night > 3 * day, (day, night)
    dry = float(W.surface_resistance(np.array(11), np.array(1), 0.0, 298.15, 1e5, 0.0, 1.9))
    rain = float(W.surface_resistance(np.array(11), np.array(1), 0.0, 298.15, 1e5, 0.0, 1.9, rain=True))
    assert rain < dry


def test_gas_resistance_deposition_exact():
    """A gas at 5 m with no turbulence loses mass at exactly vd / (deposition
    layer depth), vd = 1 / (Ra + Rb + Rc) for the cell's land use."""
    ust, z0, t2, hours = 0.3, 0.1, 290.0, 10
    arrays = syn.met(u=3.0, ust=ust, z0=z0, t2=t2, swdown=600.0, lu=np.full((61, 61), 10, dtype=np.int32))
    so2 = D.Pollutant(name="SO2", units=KG, emission_rate=10.0, dry_method=D.DRY_RESISTANCE,
                      molecular_weight=64.0, henry=1e5)
    assert abs(so2.wesely_params()[2] - math.sqrt(64 / 18)) < 1e-12
    run = _run(arrays, [so2], [_source(n=20, height=5.0)], hours=hours, turb=0.0)
    # Expected: January at 26 N is Wesely season 3 on grassland (USGS 7).
    rc = float(W.surface_resistance(np.array(7), np.array(3), 600.0, t2, 1e5, 0.0, math.sqrt(64 / 18)))
    dzp = 40.0  # twice the height of the lowest mass level (0-40 m layer)
    ra = PRANDTL_NEUTRAL * math.log(dzp / z0) / (0.4 * ust)
    rho = _air_density(5.0)
    d_h2o = 2.178e-5 * (t2 / 273.15) ** 1.81
    rb = 2 / (0.4 * ust) * (MU_AIR / rho * math.sqrt(64 / 18) / d_h2o / 0.72) ** (2 / 3)
    vd = 1 / (ra + rb + rc)
    left = math.exp(-vd / dzp * (hours - 1) * 3600)
    got = run.mass_fraction[:, -1]
    assert np.allclose(got, left, rtol=1e-9), (got[:3], left, vd)
    r = run.result
    dep = (r.dry_deposition * D.cell_areas(r.lats, 0.1)[:, None]).sum()
    assert abs(dep - 10.0 * (1 - left)) < 1e-6 * 10.0, (dep, 10 * (1 - left))
    assert any("Wesely" in n for n in run.notes)
    # More reactive / soluble gases over water deposit faster than over desert.
    water = _run(syn.met(u=3.0, swdown=600.0, lu=np.full((61, 61), 17, dtype=np.int32)), [so2],
                 [_source(n=20, height=5.0)], hours=hours).mass_fraction[:, -1]
    water = np.nan_to_num(water).mean()  # particles stop (NaN) once their mass is gone
    desert = _run(syn.met(u=3.0, swdown=600.0, lu=np.full((61, 61), 16, dtype=np.int32)), [so2],
                  [_source(n=20, height=5.0)], hours=hours).mass_fraction[:, -1]
    desert = np.nan_to_num(desert).mean()
    assert water < desert, (water, desert)


def test_gas_resistance_validation():
    bad = [dict(), dict(molecular_weight=64.0), dict(henry=1e5), dict(molecular_weight=64.0, reactivity=2.0)]
    for kw in bad:
        p = D.Pollutant(name="G", emission_rate=1.0, dry_method=D.DRY_RESISTANCE, **kw)
        try:
            p.validate()
        except ValueError:
            pass
        else:
            raise AssertionError(f"accepted {kw}")
    D.Pollutant(name="O3", emission_rate=1.0, dry_method=D.DRY_RESISTANCE, diffusivity_ratio=1.6,
                reactivity=1.0, dry_henry=0.01).validate()
    try:
        D.Pollutant(name="G", emission_rate=1.0, dry_method=D.DRY_SETTLING).validate()
    except ValueError:
        pass
    else:
        raise AssertionError("settling a gas was accepted")
