# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""App-level tests: runs through the original code's _run_simulation on real WRF
files (skipped when they are absent), plus the settings round trip."""

from __future__ import annotations

import json
import os
import tempfile

import numpy as np
import xarray as xr

import wrf_cases as W
from track_core import dispersion as D

OUT = tempfile.mkdtemp(prefix="track_app_test_")


def _app():
    from track_core import run as app
    return app


def _have(*paths):
    ok = all(os.path.exists(p) for p in paths)
    if not ok:
        print("    (skipped: WRF file not found)")
    return ok


def _centre(app, files):
    dom = app._wrf_domain(files)
    return 0.5 * (dom["lat_min"] + dom["lat_max"]), 0.5 * (dom["lon_min"] + dom["lon_max"])


def _grid(spacing=0.5, span=20.0):
    return dict(center_lat=None, center_lon=None, spacing=spacing, span_lat=span, span_lon=span,
                level_tops=[100.0], sample_start=0.0, sample_stop=None, average_hours=1.0)


def _run(app, prefix, **kw):
    args = dict(
        config="point_source", wrf_file=W.WRF_FILE, hours=6, noise=1.0, particles_per_source=50,
        emission_frequency=1, release_start_hour=0, release_end_hour=3, dt_minutes=30,
        point_csv="", grid_csv="", height_m=10.0, output_prefix=prefix, output_dir=OUT,
        clicked_lat=None, clicked_lon=None,
    )
    args.update(kw)
    return app._run_simulation(**args)


def test_dust_over_whole_domain():
    if not _have(W.WRF_FILE):
        return
    app = _app()
    pm10 = D.Pollutant(name="PM10", emission_rate=0.0, bins=[(10.0, 1.0)], density=2.5, dry_method=D.DRY_SETTLING)
    setup = D.DispersionSetup([pm10], apportion=False)
    out = _run(app, "dust", config="dust", dispersion={"setup": setup, "grid": _grid()})
    assert out.netcdf and os.path.exists(out.netcdf) and out.statistics_netcdf
    with xr.open_dataset(out.netcdf) as ds:
        names = list(ds.data_vars)
        conc = [v for v in names if "conc" in v.lower()]
        assert conc, names
        assert float(ds[conc[0]].max()) > 0, "dust run gave no concentration"
    assert "dust" in out.summary.lower(), out.summary


def test_dust_wrf_scheme_emits_the_wrf_dust():
    """The default dust scheme emits exactly the WRF run's own dust (the hourly
    rise of TOT_EDUST times the cell area) over the release hours."""
    if not _have(W.WRF_FILE):
        return
    from netCDF4 import Dataset
    app = _app()
    with Dataset(W.WRF_FILE) as nc:
        acc = np.asarray(nc["TOT_EDUST"][:], dtype=float)
        area = (nc.DX / np.asarray(nc["MAPFAC_M"][0], dtype=float)) ** 2
    hours = range(0, 6)
    expect_t = sum((np.maximum(acc[h + 1] - acc[h], 0) * area).sum() for h in hours) / 1000.0
    pm = D.Pollutant(name="Dust", units="t", emission_rate=0.0, bins=[(2.5, 20.0), (10.0, 80.0)], density=2.5,
                     dry_method=D.DRY_SETTLING)
    setup = D.DispersionSetup([pm], apportion=False)
    out = _run(app, "dust_wrf", config="dust", hours=8, release_start_hour=0, release_end_hour=5,
               dispersion={"setup": setup, "grid": _grid(spacing=0.5, span=40.0)})
    assert "WRF dust emission" in out.summary, out.summary
    with xr.open_dataset(out.netcdf) as ds:
        emitted = float(str(ds.attrs.get("emitted_Dust", ds.attrs.get("emitted", "nan"))).split()[0])
    assert abs(emitted - expect_t) < 1e-3 * expect_t, (emitted, expect_t)
    # The HYSPLIT simplified scheme reports the scale factor that would match WRF.
    out_h = _run(app, "dust_hys", config="dust", hours=8, release_start_hour=0, release_end_hour=5,
                 dust_scheme="hysplit", dispersion={"setup": setup, "grid": _grid(spacing=0.5, span=40.0)})
    assert "scale factor of" in out_h.summary, out_h.summary


def test_back_trajectory_ensemble_and_origin_products():
    """Backward run from a clicked receptor with turbulence: every member is at
    the receptor at its arrival hour, has no position after it, and the origin
    products (JSON) and summary are written."""
    if not _have(W.WRF_FILE):
        return
    app = _app()
    la, lo = _centre(app, W.WRF_FILE)
    out = _run(app, "back", hours=24, release_start_hour=20, release_end_hour=20, clicked_lat=la, clicked_lon=lo,
               height_m=500.0, particles_per_source=100, direction="backward")
    d = np.load(out.trajectory_npz, allow_pickle=True)
    traj = d[[k for k in d.files if d[k].ndim == 3][0]]
    assert np.allclose(traj[:, 20, 0], la, atol=1e-6) and np.allclose(traj[:, 20, 1], lo, atol=1e-6)
    assert np.isnan(traj[:, 21:]).all(), "back trajectories must have no positions after their arrival"
    assert np.isfinite(traj[:, 0, 0]).mean() > 0.5 or np.isfinite(traj[:, 10, 0]).all()
    assert np.nanstd(traj[:, 0, 1]) > 0.01, "turbulence should spread the ensemble"
    assert out.origin_json and os.path.exists(out.origin_json)
    assert "back trajectories" in out.summary and "h before" in out.summary, out.summary
    with open(out.origin_json) as f:
        data = json.load(f)
    assert data["start"] and len(data["products"]) == 1
    p = data["products"][0]
    assert p["members"] == 100 and p["arrival"] == 20 and p["ages"] and p["path_cells"] and p["tracks"][0]
    assert p["footprint"]["cells"], "footprint missing"
    assert sum(p["ages"][0]["counts"]) + p["ages"][0]["outside"] == p["members"]
    assert "below the boundary layer" in out.summary, out.summary


def test_back_trajectory_arrivals_every_six_hours_kept_apart():
    """Backward arrivals every 6 h are counted back from the last arrival hour,
    each on the hour, and the origin map keeps each arrival hour on its own."""
    if not _have(W.WRF_FILE):
        return
    app = _app()
    la, lo = _centre(app, W.WRF_FILE)
    out = _run(app, "back6", hours=24, release_start_hour=0, release_end_hour=23, emission_frequency=6,
               release_interval_minutes=15, clicked_lat=la, clicked_lon=lo, height_m=500.0,
               particles_per_source=40, direction="backward")
    d = np.load(out.trajectory_npz, allow_pickle=True)
    traj = d[[k for k in d.files if d[k].ndim == 3][0]]
    for h in (5, 11, 17, 23):        # every member is at the receptor at one of these hours
        assert np.isclose(traj[:, h, 0], la, atol=1e-6).sum() == 40, h
    with open(out.origin_json) as f:
        arrivals = sorted(p["arrival"] for p in json.load(f)["products"])
    assert arrivals == [5, 11, 17, 23], arrivals
    assert "arriving at hour 23" in out.summary and "arriving at hour 5" in out.summary, out.summary


def test_backward_refused_in_dispersion_mode():
    if not _have(W.WRF_FILE):
        return
    app = _app()
    pm = D.Pollutant(name="G", emission_rate=1.0)
    try:
        _run(app, "back_disp", direction="backward",
             dispersion={"setup": D.DispersionSetup([pm], apportion=False), "grid": _grid()})
    except ValueError as e:
        assert "Trajectories mode" in str(e)
    else:
        raise AssertionError("backward dispersion should be refused")


def test_dust_needs_dispersion_mode():
    if not _have(W.WRF_FILE):
        return
    app = _app()
    try:
        _run(app, "dust_traj", config="dust")
    except ValueError as e:
        assert "Dispersion mode" in str(e)
    else:
        raise AssertionError("dust in trajectory mode should be refused")


def test_area_source_with_resuspension():
    if not _have(W.WRF_FILE):
        return
    app = _app()
    la, lo = _centre(app, W.WRF_FILE)
    box = (la - 1.0, la + 1.0, lo - 1.0, lo + 1.0)
    pol = D.Pollutant(name="PM", emission_rate=1.0, bins=[(20.0, 1.0)], density=2.5, dry_method=D.DRY_SETTLING)
    setup = D.DispersionSetup([pol], apportion=True, resuspension_factor=1e-5)
    out = _run(app, "area", config="area", area_box=box, height_m=5.0,
               dispersion={"setup": setup, "grid": _grid()})
    with xr.open_dataset(out.netcdf) as ds:
        names = list(ds.data_vars)
        res = [v for v in names if "resusp" in v.lower()]
        assert res, names
        assert float(ds[res[0]].sum()) > 0, "nothing was resuspended"


def test_area_outside_domain_refused():
    if not _have(W.WRF_FILE):
        return
    app = _app()
    dom = app._wrf_domain(W.WRF_FILE)
    box = (dom["lat_max"] + 1, dom["lat_max"] + 2, dom["lon_min"], dom["lon_min"] + 1)
    try:
        _run(app, "area_out", config="area", area_box=box)
    except ValueError as e:
        assert "outside" in str(e).lower(), e
    else:
        raise AssertionError("an area outside the domain should be refused")


def test_clicked_point_outside_domain_refused():
    if not _have(W.WRF_FILE):
        return
    app = _app()
    dom = app._wrf_domain(W.WRF_FILE)
    try:
        _run(app, "click_out", clicked_lat=dom["lat_max"] + 5, clicked_lon=dom["lon_max"] + 5)
    except ValueError as e:
        assert "outside" in str(e).lower(), e
    else:
        raise AssertionError("a point outside the domain should be refused")


def test_hours_longer_than_files_refused():
    if not _have(W.WRF_FILE):
        return
    app = _app()
    la, lo = _centre(app, W.WRF_FILE)
    try:
        _run(app, "too_long", hours=30, clicked_lat=la, clicked_lon=lo)
    except ValueError as e:
        assert "hours" in str(e).lower()
    else:
        raise AssertionError("30 hours from a 24-hour file should be refused")


def test_two_files_run_past_midnight_with_plume_rise():
    if not _have(*W.WRF_PAIR):
        return
    app = _app()
    la, lo = _centre(app, W.WRF_PAIR)
    out = _run(app, "pair", wrf_file=list(W.WRF_PAIR), hours=36, release_start_hour=20, release_end_hour=26,
               clicked_lat=la, clicked_lon=lo, heat_mw=50.0)
    data = np.load(out.trajectory_npz, allow_pickle=True)
    key = [k for k in data.files if data[k].ndim >= 2][0]
    assert data[key].shape[1] == 36, data[key].shape
    assert np.isfinite(data[key][:, 30]).any(), "no particles after midnight"


def test_receptors_and_settings_written():
    if not _have(W.WRF_FILE):
        return
    app = _app()
    la, lo = _centre(app, W.WRF_FILE)
    gas = D.Pollutant(name="SO2", emission_rate=10.0, dry_method=D.DRY_EXPLICIT, dry_velocity=0.005)
    setup = D.DispersionSetup([gas], apportion=False)
    receptors = app._parse_receptors(f"Here, {la:.3f}, {lo:.3f}\nThere, {la + 0.5:.3f}, {lo + 0.5:.3f}")
    assert [r[0] for r in receptors] == ["Here", "There"]
    out = _run(app, "rec", clicked_lat=la, clicked_lon=lo, receptors=receptors,
               aq={"window_hours": 1.0, "threshold": 1.0, "percentile": 90.0},
               settings={"app": "test", "note": "test"},
               dispersion={"setup": setup, "grid": _grid(span=6.0)})
    assert out.receptors_csv and os.path.exists(out.receptors_csv)
    assert len(out.receptor_table) == 2 and out.receptor_series is not None
    assert json.load(open(out.settings_json))["note"] == "test"


def _old_ui_settings_round_trip():  # needs the old UI's widgets; see services/api/tests/test_settings.py
    app = _app()
    app.mode_w.value = "Dispersion"
    app.config_w.value = "area"
    app.area_lat_min_w.value, app.area_lat_max_w.value = 24.0, 25.0
    app.area_lon_min_w.value, app.area_lon_max_w.value = 54.0, 55.0
    app.resusp_w.value = 2e-6
    app.receptors_w.value = "A, 24.5, 54.5"
    saved = json.loads(json.dumps(app._collect_settings()))
    app.config_w.value = "point_source"
    app.area_lat_min_w.value = float("nan")
    app.resusp_w.value = 0.0
    app.receptors_w.value = ""
    skipped = app._apply_settings(saved)
    assert not skipped, skipped
    again = json.loads(json.dumps(app._collect_settings()))
    assert again == saved, {k: (saved.get(k), again.get(k)) for k in set(saved) | set(again) if saved.get(k) != again.get(k)}
    assert app._area_box() == (24.0, 25.0, 54.0, 55.0)


def test_gas_resistance_on_wrf_land_use():
    if not _have(W.WRF_FILE):
        return
    app = _app()
    from track_core.particle_flow_calculator import load_wrf_arrays
    arrays = load_wrf_arrays(W.WRF_FILE)
    so2 = D.Pollutant(name="SO2", emission_rate=10.0, dry_method=D.DRY_RESISTANCE, molecular_weight=64.0,
                      henry=1e5)
    setup = D.DispersionSetup([so2], apportion=False)
    rc = D.gas_resistance_fields(arrays, setup)[0]
    met = D.dispersion_met(arrays)
    water = met["lu"] == 17
    # SO2 over warm sea is at the 1 s/m floor; cold surfaces add Wesely's 1000 exp(-(T + 4)) term.
    warm = water[None] & (met["t2"] > 288.15)
    assert warm.any() and np.all(np.abs(rc[warm] - 1.0) < 1e-3)
    assert np.all(rc[:, water] < 100.0) and np.all(rc[:, ~water] > 1.5)
    la, lo = _centre(app, W.WRF_FILE)
    out = _run(app, "so2_res", clicked_lat=la, clicked_lon=lo, height_m=5.0,
               dispersion={"setup": setup, "grid": _grid(span=6.0)})
    assert "Wesely surface resistance" in out.summary, out.summary
    with xr.open_dataset(out.netcdf) as ds:
        dry = [v for v in ds.data_vars if "dry" in v.lower() and "source" not in v.lower()]
        assert dry and float(ds[dry[0]].max()) > 0, list(ds.data_vars)


def test_schedule_with_added_dust():
    """config 'schedule' with schedule_dust: the caller's sources plus the WRF run's own dust over the given
    hours; the emitted mass is the two together, and with results by source each keeps its own group."""
    if not _have(W.WRF_FILE):
        return
    from netCDF4 import Dataset

    from track_core.particle_emission import EmissionSchedule, EmissionSource
    app = _app()
    with Dataset(W.WRF_FILE) as nc:
        acc = np.asarray(nc["TOT_EDUST"][:], dtype=float)
        area = (nc.DX / np.asarray(nc["MAPFAC_M"][0], dtype=float)) ** 2
    dust_t = sum((np.maximum(acc[h + 1] - acc[h], 0) * area).sum() for h in range(3, 6)) / 1000.0
    la, lo = _centre(app, W.WRF_FILE)
    sched = EmissionSchedule()
    sched.add_source(EmissionSource(lat=la, lon=lo, height=0.0, height_top=800.0, name="cell", emission_times=[2.5],
                                    emission_counts=[20], area=(la - 0.05, la + 0.05, lo - 0.05, lo + 0.05),
                                    mass_rate={0: 7.0}, group="Caller"))
    pm = D.Pollutant(name="Dust", units="t", emission_rate=0.0, bins=[(2.5, 20.0), (10.0, 80.0)], density=2.65,
                     dry_method=D.DRY_SETTLING)
    setup = D.DispersionSetup([pm], apportion=True)
    out = _run(app, "sched_dust", config="schedule", hours=8, schedule=sched,
               schedule_dust={"hours": [3, 5], "particles_per_hour": 200},
               dispersion={"setup": setup, "grid": _grid(spacing=0.5, span=40.0)})
    with xr.open_dataset(out.netcdf) as ds:
        emitted = float(str(ds.attrs["emitted_Dust"]).split()[0])
        groups = [str(g) for g in ds["source"].values]
        by = ds["concentration_by_source"].sum(dim=("time", "level", "lat", "lon")).values
    assert abs(emitted - (7.0 + dust_t)) < 1e-3 * (7.0 + dust_t), (emitted, 7.0 + dust_t)
    assert "WRF dust emission" in out.summary, out.summary
    assert groups == ["Caller", "Dust"] and (by > 0).all(), (groups, by)
