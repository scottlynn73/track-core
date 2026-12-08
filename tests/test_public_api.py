# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""The public interface (track_core.api and its command line): the spec's checks, the schema kept in step
with the spec, and on the WRF test files, runs through the API equal to the same runs made the engine's own
way (turbulence 0, so both are deterministic)."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile

import numpy as np
import wrf_cases as W

from track_core import api
from track_core import dispersion as D

OUT = tempfile.mkdtemp(prefix="track_api_test_")


def _have(*paths):
    ok = all(os.path.exists(p) for p in paths)
    if not ok:
        print("    (skipped: WRF file not found)")
    return ok


def _refused(d, words):
    try:
        api.RunSpec.from_dict(d)
    except ValueError as e:
        assert words in str(e), (words, str(e))
        return
    raise AssertionError(f"spec accepted, expected refusal mentioning {words!r}")


BASE = {"wrf_files": ["x.nc"], "hours": 6, "sources": [{"name": "A", "lat": 24.0, "lon": 54.0}]}


def test_spec_round_trip_and_defaults():
    s = api.RunSpec.from_dict(api.example())
    again = api.RunSpec.from_dict(json.loads(s.to_json()))
    assert again.to_dict() == s.to_dict()
    b = api.RunSpec.from_dict(BASE)
    assert b.direction == "forward" and b.release.particles == 100 and b.dispersion is None
    assert api.RunSpec.from_dict({**BASE, "wrf_files": "one.nc"}).wrf_files == ["one.nc"]


def test_spec_refusals():
    _refused({**BASE, "hourz": 3}, "unknown field(s) hourz")
    _refused({**BASE, "sources": [{"name": "A", "lat": 24, "lon": 54, "hieght_m": 3}]}, "hieght_m")
    _refused({**BASE, "spec_version": 2}, "spec_version 2")
    _refused({**BASE, "hours": 1}, "at least 2")
    _refused({**BASE, "sources": []}, "at least one source")
    _refused({**BASE, "sources": [{"name": "A"}]}, "lat and lon")
    _refused({**BASE, "release": {"end_hour": 6}}, "release hours")
    _refused({**BASE, "release": {"interval_minutes": 7}}, "interval_minutes")
    _refused({**BASE, "time_step_minutes": 7}, "time_step_minutes")
    disp = {"pollutants": [{"name": "SO2"}]}
    _refused({**BASE, "direction": "backward", "dispersion": disp}, "Backward runs")
    _refused({**BASE, "dust": {}}, "dispersion block")
    _refused({**BASE, "sources": [{"name": "A", "lat": 24, "lon": 54, "rates": {"SO2": 1}}]}, "need a dispersion")
    _refused({**BASE, "dispersion": disp, "sources": [{"name": "A", "lat": 24, "lon": 54, "rates": {"NO2": 1}}]},
             "unknown pollutant")
    _refused({**BASE, "dispersion": {**disp, "units": "lb"}}, "units")
    _refused({**BASE, "dispersion": {"pollutants": [{"name": "S", "dry_deposition": "wet"}]}}, "dry_deposition")
    _refused({**BASE, "dispersion": {**disp, "conversions": [{"from": "SO2", "to": "SO4"}]}}, "'to' must name")
    _refused({**BASE, "dispersion": disp, "dust": {}}, "particle sizes")
    _refused({**BASE, "sources": [{"name": "A", "lat": 24, "lon": 54}, {"name": "A", "lat": 25, "lon": 54}]},
             "names must be different")
    _refused({**BASE, "sources": [{"name": "A", "lat": 24, "lon": 54, "releases": [[6.5, 10]]}]}, "releases")


def _schema_props(node):
    return set(node["properties"]) if "properties" in node else set(node["anyOf"][0]["properties"])


def test_schema_has_every_spec_field():
    """The JSON Schema lists exactly the fields from_dict reads, at every level."""
    S = api.SCHEMA["properties"]
    pairs = [
        (set(api.SCHEMA["properties"]), api.RunSpec),
        (_schema_props(S["release"]), api.Release),
        (set(S["sources"]["items"]["properties"]), api.Source),
        (_schema_props(S["dispersion"]), api.DispersionSpec),
        (set(S["dispersion"]["anyOf"][0]["properties"]["pollutants"]["items"]["properties"]), api.PollutantSpec),
        (set(S["dispersion"]["anyOf"][0]["properties"]["grid"]["properties"]), api.GridSpec),
        (_schema_props(S["dust"]), api.DustSpec),
    ]
    for props, cls in pairs:
        assert props == api._names(cls), (cls.__name__, props ^ api._names(cls))


def test_release_times_match_the_engine_split():
    """Sub-hourly releases: the API spreads particles over the window as the engine's _subdivide_releases does."""
    from track_core import run as app
    for particles, interval, every in ((10, 15, 1), (7, 20, 2), (1, 10, 1), (100, 60, 3)):
        sched = app._build_emission_schedule_from_click(
            lat=24, lon=54, height_m=10, hours=12, particles_per_source=particles, emission_frequency_hours=every,
            release_start_hour=1, release_end_hour=9)
        sched = app._subdivide_releases(sched, interval, every)
        r = api.Release(start_hour=1, end_hour=9, every_hours=every, interval_minutes=interval, particles=particles)
        times, counts = api._release_times(r, 12, back=False)
        src = sched.sources[0]
        assert np.allclose(times, src.emission_times) and counts == src.counts(), (particles, interval, every)



def test_a_source_release_block_sets_its_mass_window():
    """A source's own release.every_hours reaches the engine as that source's mass window; a source on the run's
    release, or given releases outright, uses the run's every_hours."""
    spec = api.RunSpec.from_dict({
        "wrf_files": ["x.nc"], "hours": 12, "release": {"every_hours": 1, "particles": 4},
        "sources": [
            {"name": "Own", "lat": 24, "lon": 54, "release": {"every_hours": 4, "particles": 4}},
            {"name": "Run", "lat": 24, "lon": 54},
            {"name": "Puff", "lat": 24, "lon": 54, "releases": [[2.0, 4]]},
        ],
        "dispersion": {"pollutants": [{"name": "Gas", "rate": 2}]},
    })
    windows = {s.name: s.window_hours for s in api.schedule(spec).sources}
    assert windows == {"Own": 4, "Run": None, "Puff": None}

def _engine_run(prefix, **kw):
    from track_core import run as app
    args = dict(
        config="point_source", wrf_file=W.WRF_FILE, hours=8, noise=0.0, particles_per_source=20,
        emission_frequency=1, release_start_hour=0, release_end_hour=3, dt_minutes=30,
        point_csv="", grid_csv="", height_m=50.0, output_prefix=prefix, output_dir=OUT,
        clicked_lat=None, clicked_lon=None, release_interval_minutes=60,
    )
    args.update(kw)
    return app._run_simulation(**args)


def _centre():
    d = api.domain(W.WRF_FILE)
    return 0.5 * (d["lat_min"] + d["lat_max"]), 0.5 * (d["lon_min"] + d["lon_max"])


def test_api_dispersion_equals_the_engine_run():
    """A point source with sub-hourly releases, plume rise and a particle pollutant: the same trajectories,
    mass and grids as the engine's own clicked-source run."""
    if not _have(W.WRF_FILE):
        return
    la, lo = _centre()
    pm = D.Pollutant(name="PM10", emission_rate=3.0, bins=[(10.0, 1.0)], density=2.5, dry_method=D.DRY_SETTLING)
    grid = dict(center_lat=la, center_lon=lo, spacing=0.25, span_lat=10.0, span_lon=10.0, level_tops=[100.0],
                sample_start=0.0, sample_stop=None, average_hours=1.0)
    ref = _engine_run("ref", clicked_lat=la, clicked_lon=lo, release_interval_minutes=15, heat_mw=4.0,
                      dispersion={"setup": D.DispersionSetup([pm], apportion=True), "grid": grid})
    spec = {
        "wrf_files": [W.WRF_FILE], "hours": 8, "turbulence": 0.0, "time_step_minutes": 30, "name": "api",
        "release": {"start_hour": 0, "end_hour": 3, "particles": 20, "interval_minutes": 15},
        "sources": [{"name": "Clicked Source", "lat": la, "lon": lo, "height_m": 50.0, "heat_mw": 4.0}],
        "dispersion": {"units": "kg", "pollutants": [{"name": "PM10", "rate": 3.0, "bins": [[10.0, 100.0]],
                                                      "density": 2.5, "dry_deposition": "settling"}],
                       "grid": {"spacing_deg": 0.25, "span_lat_deg": 10, "span_lon_deg": 10, "centre": [la, lo]}},
    }
    res = api.run(spec, OUT)
    assert res.trajectories.shape == ref.trajectories.shape
    assert np.allclose(res.trajectories, ref.trajectories, equal_nan=True)
    r0, r1 = ref.dispersion.result, res.dispersion
    assert np.allclose(r0.emitted, r1.emitted) and abs(r1.emitted[0] - 12.0) < 1e-9
    assert np.allclose(r0.concentration, r1.concentration) and np.allclose(r0.deposition, r1.deposition)
    assert os.path.exists(res.files["netcdf"]) and os.path.exists(res.files["spec"])
    with open(res.files["spec"]) as f:
        saved = json.load(f)
    assert saved["spec_version"] == api.SPEC_VERSION and saved["sources"][0]["name"] == "Clicked Source"
    d = res.to_dict()
    assert d["dispersion"]["emitted"]["PM10"] == float(r1.emitted[0]) and d["particles"] == len(res.particles)
    json.dumps(d)


def test_api_dust_equals_the_engine_dust_run():
    if not _have(W.WRF_FILE):
        return
    pm = D.Pollutant(name="Dust", units="t", emission_rate=0.0, bins=[(2.5, 20.0), (10.0, 80.0)], density=2.65,
                     dry_method=D.DRY_SETTLING)
    grid = dict(center_lat=None, center_lon=None, spacing=0.5, span_lat=40.0, span_lon=40.0, level_tops=[5000.0],
                sample_start=0.0, sample_stop=None, average_hours=1.0)
    ref = _engine_run("dref", config="dust", particles_per_source=200, release_start_hour=0, release_end_hour=5,
                      height_m=0.0, release_top_m=10.0,
                      dispersion={"setup": D.DispersionSetup([pm], apportion=False), "grid": grid})
    spec = {
        "wrf_files": W.WRF_FILE, "hours": 8, "turbulence": 0.0, "time_step_minutes": 30, "name": "dust",
        "dust": {"start_hour": 0, "end_hour": 5, "particles_per_hour": 200},
        "dispersion": {"units": "t", "by_source": False,
                       "pollutants": [{"name": "Dust", "rate": 0.0, "bins": [[2.5, 20], [10, 80]], "density": 2.65,
                                       "dry_deposition": "settling"}],
                       "grid": {"spacing_deg": 0.5, "span_lat_deg": 40, "span_lon_deg": 40, "layer_tops_m": [5000]}},
    }
    res = api.run(spec, OUT)
    assert res.dispersion.emitted[0] > 0
    assert np.allclose(ref.dispersion.result.emitted, res.dispersion.emitted)
    assert np.allclose(ref.dispersion.result.concentration, res.dispersion.concentration)


def test_api_backward_gives_origin_products():
    if not _have(W.WRF_FILE):
        return
    la, lo = _centre()
    spec = {"wrf_files": [W.WRF_FILE], "hours": 24, "direction": "backward", "name": "back",
            "release": {"start_hour": 20, "end_hour": 20, "particles": 50},
            "sources": [{"name": "Receptor", "lat": la, "lon": lo, "height_m": 500}]}
    res = api.run(spec, OUT)
    assert np.allclose(res.trajectories[:, 20, 0], la, atol=1e-6)
    assert np.isnan(res.trajectories[:, 21:]).all()
    assert res.origin and "back trajectories" in res.summary


def test_validate_refuses_sources_outside_the_domain():
    if not _have(W.WRF_FILE):
        return
    spec = api.RunSpec.from_dict({"wrf_files": [W.WRF_FILE], "hours": 6,
                                  "sources": [{"name": "Far", "lat": -40.0, "lon": 0.0}]})
    try:
        api.validate(spec)
    except ValueError as e:
        assert "Outside the WRF domain" in str(e) and "Far" in str(e)
    else:
        raise AssertionError("a source outside the domain was accepted")
    too_long = api.RunSpec.from_dict({**spec.to_dict(), "hours": 99,
                                      "sources": [{"name": "A", "lat": _centre()[0], "lon": _centre()[1]}]})
    try:
        api.validate(too_long)
    except ValueError as e:
        assert "hours" in str(e)
    else:
        raise AssertionError("a run longer than the WRF files was accepted")


def test_command_line_run_and_errors():
    if not _have(W.WRF_FILE):
        return
    la, lo = _centre()
    spec = {"wrf_files": [W.WRF_FILE], "hours": 4, "name": "cli",
            "release": {"start_hour": 0, "end_hour": 1, "particles": 5},
            "sources": [{"name": "A", "lat": la, "lon": lo}],
            "dispersion": {"pollutants": [{"name": "G"}], "grid": {"spacing_deg": 0.5}}}
    path = os.path.join(OUT, "cli.json")
    with open(path, "w") as f:
        json.dump(spec, f)
    out = os.path.join(OUT, "cli_out")
    cmd = [sys.executable, "-m", "track_core"]
    p = subprocess.run(cmd + ["run", path, "--out", out, "--quiet"], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    assert json.loads(p.stdout)["name"] == "cli", "stdout must hold only the result JSON"
    with open(os.path.join(out, "result.json")) as f:
        res = json.load(f)
    assert res["particles"] == 10 and os.path.exists(res["files"]["trajectories"])
    with open(path, "w") as f:
        json.dump({**spec, "hourz": 3}, f)
    p = subprocess.run(cmd + ["--json-errors", "check", path], capture_output=True, text=True)
    assert p.returncode == 2 and "hourz" in json.loads(p.stderr)["error"]
    p = subprocess.run(cmd + ["schema"], capture_output=True, text=True)
    assert json.loads(p.stdout)["title"] == "track-core run spec"
