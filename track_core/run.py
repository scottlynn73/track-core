# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""Run orchestration: one trajectory or dispersion run from its settings to its output files."""

from __future__ import annotations

import io
import json
import math
import os
import re
import shutil
import sys
import time
import uuid
from dataclasses import dataclass
from typing import Callable, Optional, cast

import numpy as np
import pandas as pd

from .particle_emission import (
    EmissionSchedule,
    EmissionSource,
    create_custom_grid_emissions,
)
from .particle_flow_calculator import ParticleFlowCalculator, wrf_file_plan
from .dispersion import (
    DRY_METHODS,
    MASS_UNITS,
    Conversion,
    DispersionSetup,
    Pollutant,
    aq_statistics,
    apply_plume_rise,
    receptor_series,
    receptor_summary,
    write_csv,
    write_netcdf,
    write_statistics_netcdf,
)
from .dispersion_run import DustSource, run_dispersion
from .origin import ensemble_products as origin_ensemble_products, summary_lines as origin_summary_lines, \
    write_json as write_origin_json

# Relative paths resolve against TRACK_CORE_ROOT (default: three folders above this file, the root of a
# repository holding the engine in packages/). The public API passes absolute paths.
_PYTRAJ_DIR = os.environ.get(
    "TRACK_CORE_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))

# -----------------------------
# Path helpers
# -----------------------------


def _resolve_path(path: str) -> str:
    """Resolve a user-provided path relative to the repo root when needed."""
    path = (path or "").strip()
    if not path:
        return path
    if os.path.isabs(path):
        return path
    return os.path.abspath(os.path.join(_PYTRAJ_DIR, path))


def _default_point_csv_text() -> str:
    return "name,lat,lon\nsource_1,24.0,54.0\n"


def _parse_point_csv_text(csv_text: str) -> pd.DataFrame:
    """Parse and validate point source CSV text entered in the UI."""
    if not (csv_text or "").strip():
        raise ValueError("Point source CSV editor is empty.")

    df = pd.read_csv(io.StringIO(csv_text), skipinitialspace=True)
    df.columns = df.columns.str.strip()

    required = {"name", "lat", "lon"}
    missing = sorted(required - set(df.columns))
    if missing:
        raise ValueError(f"Point source CSV is missing required columns: {', '.join(missing)}")

    df = df.copy()
    df["name"] = df["name"].astype(str).str.strip()
    df["lat"] = pd.to_numeric(df["lat"], errors="coerce")
    df["lon"] = pd.to_numeric(df["lon"], errors="coerce")
    df = df[(df["name"] != "") & df["lat"].notna() & df["lon"].notna()]

    if df.empty:
        raise ValueError("Point source CSV must contain at least one valid row.")

    return df


@dataclass
class RunOutputs:
    trajectory_npz: str
    netcdf: Optional[str] = None
    statistics_netcdf: Optional[str] = None
    origin_json: Optional[str] = None
    csv: Optional[str] = None
    receptors_csv: Optional[str] = None
    receptor_table: Optional[pd.DataFrame] = None
    receptor_series: Optional[pd.DataFrame] = None
    settings_json: Optional[str] = None
    summary: str = ""
    summary_title: str = "Dispersion"
    # The run's results in memory, for callers that work on them directly (track_core.api, the worker):
    # trajectories (n_particles, n_times, 3: lat, lon, height), the hours they are at, the particle table,
    # the dispersion run (DispersionRun: .result is the DispersionResult) and the origin products of a
    # backward run.
    trajectories: Optional[np.ndarray] = None
    t_span: Optional[np.ndarray] = None
    particles_df: Optional[pd.DataFrame] = None
    dispersion: Optional[object] = None
    origin_products: Optional[dict] = None
    # What the run was, for callers that describe or draw it: the settings it ran with (run_info), the
    # emission schedule as run, the receptors and air-quality settings, the WRF files, where the outputs went,
    # and the WRF grid fields a viewer needs for terrain (lat2d, lon2d, HGT, dx, start_time).
    run_info: Optional[dict] = None
    schedule: Optional[EmissionSchedule] = None
    receptors: Optional[list] = None
    aq: Optional[dict] = None
    wrf_files: Optional[list] = None
    output_dir: Optional[str] = None
    output_prefix: Optional[str] = None
    met: Optional[dict] = None


def _compute_emission_times(
    *,
    hours: int,
    emission_frequency_hours: int,
    release_start_hour: int,
    release_end_hour: int,
) -> list[float]:
    max_hour = int(hours) - 1
    freq = int(emission_frequency_hours)
    start_hour = int(release_start_hour)
    end_hour = int(release_end_hour)

    if freq < 1:
        raise ValueError("--emission-frequency must be at least 1")
    if start_hour < 0:
        raise ValueError("--release-start-hour must be >= 0")
    if start_hour > max_hour:
        raise ValueError(
            f"--release-start-hour ({start_hour}) must be <= --hours - 1 ({max_hour})"
        )
    if end_hour < start_hour:
        raise ValueError("--release-end-hour must be >= --release-start-hour")
    if end_hour > max_hour:
        raise ValueError(
            f"--release-end-hour ({end_hour}) must be <= --hours - 1 ({max_hour})"
        )

    return [float(hour) for hour in range(start_hour, end_hour + 1, freq)]


# Release intervals / integration steps offered in the UI (all divide 60).
_STEP_MINUTES = [60, 30, 20, 15, 10, 5]


def _subdivide_releases(
    schedule: EmissionSchedule,
    release_interval_minutes: int,
    emission_frequency_hours: int,
) -> EmissionSchedule:
    """Spread each release's particles evenly over sub-hourly release times.

    A release at hour h of N particles becomes releases at h, h + interval, ...
    across its emission window (emission frequency hours long), with the N
    particles split as evenly as possible (e.g. 10 over 4 slots -> 3, 2, 3, 2).
    Totals per source are unchanged. An interval of 60 minutes leaves the
    schedule exactly as it was (on-the-hour releases).
    """
    interval = int(release_interval_minutes)
    if interval >= 60:
        return schedule
    window = 60 * int(emission_frequency_hours)
    if interval <= 0 or window % interval:
        raise ValueError(f"Release interval must divide the {window}-minute emission window.")
    n_slots = window // interval
    for source in schedule.sources:
        times, counts = [], []
        for t, n in zip(source.emission_times, source.counts()):
            for j in range(n_slots):
                # ceil-based split: slot counts differ by at most 1 and sum to n,
                # and a single particle goes out at the start of the window.
                c = -(-n * (j + 1) // n_slots) - -(-n * j // n_slots)
                if c:
                    times.append(float(t) + j * interval / 60.0)
                    counts.append(int(c))
        source.emission_times = times
        source.emission_counts = counts
    return schedule


def _build_emission_schedule_from_click(
    *,
    lat: float,
    lon: float,
    height_m: float,
    hours: int,
    particles_per_source: int,
    emission_frequency_hours: int,
    release_start_hour: int,
    release_end_hour: int,
    source_name: str = "Clicked Source",
) -> EmissionSchedule:
    emission_times = _compute_emission_times(
        hours=int(hours),
        emission_frequency_hours=int(emission_frequency_hours),
        release_start_hour=int(release_start_hour),
        release_end_hour=int(release_end_hour),
    )

    schedule = EmissionSchedule()
    schedule.add_source(
        EmissionSource(
            lat=float(lat),
            lon=float(lon),
            height=float(height_m),
            name=source_name,
            emission_rate=int(particles_per_source),
            emission_times=emission_times,
        )
    )
    return schedule


def _build_emission_schedule_from_point_csv(
    *,
    csv_path: str,
    height_m: float,
    hours: int,
    particles_per_source: int,
    emission_frequency_hours: int,
    release_start_hour: int,
    release_end_hour: int,
    pollutant_names: Optional[list] = None,
) -> EmissionSchedule:
    df = pd.read_csv(csv_path, skipinitialspace=True)
    df.columns = df.columns.str.strip()

    emission_times = _compute_emission_times(
        hours=int(hours),
        emission_frequency_hours=int(emission_frequency_hours),
        release_start_hour=int(release_start_hour),
        release_end_hour=int(release_end_hour),
    )

    def opt(row, col):
        # Optional per-source column: its value, or None when absent or blank.
        if col in df.columns and pd.notna(row[col]) and str(row[col]).strip() != "":
            return float(row[col])
        return None

    schedule = EmissionSchedule()
    for _, row in df.iterrows():
        times = emission_times
        start, end = opt(row, "release_start_hour"), opt(row, "release_end_hour")
        if start is not None or end is not None:
            times = _compute_emission_times(
                hours=int(hours),
                emission_frequency_hours=int(emission_frequency_hours),
                release_start_hour=int(start if start is not None else release_start_hour),
                release_end_hour=int(end if end is not None else release_end_hour),
            )
        height = opt(row, "height_m")
        rates = {}
        if opt(row, "emission_rate") is not None:
            rates[0] = opt(row, "emission_rate")
        for k, name in enumerate(pollutant_names or []):
            v = opt(row, f"emission_rate_{name}")
            if v is not None:
                rates[k] = v
        group = str(row["group"]).strip() if "group" in df.columns and pd.notna(row["group"]) else None
        schedule.add_source(
            EmissionSource(
                lat=float(row["lat"]),
                lon=float(row["lon"]),
                height=float(height_m if height is None else height),
                name=str(row["name"]).strip(),
                emission_rate=int(particles_per_source),
                emission_times=list(times),
                height_top=opt(row, "height_top_m"),
                mass_rate=rates or None,
                group=group or None,
                heat_mw=opt(row, "heat_mw"),
            )
        )
    return schedule


def _build_emission_schedule_from_grid_csv(
    *,
    csv_path: str,
    hours: int,
    particles_per_source: int,
    emission_frequency_hours: int,
    release_start_hour: int,
    release_end_hour: int,
) -> EmissionSchedule:
    df = pd.read_csv(csv_path, skipinitialspace=True)
    df.columns = df.columns.str.strip()

    emission_times = _compute_emission_times(
        hours=int(hours),
        emission_frequency_hours=int(emission_frequency_hours),
        release_start_hour=int(release_start_hour),
        release_end_hour=int(release_end_hour),
    )

    schedule = EmissionSchedule()

    for _, row in df.iterrows():
        source_id = str(row["source_ID"]).strip()
        min_lat = float(row["min_lat"])
        min_lon = float(row["min_lon"])
        max_lat = float(row["max_lat"])
        max_lon = float(row["max_lon"])
        grid_size = int(row["grid_size"])
        height_m = float(row["height_m"])

        temp_schedule = create_custom_grid_emissions(
            lat_range=(min_lat, max_lat),
            lon_range=(min_lon, max_lon),
            grid_size=grid_size,
            height=height_m,
            particles_per_point=int(particles_per_source),
            emission_frequency_hours=int(emission_frequency_hours),
        )

        for source in temp_schedule.sources:
            source.name = f"{source_id}_{source.name}"
            source.group = source_id
            source.emission_times = list(emission_times)
            schedule.add_source(source)

    return schedule


def _build_emission_schedule_area(
    *,
    box: tuple,
    height_m: float,
    hours: int,
    particles_per_source: int,
    emission_frequency_hours: int,
    release_start_hour: int,
    release_end_hour: int,
) -> EmissionSchedule:
    """One area source: each release's particles placed at random in the box
    (lat_min, lat_max, lon_min, lon_max)."""
    emission_times = _compute_emission_times(
        hours=int(hours),
        emission_frequency_hours=int(emission_frequency_hours),
        release_start_hour=int(release_start_hour),
        release_end_hour=int(release_end_hour),
    )
    la0, la1, lo0, lo1 = box
    schedule = EmissionSchedule()
    schedule.add_source(EmissionSource(
        lat=0.5 * (la0 + la1), lon=0.5 * (lo0 + lo1), height=float(height_m), name="Area source",
        emission_rate=int(particles_per_source), emission_times=emission_times, area=tuple(box),
    ))
    return schedule


_DOMAIN_CACHE: dict = {}


def _wrf_domain(files) -> dict:
    """Outline (boundary polygon), bounds and times of one WRF file or a list
    of consecutive files (cached; reads only coordinates and times)."""
    files = [files] if isinstance(files, str) else list(files)
    key = tuple(sorted((f, os.path.getmtime(f)) for f in files))
    if key in _DOMAIN_CACHE:
        return _DOMAIN_CACHE[key]
    from netCDF4 import Dataset
    kept, slices, times = wrf_file_plan(files)
    with Dataset(kept[0]) as nc:
        lat2d = np.asarray(nc.variables["XLAT"][0])
        lon2d = np.asarray(nc.variables["XLONG"][0])
    ring_lat = np.concatenate([lat2d[0, :], lat2d[1:, -1], lat2d[-1, ::-1][1:], lat2d[::-1, 0][1:]])
    ring_lon = np.concatenate([lon2d[0, :], lon2d[1:, -1], lon2d[-1, ::-1][1:], lon2d[::-1, 0][1:]])
    info = {
        "files": kept, "times": times, "hours": len(times),
        "lat_min": float(lat2d.min()), "lat_max": float(lat2d.max()),
        "lon_min": float(lon2d.min()), "lon_max": float(lon2d.max()),
        "ring_lat": ring_lat, "ring_lon": ring_lon,
    }
    _DOMAIN_CACHE[key] = info
    return info


def _inside_ring(ring_x, ring_y, x: float, y: float) -> bool:
    """Whether (x, y) lies inside the closed polygon ring (even-odd rule)."""
    xs, ys = np.asarray(ring_x, dtype=float), np.asarray(ring_y, dtype=float)
    x0, y0, x1, y1 = xs, ys, np.roll(xs, -1), np.roll(ys, -1)
    crosses = (y0 > y) != (y1 > y)
    with np.errstate(divide="ignore", invalid="ignore"):
        xc = x0 + (y - y0) * (x1 - x0) / (y1 - y0)
    return bool(np.count_nonzero(crosses & (x < xc)) % 2)


def _outside_domain(domain: dict, points) -> list:
    """Names of (name, lat, lon) points outside the WRF domain outline."""
    return [name for name, lat, lon in points if not _inside_ring(domain["ring_lon"], domain["ring_lat"], lon, lat)]


def _parse_receptors(text: str) -> list:
    """Receptors from 'name, lat, lon' lines."""
    out = []
    for line in (text or "").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = [x.strip() for x in line.split(",")]
        if len(parts) < 3:
            raise ValueError(f"Receptor line '{line}' needs a name, latitude and longitude.")
        try:
            out.append((parts[0], float(parts[1]), float(parts[2])))
        except ValueError:
            raise ValueError(f"Receptor line '{line}': latitude and longitude must be numbers.")
    return out


class _RunProgress:
    """Turns stage-by-stage progress of a run into an overall fraction.

    Stage weights are shares of a measured run's time (500 particles per
    source, 14 sites, 2026-09-30); the trajectory
    stage reports real progress (particles done), the others report start and
    end. ``report`` receives a dict with stage, step, steps, stage_frac,
    overall, detail and stage_eta (seconds left in the stage, or None).
    """

    def __init__(self, report: Optional[Callable[[dict], None]], with_disp: bool = False):
        stages = [
            ("load", "Loading WRF data", 0.05),
            ("traj", "Calculating dispersion" if with_disp else "Calculating trajectories", 0.62),
            ("save", "Saving results", 0.08),
        ]
        total = sum(w for _, _, w in stages)
        self._report = report
        self._keys = [k for k, _, _ in stages]
        self._info = {}
        start = 0.0
        for key, label, weight in stages:
            self._info[key] = (start / total, weight / total, label)
            start += weight
        self._baseline: dict = {}  # stage -> (time, fraction) of its first real progress

    def __call__(self, key: str, frac: float = 0.0, detail: str = "") -> None:
        if self._report is None or key not in self._info:
            return
        now = time.time()
        start, width, label = self._info[key]
        frac = min(max(frac, 0.0), 1.0)
        # Time left from the rate since the stage's first progress report, so
        # start-up costs (e.g. compiling the kernel) do not inflate it.
        eta = None
        if frac > 0.0:
            t_b, f_b = self._baseline.setdefault(key, (now, frac))
            if frac - f_b > 0.05 and frac < 1.0:
                eta = (now - t_b) * (1.0 - frac) / (frac - f_b)
        self._report({
            "stage": label,
            "step": self._keys.index(key) + 1,
            "steps": len(self._keys),
            "stage_frac": frac,
            "overall": start + width * frac,
            "detail": detail,
            "stage_eta": eta,
        })


def _below_boundary_layer(met: dict, trajectories: np.ndarray) -> Optional[np.ndarray]:
    """(n, nt) True where a particle is below the WRF boundary-layer top (PBLH
    at its nearest grid cell and output hour, at least the model's minimum)."""
    pblh = met.get("pblh")
    if pblh is None:
        return None
    from scipy.spatial import cKDTree
    from .trajectory_utils import PBL_MIN_HEIGHT
    lat2d, lon2d = np.asarray(met["lat2d"]), np.asarray(met["lon2d"])
    c = math.cos(math.radians(float(np.mean(lat2d))))
    tree = cKDTree(np.c_[lat2d.ravel(), lon2d.ravel() * c])
    n, nt, _ = trajectories.shape
    below = np.zeros((n, nt), dtype=bool)
    for k in range(min(nt, pblh.shape[0])):
        ok = np.isfinite(trajectories[:, k, 0])
        if not ok.any():
            continue
        _, cell = tree.query(np.c_[trajectories[ok, k, 0], trajectories[ok, k, 1] * c])
        zi = np.maximum(pblh[k].ravel()[cell], PBL_MIN_HEIGHT)
        below[np.flatnonzero(ok), k] = trajectories[ok, k, 2] <= zi
    return below


def _origin_products(calculator, trajectories, particles_df, t_span, noise: float):
    """Origin probabilities per receptor and arrival hour from a backward run
    (see origin), each with its own mean-wind back trajectory."""
    det = {}
    if noise > 0:
        df = particles_df.assign(_arr=np.rint(particles_df["emission_time"].to_numpy(dtype=float)).astype(int))
        rows = df.groupby(["source_name", "_arr"], sort=False).agg(
            lat=("lat", "first"), lon=("lon", "first"), height=("height", "first"),
            emission_time=("emission_time", "max")).reset_index()
        keep = calculator.noise_scale
        calculator.noise_scale = 0.0
        try:
            mean_wind = calculator._integrate(rows[["lat", "lon", "height", "emission_time"]], mode="backward")
        finally:
            calculator.noise_scale = keep
        det = {(name, int(h)): mean_wind[i] for i, (name, h) in enumerate(zip(rows["source_name"], rows["_arr"]))}
    dx_deg = float(calculator.met.get("dx", 11119.5)) / 111195.0
    spacing = max(0.05, round(dx_deg, 2))
    products = origin_ensemble_products(trajectories, t_span, particles_df, spacing=spacing, deterministic=det,
                                        below_bl=_below_boundary_layer(calculator.met, trajectories))
    for p in products:   # a clicked point is the receptor here
        if p["name"] == "Clicked Source":
            p["name"] = "Clicked receptor"
    return products


def _run_simulation(
    *,
    config: str,
    wrf_file: str,
    hours: int,
    noise: float,
    particles_per_source: int,
    emission_frequency: int,
    release_start_hour: int,
    release_end_hour: int,
    dt_minutes: int,
    point_csv: str,
    grid_csv: str,
    height_m: float,
    output_prefix: Optional[str],
    output_dir: str,
    clicked_lat: Optional[float],
    clicked_lon: Optional[float],
    release_interval_minutes: int = 60,
    progress: Optional[Callable[[dict], None]] = None,
    release_top_m: float = 0.0,
    dispersion: Optional[dict] = None,
    area_box: Optional[tuple] = None,
    heat_mw: float = 0.0,
    receptors: Optional[list] = None,
    aq: Optional[dict] = None,
    settings: Optional[dict] = None,
    dust_scheme: str = "wrf",
    dust_threshold_factor: float = 1.0,
    dust_scale: float = 1.0,
    direction: str = "forward",
    schedule: Optional[EmissionSchedule] = None,
    schedule_dust: Optional[dict] = None,
) -> RunOutputs:
    """Run one simulation. ``wrf_file`` is a file or a list of consecutive
    files. ``dispersion`` switches on dispersion mode: {"setup":
    DispersionSetup, "grid": dict of ConcentrationGrid fields (centre None =
    middle of the releases)}. config 'area' releases from area_box; 'dust'
    (dispersion only) emits HYSPLIT PM10 dust from desert cells in area_box
    (None = the whole domain). heat_mw gives the clicked / area source a
    buoyant plume rise. receptors [(name, lat, lon)] and aq (window_hours,
    threshold, percentile) add receptor time series and statistics.
    settings (the UI values) are saved with the outputs. direction
    'backward' runs back trajectories (Trajectories mode only): the sources
    are receptors and the release hours arrival hours; each particle is
    followed back to hour 0. With turbulence the receptors' ensembles are
    also turned into origin probabilities (outputs.origin_products, written
    to outputs.origin_json). config
    'schedule' runs the caller's own sources (``schedule``) as they are:
    each release at its own times with its own particle counts, heights,
    areas and mass rates, forward or (as arrival times) backward; the
    release hours, interval and frequency settings do not apply to it.
    schedule_dust (config 'schedule' in dispersion mode) adds dust emission to
    the schedule's sources: {"hours": [h0, h1], "particles_per_hour": n},
    over area_box with the dust_* settings, released from the ground to 10 m."""
    if direction not in ("forward", "backward"):
        raise ValueError(f"Unknown direction {direction!r}: use 'forward' or 'backward'.")
    back = direction == "backward"
    if back and dispersion is not None:
        raise ValueError("Back trajectories run in Trajectories mode; Dispersion mode runs forward only.")
    if back and config == "dust":
        raise ValueError("Dust emission runs forward only.")
    if int(dt_minutes) not in _STEP_MINUTES:
        raise ValueError(f"Maximum time step must be one of {_STEP_MINUTES} minutes.")
    wrf_files = [wrf_file] if isinstance(wrf_file, str) else list(wrf_file)
    wrf_files = [_resolve_path(f) for f in wrf_files if f]
    point_csv = _resolve_path(point_csv)
    grid_csv = _resolve_path(grid_csv)
    output_dir = _resolve_path(output_dir)

    if not wrf_files:
        raise ValueError("Select a WRF file.")
    for f in wrf_files:
        if not os.path.exists(f):
            raise FileNotFoundError(f"WRF file not found: {f}")
    domain = _wrf_domain(wrf_files)
    if hours > domain["hours"]:
        raise ValueError(f"Hours of output ({hours}) is more than the {domain['hours']} hours "
                         "in the selected WRF file(s).")
    wrf_file = wrf_files[0] if len(wrf_files) == 1 else wrf_files

    if hours < 2:
        raise ValueError("--hours must be at least 2")

    os.makedirs(output_dir, exist_ok=True)

    t_span = np.linspace(0, hours - 1, hours)

    if config == "point_source":
        clicked_ok = clicked_lat is not None and clicked_lon is not None

        if clicked_ok:
            assert clicked_lat is not None and clicked_lon is not None
            schedule = _build_emission_schedule_from_click(
                lat=float(clicked_lat),
                lon=float(clicked_lon),
                height_m=float(height_m),
                hours=int(hours),
                particles_per_source=int(particles_per_source),
                emission_frequency_hours=int(emission_frequency),
                release_start_hour=int(release_start_hour),
                release_end_hour=int(release_end_hour),
            )
        else:
            if not os.path.exists(point_csv):
                raise FileNotFoundError(
                    "No source point given and the point CSV was not found: "
                    f"{point_csv}"
                )
            schedule = _build_emission_schedule_from_point_csv(
                csv_path=point_csv,
                height_m=float(height_m),
                hours=int(hours),
                particles_per_source=int(particles_per_source),
                emission_frequency_hours=int(emission_frequency),
                release_start_hour=int(release_start_hour),
                release_end_hour=int(release_end_hour),
                pollutant_names=[p.name for p in dispersion["setup"].pollutants] if dispersion else None,
            )
    elif config == "grid":
        if not os.path.exists(grid_csv):
            raise FileNotFoundError(f"Grid CSV not found: {grid_csv}")
        schedule = _build_emission_schedule_from_grid_csv(
            csv_path=grid_csv,
            hours=int(hours),
            particles_per_source=int(particles_per_source),
            emission_frequency_hours=int(emission_frequency),
            release_start_hour=int(release_start_hour),
            release_end_hour=int(release_end_hour),
        )
    elif config == "area":
        if area_box is None:
            raise ValueError("Give the area source's latitude and longitude limits.")
        schedule = _build_emission_schedule_area(
            box=area_box,
            height_m=float(height_m),
            hours=int(hours),
            particles_per_source=int(particles_per_source),
            emission_frequency_hours=int(emission_frequency),
            release_start_hour=int(release_start_hour),
            release_end_hour=int(release_end_hour),
        )
    elif config == "schedule":
        if schedule is None or not schedule.sources:
            raise ValueError("config 'schedule' needs a schedule with at least one source.")
        times = [t for src in schedule.sources for t in src.emission_times]
        # releases spread over the last hour (sub-hourly release intervals) end before hour `hours`
        if min(times) < 0 or max(times) >= hours:
            raise ValueError(f"The sources release between hours {min(times):g} and {max(times):g}, outside "
                             f"the run's hours 0 to {hours - 1}.")
    elif config == "dust":
        if dispersion is None:
            raise ValueError("Dust emission needs Dispersion mode (it computes the emitted mass).")
        _compute_emission_times(hours=int(hours), emission_frequency_hours=1,
                                release_start_hour=int(release_start_hour), release_end_hour=int(release_end_hour))
        schedule = EmissionSchedule()
    else:
        raise ValueError(f"Unknown config: {config}")

    # Sources must be inside the WRF domain (for dust, at least part of the area).
    points = [(s.name, s.lat, s.lon) for s in schedule.sources]
    if area_box is not None and config in ("area", "dust"):
        la0, la1, lo0, lo1 = area_box
        corners = [("an area corner", a, b) for a in (la0, la1) for b in (lo0, lo1)]
        # Dust only needs the area to overlap the domain: dust_emissions reports
        # an area with no desert cells inside it.
        points = corners if config == "area" else []
    outside = _outside_domain(domain, points)
    if outside:
        names = list(dict.fromkeys(outside))
        listed = ", ".join(names[:5]) + (f" and {len(names) - 5} more" if len(names) > 5 else "")
        raise ValueError(
            f"Outside the WRF domain (lat {domain['lat_min']:.2f} to {domain['lat_max']:.2f}, "
            f"lon {domain['lon_min']:.2f} to {domain['lon_max']:.2f}): {listed}."
        )
    if heat_mw and config in ("point_source", "area"):
        for s in schedule.sources:
            if s.heat_mw is None:
                s.heat_mw = float(heat_mw)

    if not output_prefix:
        output_prefix = config
    # Append a short unique ID so concurrent users don't overwrite each other
    output_prefix = f"{output_prefix}_{uuid.uuid4().hex[:8]}"

    if config == "schedule":
        pass   # the caller's releases stand as given (arrival times when backward)
    elif back:
        # Arrivals every N hours counted back from the last arrival hour, each on the hour:
        # spreading them over sub-hourly slots would mix arrival times.
        step = max(int(emission_frequency), 1)
        arrivals = [float(h) for h in range(int(release_end_hour), int(release_start_hour) - 1, -step)][::-1]
        for source in schedule.sources:
            per = source.counts()[0] if source.emission_times else int(particles_per_source)
            source.emission_times = list(arrivals)
            source.emission_counts = [int(per)] * len(arrivals)
    else:
        schedule = _subdivide_releases(schedule, int(release_interval_minutes), int(emission_frequency))
    # Vertical line sources: spread each release up to the release top.
    for source in schedule.sources:
        if source.height_top is None and release_top_m and float(release_top_m) > source.height:
            source.height_top = float(release_top_m)

    stage = _RunProgress(progress, with_disp=dispersion is not None)

    stage("load", 0.0, ", ".join(os.path.basename(f) for f in wrf_files))
    calculator = ParticleFlowCalculator(wrf_file, t_span, float(noise), int(dt_minutes))

    def _traj_progress(done, total, waiting=False):
        if waiting:
            stage("traj", 0.0, "Waiting for another run to finish…")
        else:
            stage("traj", done / max(total, 1), f"{done:,} of {total:,} particles")

    stage("traj", 0.0, "Starting…")
    result = None
    if dispersion is None:
        particles_df = schedule.generate_particles()
        if not back:   # a receptor has no plume rise
            for name, rise in apply_plume_rise(particles_df, calculator.met, schedule.sources).items():
                print(f"Plume rise at {name}: up to {rise:.0f} m")
        trajectories, particles_df = calculator.calculate_all_particles(
            schedule,
            mode=direction,
            use_multiprocessing=True,
            progress=_traj_progress,
            particles_df=particles_df,
        )
    else:
        setup = dispersion["setup"]
        dust = None
        if config == "schedule" and schedule_dust:
            h0, h1 = (int(h) for h in schedule_dust["hours"])
            if h0 <= h1:
                dust = DustSource(
                    box=area_box, hours=list(range(h0, h1 + 1)),
                    particles_per_hour=int(schedule_dust["particles_per_hour"]),
                    scheme=str(dust_scheme), threshold_factor=float(dust_threshold_factor), scale=float(dust_scale),
                )
        if config == "dust":
            dust = DustSource(
                box=area_box, hours=list(range(int(release_start_hour), int(release_end_hour) + 1)),
                particles_per_hour=int(particles_per_source), height=float(height_m),
                height_top=float(release_top_m) if release_top_m and release_top_m > height_m else None,
                scheme=str(dust_scheme), threshold_factor=float(dust_threshold_factor), scale=float(dust_scale),
            )
        run = run_dispersion(calculator, setup, dispersion["grid"],
                             schedule=schedule if config != "dust" else None,
                             emission_frequency=float(emission_frequency), dust=dust, progress=_traj_progress)
        result = run.result
        trajectories, particles_df = run.trajectories, run.particles_df
        grid = run.grid
        names = ", ".join(p.name for p in setup.pollutants)
        print(f"Dispersion: {names}, {len(particles_df)} particles, "
              f"{result.emitted_mass:.4g} {setup.units} released; grid {grid.spacing:g} deg over "
              f"{grid.span_lat:g} x {grid.span_lon:g} deg, layers {list(grid.level_tops)} m, "
              f"{grid.average_hours:g} h averages; source groups: {', '.join(result.groups)}")
        for note in run.notes:
            print(note)

    stage("save", 0.0)
    trajectory_file = os.path.join(output_dir, f"{output_prefix}_trajectories.npz")
    calculator.save_trajectories(trajectories, particles_df, trajectory_file)

    outputs = RunOutputs(trajectory_npz=trajectory_file, trajectories=trajectories, t_span=t_span,
                         particles_df=particles_df, dispersion=run if dispersion is not None else None)
    origin_products = None
    start_time = str(calculator.met.get("start_time", ""))
    if back:
        origin_products = _origin_products(calculator, trajectories, particles_df, t_span, float(noise))
        outputs.origin_products = origin_products
        outputs.origin_json = write_origin_json(
            origin_products, os.path.join(output_dir, f"{output_prefix}_origin.json"), start_time=start_time)
        outputs.summary = "\n".join(f"- {line}" for line in origin_summary_lines(origin_products))
        outputs.summary_title = "Where the air came from"
    if settings is not None:
        outputs.settings_json = os.path.join(output_dir, f"{output_prefix}_settings.json")
        with open(outputs.settings_json, "w", encoding="utf-8") as f:
            json.dump(settings, f, indent=2, default=str)
    aq = dict(aq or {})
    receptors = list(receptors or [])
    if result is not None:
        outputs.netcdf = write_netcdf(result, os.path.join(output_dir, f"{output_prefix}_dispersion.nc"))
        outputs.csv = write_csv(result, os.path.join(output_dir, f"{output_prefix}_dispersion.csv"))
        conc_units, conc_f, dep_units, dep_f = MASS_UNITS[result.units]
        avg_h = result.average_hours
        window = float(aq.get("window_hours") or avg_h)
        outputs.statistics_netcdf = write_statistics_netcdf(
            result, os.path.join(output_dir, f"{output_prefix}_statistics.nc"), window,
            aq.get("threshold"), aq.get("percentile"))
        lines = []
        sampled_h = float(result.period_edges[-1] - result.period_edges[0])
        complete = window <= sampled_h + 1e-9
        for s_i, p in enumerate(result.pollutants):
            st = aq_statistics(result, s_i, 0, window, aq.get("threshold"), aq.get("percentile"))
            released = f"{result.emitted[s_i]:.4g} {result.units} released"
            if result.emitted[s_i] == 0 and any(c.target == s_i for c in result.conversions):
                released = "formed by conversion (none released)"
            line = (f"{p.name}: {released}; highest {avg_h:g}-hour "
                    f"average {st['max_period'].max():.3g} {conc_units}")
            if not complete:
                line += (f"; no complete {window:g}-hour average (the run samples {sampled_h:g} hours: "
                         f"a {window:g}-hour average needs a longer run)")
            elif window != avg_h:
                line += f", highest {window:g}-hour rolling average {st['max_rolling'].max():.3g} {conc_units}"
            if aq.get("threshold") is not None and complete:
                line += f", up to {int(st['exceedances'].max())} {window:g}-hour averages above {aq['threshold']:g}"
            line += f"; highest net deposition {result.deposition[s_i].sum(axis=0).max() * dep_f:.3g} {dep_units}"
            lines.append(line)
        lines += run.notes
        outputs.summary = "\n".join(f"- {line}" for line in lines)
        if receptors:
            outputs.receptor_series = receptor_series(result, receptors)
            outputs.receptor_table = receptor_summary(result, receptors, window, aq.get("threshold"),
                                                      aq.get("percentile"))
            outputs.receptors_csv = os.path.join(output_dir, f"{output_prefix}_receptors.csv")
            outputs.receptor_series.to_csv(outputs.receptors_csv, index=False, float_format="%.6g")
            outputs.receptor_table.to_csv(outputs.receptors_csv.replace(".csv", "_summary.csv"),
                                          index=False, float_format="%.6g")

    outputs.run_info = dict(
        config=config, direction=direction, hours=int(hours), turbulence=float(noise),
        particles_per_source=int(particles_per_source), emission_frequency_hours=int(emission_frequency),
        release_start_hour=int(release_start_hour), release_end_hour=int(release_end_hour),
        release_interval_minutes=int(release_interval_minutes), time_step_minutes=int(dt_minutes),
        height_m=float(height_m), release_top_m=float(release_top_m or 0.0), heat_mw=float(heat_mw or 0.0),
        clicked_lat=clicked_lat, clicked_lon=clicked_lon, point_csv=point_csv, grid_csv=grid_csv,
        area_box=tuple(area_box) if area_box is not None else None, start_time=start_time,
        resuspension_factor=(float(dispersion["setup"].resuspension_factor)
                             if dispersion is not None and result is not None and result.resuspended is not None
                             else None),
    )
    outputs.schedule = schedule
    outputs.receptors = receptors
    outputs.aq = aq
    outputs.wrf_files = wrf_files
    outputs.output_dir = output_dir
    outputs.output_prefix = output_prefix
    outputs.met = {k: calculator.met[k] for k in ("lat2d", "lon2d", "HGT", "dx", "start_time") if k in calculator.met}
    return outputs
