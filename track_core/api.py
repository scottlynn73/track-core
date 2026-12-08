# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""The engine's public interface: describe a run as a RunSpec (or its JSON form), run it, get the results.

    from track_core import api

    spec = api.RunSpec.from_dict(json.load(open("spec.json")))
    api.validate(spec)                  # the checks a run makes before it computes, in about a second
    result = api.run(spec, "out/")      # trajectories, concentration and deposition, origin products, files
    print(result.summary)

A RunSpec says which WRF files drive the run, how long it runs, which sources release particles when, and
(for a Dispersion run) the pollutants, the concentration grid and the receptors. SCHEMA is its JSON Schema,
and the command line (python -m track_core, or track-core) runs a spec file. See the package README.

The interface is versioned: a spec carries "spec_version": 1, and SPEC_VERSION is the version this engine
reads. Fields may be added within a version; a field's meaning does not change within it.
"""

from __future__ import annotations

import json
import math
import os
from collections.abc import Callable
from dataclasses import asdict, dataclass, field, fields
from typing import Any

import numpy as np
import pandas as pd

from .dispersion import (
    DRY_EXPLICIT,
    DRY_NONE,
    DRY_RESISTANCE,
    DRY_SETTLING,
    DUST_SCHEMES,
    MASS_UNITS,
    Conversion,
    DispersionResult,
    DispersionSetup,
    Pollutant,
)
from .particle_emission import EmissionSchedule, EmissionSource

SPEC_VERSION = 1

# Integration steps (minutes) the engine offers, and the sub-hourly release intervals (all divide 60).
TIME_STEPS_MINUTES = (60, 30, 20, 15, 10, 5)
RELEASE_INTERVALS_MINUTES = (60, 30, 20, 15, 10, 5)

DRY_DEPOSITION = {"none": DRY_NONE, "explicit": DRY_EXPLICIT, "settling": DRY_SETTLING,
                  "resistance": DRY_RESISTANCE}

MAX_POLLUTANTS = 4


# --------------------------------------------------------------------------------------------------------------
# The spec
# --------------------------------------------------------------------------------------------------------------

def _take(d: Any, where: str, allowed: set[str]) -> dict:
    """d as a dict, refusing keys the spec does not have (a typo would otherwise be ignored silently)."""
    if d is None:
        return {}
    if not isinstance(d, dict):
        raise ValueError(f"{where} must be an object.")
    extra = sorted(set(d) - allowed)
    if extra:
        raise ValueError(f"{where}: unknown field(s) {', '.join(extra)}; the fields are {', '.join(sorted(allowed))}.")
    return d


def _names(cls) -> set[str]:
    return {f.name for f in fields(cls)}


def _opt_float(v) -> float | None:
    if v is None:
        return None
    v = float(v)
    return None if math.isnan(v) else v


@dataclass
class Release:
    """When a source releases: every `every_hours` hours from start_hour to end_hour (None: the run's last
    hour), `particles` particles each time. Forward runs spread each release's particles over sub-hourly
    times `interval_minutes` apart (60: all on the hour). In a backward run the hours are arrival hours,
    counted back from end_hour."""
    start_hour: int = 0
    end_hour: int | None = None
    every_hours: int = 1
    interval_minutes: int = 60
    particles: int = 100

    @classmethod
    def from_dict(cls, d: Any, where: str = "release") -> Release:
        d = _take(d, where, _names(cls))
        r = cls(**{k: v for k, v in d.items()})
        r.start_hour, r.every_hours = int(r.start_hour), int(r.every_hours)
        r.end_hour = None if r.end_hour is None else int(r.end_hour)
        r.interval_minutes, r.particles = int(r.interval_minutes), int(r.particles)
        return r

    def check(self, hours: int, where: str) -> None:
        end = hours - 1 if self.end_hour is None else self.end_hour
        if self.every_hours < 1:
            raise ValueError(f"{where}: every_hours must be at least 1.")
        if not 0 <= self.start_hour <= end <= hours - 1:
            raise ValueError(f"{where}: release hours {self.start_hour} to {end} must lie in the run's hours "
                             f"0 to {hours - 1}, start first.")
        if self.interval_minutes not in RELEASE_INTERVALS_MINUTES:
            raise ValueError(f"{where}: interval_minutes must be one of {list(RELEASE_INTERVALS_MINUTES)}.")
        if (60 * self.every_hours) % self.interval_minutes:
            raise ValueError(f"{where}: interval_minutes must divide the {60 * self.every_hours}-minute release window.")
        if self.particles < 1:
            raise ValueError(f"{where}: particles must be at least 1.")


@dataclass
class Source:
    """One source. A point (lat, lon) at height_m, a vertical line from height_m to top_m, or an area: box
    [lat_min, lat_max, lon_min, lon_max], each release's particles placed at random in it.

    rates: mass per hour by pollutant name (Dispersion runs; missing pollutants take the pollutant's own
    rate). release overrides the run's release; releases gives the release times outright as
    [[hour, particles], ...] (hours may be fractional), and overrides both. group puts sources together in
    the per-source results (default: the name). heat_mw gives the source buoyant plume rise (forward)."""
    name: str
    lat: float | None = None
    lon: float | None = None
    height_m: float = 10.0
    top_m: float | None = None
    box: list | None = None
    rates: dict | None = None
    release: Release | None = None
    releases: list | None = None
    group: str | None = None
    heat_mw: float | None = None

    @classmethod
    def from_dict(cls, d: Any, where: str = "source") -> Source:
        d = dict(_take(d, where, _names(cls)))
        if not str(d.get("name") or "").strip():
            raise ValueError(f"{where}: give the source a name.")
        if d.get("release") is not None:
            d["release"] = Release.from_dict(d["release"], f"{where}.release")
        s = cls(**d)
        s.name = str(s.name).strip()
        s.lat, s.lon, s.top_m, s.heat_mw = (_opt_float(v) for v in (s.lat, s.lon, s.top_m, s.heat_mw))
        s.height_m = float(s.height_m)
        if s.box is not None:
            if len(s.box) != 4:
                raise ValueError(f"{where}: box is [lat_min, lat_max, lon_min, lon_max].")
            s.box = [float(v) for v in s.box]
            la0, la1, lo0, lo1 = s.box
            if la1 <= la0 or lo1 <= lo0:
                raise ValueError(f"{where}: box maximum latitude / longitude must be above the minimum.")
            if s.lat is None and s.lon is None:
                s.lat, s.lon = 0.5 * (la0 + la1), 0.5 * (lo0 + lo1)
        if s.lat is None or s.lon is None:
            raise ValueError(f"{where}: give lat and lon, or an area box.")
        if s.rates is not None:
            if not isinstance(s.rates, dict):
                raise ValueError(f"{where}: rates maps pollutant names to mass per hour.")
            s.rates = {str(k): float(v) for k, v in s.rates.items()}
        if s.releases is not None:
            try:
                s.releases = [[float(h), int(n)] for h, n in s.releases]
            except (TypeError, ValueError):
                raise ValueError(f"{where}: releases is [[hour, particles], ...].") from None
            if not s.releases or any(n < 1 for _, n in s.releases):
                raise ValueError(f"{where}: releases needs at least one [hour, particles] with particles >= 1.")
        if s.top_m is not None and s.top_m <= s.height_m:
            raise ValueError(f"{where}: top_m must be above height_m.")
        return s


@dataclass
class PollutantSpec:
    """A pollutant. Particles have bins [[diameter µm, mass %], ...]; no bins is a gas. rate is the mass per
    hour per source (units from the dispersion block). dry_deposition: none, explicit (dry_velocity m/s),
    settling (particles) or resistance (gases: molecular_weight, reactivity, diffusivity_ratio, dry_henry).
    Wet removal: henry (gases, M/atm), in_cloud and below_cloud (particles). half_life_days: radioactive decay."""
    name: str
    rate: float = 1.0
    bins: list | None = None
    density: float = 1.0
    shape: float = 1.0
    dry_deposition: str = "none"
    dry_velocity: float = 0.0
    henry: float = 0.0
    in_cloud: float = 0.0
    below_cloud: float = 0.0
    half_life_days: float = 0.0
    molecular_weight: float = 0.0
    reactivity: float = 0.0
    diffusivity_ratio: float = 0.0
    dry_henry: float = 0.0

    @classmethod
    def from_dict(cls, d: Any, where: str = "pollutant") -> PollutantSpec:
        d = _take(d, where, _names(cls))
        if not str(d.get("name") or "").strip():
            raise ValueError(f"{where}: give the pollutant a name.")
        p = cls(**d)
        p.name = str(p.name).strip()
        if p.dry_deposition not in DRY_DEPOSITION:
            raise ValueError(f"{where}: dry_deposition is one of {', '.join(DRY_DEPOSITION)}.")
        if p.bins is not None:
            try:
                p.bins = [[float(a), float(b)] for a, b in p.bins]
            except (TypeError, ValueError):
                raise ValueError(f"{where}: bins is [[diameter µm, mass %], ...].") from None
            if not p.bins:
                p.bins = None
        for k in ("rate", "density", "shape", "dry_velocity", "henry", "in_cloud", "below_cloud",
                  "half_life_days", "molecular_weight", "reactivity", "diffusivity_ratio", "dry_henry"):
            setattr(p, k, float(getattr(p, k)))
        return p

    def pollutant(self, units: str) -> Pollutant:
        particles = bool(self.bins)
        return Pollutant(
            name=self.name, units=units, emission_rate=self.rate,
            bins=[(d, f) for d, f in (self.bins or [])], density=self.density, shape=self.shape,
            dry_method=DRY_DEPOSITION[self.dry_deposition], dry_velocity=self.dry_velocity,
            henry=0.0 if particles else self.henry,
            in_cloud=self.in_cloud if particles else 0.0, below_cloud=self.below_cloud if particles else 0.0,
            half_life_days=self.half_life_days,
            molecular_weight=0.0 if particles else self.molecular_weight,
            reactivity=0.0 if particles else self.reactivity,
            diffusivity_ratio=0.0 if particles else self.diffusivity_ratio,
            dry_henry=0.0 if particles else self.dry_henry,
        )


@dataclass
class GridSpec:
    """The concentration grid: spacing_deg cells over span_lat_deg x span_lon_deg centred on centre
    [lat, lon] (None: the middle of the releases), layers with tops layer_tops_m (m above ground,
    ascending), averaged over averaging_hours from sample_start_hour to sample_stop_hour (None: the end)."""
    spacing_deg: float = 0.05
    span_lat_deg: float = 10.0
    span_lon_deg: float = 10.0
    centre: list | None = None
    layer_tops_m: list = field(default_factory=lambda: [100.0])
    averaging_hours: float = 1.0
    sample_start_hour: float = 0.0
    sample_stop_hour: float | None = None

    @classmethod
    def from_dict(cls, d: Any, where: str = "dispersion.grid") -> GridSpec:
        g = cls(**_take(d, where, _names(cls)))
        g.spacing_deg, g.span_lat_deg, g.span_lon_deg = (float(v) for v in
                                                         (g.spacing_deg, g.span_lat_deg, g.span_lon_deg))
        if g.centre is not None:
            if len(g.centre) != 2:
                raise ValueError(f"{where}: centre is [lat, lon].")
            g.centre = [float(v) for v in g.centre]
        g.layer_tops_m = [float(v) for v in (g.layer_tops_m if isinstance(g.layer_tops_m, list)
                                             else [g.layer_tops_m])]
        g.averaging_hours, g.sample_start_hour = float(g.averaging_hours), float(g.sample_start_hour)
        g.sample_stop_hour = _opt_float(g.sample_stop_hour)
        return g

    def engine(self) -> dict:
        c = self.centre or [None, None]
        return dict(center_lat=c[0], center_lon=c[1], spacing=self.spacing_deg, span_lat=self.span_lat_deg,
                    span_lon=self.span_lon_deg, level_tops=list(self.layer_tops_m),
                    sample_start=self.sample_start_hour, sample_stop=self.sample_stop_hour,
                    average_hours=self.averaging_hours)


@dataclass
class DispersionSpec:
    """Dispersion: pollutants (up to 4) in mass units g, kg, t or Bq; conversions
    [{"from": name, "to": name, "rate_pct_per_hour": r, "mass_factor": f}]; by_source keeps per-source-group
    results; resuspension_factor_per_m lifts deposited particles; receptors [{"name", "lat", "lon"}] get
    time series; aq sets the statistics' window_hours, limit and percentile."""
    pollutants: list
    units: str = "kg"
    conversions: list = field(default_factory=list)
    by_source: bool = True
    resuspension_factor_per_m: float = 0.0
    grid: GridSpec = field(default_factory=GridSpec)
    receptors: list = field(default_factory=list)
    aq: dict = field(default_factory=dict)

    @classmethod
    def from_dict(cls, d: Any, where: str = "dispersion") -> DispersionSpec:
        d = dict(_take(d, where, _names(cls)))
        if not d.get("pollutants"):
            raise ValueError(f"{where}: give at least one pollutant.")
        d["pollutants"] = [PollutantSpec.from_dict(p, f"{where}.pollutants[{i}]")
                           for i, p in enumerate(d["pollutants"])]
        if len(d["pollutants"]) > MAX_POLLUTANTS:
            raise ValueError(f"{where}: at most {MAX_POLLUTANTS} pollutants.")
        d["grid"] = GridSpec.from_dict(d.get("grid"), f"{where}.grid")
        s = cls(**d)
        if s.units not in MASS_UNITS:
            raise ValueError(f"{where}: units is one of {', '.join(MASS_UNITS)}.")
        names = [p.name for p in s.pollutants]
        convs = []
        for i, c in enumerate(s.conversions or []):
            c = _take(c, f"{where}.conversions[{i}]", {"from", "to", "rate_pct_per_hour", "mass_factor"})
            for k in ("from", "to"):
                if c.get(k) not in names:
                    raise ValueError(f"{where}.conversions[{i}]: '{k}' must name one of the pollutants ({', '.join(names)}).")
            convs.append({"from": c["from"], "to": c["to"], "rate_pct_per_hour": float(c.get("rate_pct_per_hour", 1.0)),
                          "mass_factor": float(c.get("mass_factor", 1.0))})
        s.conversions = convs
        recs = []
        for i, r in enumerate(s.receptors or []):
            r = _take(r, f"{where}.receptors[{i}]", {"name", "lat", "lon"})
            try:
                recs.append({"name": str(r["name"]), "lat": float(r["lat"]), "lon": float(r["lon"])})
            except (KeyError, TypeError, ValueError):
                raise ValueError(f"{where}.receptors[{i}]: give name, lat and lon.") from None
        s.receptors = recs
        aq = _take(s.aq, f"{where}.aq", {"window_hours", "limit", "percentile"})
        s.aq = {"window_hours": _opt_float(aq.get("window_hours")), "limit": _opt_float(aq.get("limit")),
                "percentile": _opt_float(aq.get("percentile"))}
        s.by_source = bool(s.by_source)
        s.resuspension_factor_per_m = float(s.resuspension_factor_per_m)
        return s

    def setup(self) -> DispersionSetup:
        names = [p.name for p in self.pollutants]
        return DispersionSetup(
            [p.pollutant(self.units) for p in self.pollutants],
            [Conversion(names.index(c["from"]), names.index(c["to"]), c["rate_pct_per_hour"] / 100.0,
                        c["mass_factor"]) for c in self.conversions],
            apportion=self.by_source, resuspension_factor=self.resuspension_factor_per_m)


@dataclass
class DustSpec:
    """Dust emission (Dispersion runs only; pollutant 1 needs particle sizes and a mass unit) from the
    desert cells in box [lat_min, lat_max, lon_min, lon_max] (None: the whole WRF domain), from the ground
    to 10 m, every hour from start_hour to end_hour (None: the run's last hour). scheme: wrf (the WRF run's
    own dust emission), filtered or hysplit; scale multiplies the mass; threshold_factor is HYSPLIT's P10F."""
    box: list | None = None
    scheme: str = "wrf"
    scale: float = 1.0
    threshold_factor: float = 1.0
    particles_per_hour: int = 1000
    start_hour: int = 0
    end_hour: int | None = None

    @classmethod
    def from_dict(cls, d: Any, where: str = "dust") -> DustSpec:
        s = cls(**_take(d, where, _names(cls)))
        if s.scheme not in DUST_SCHEMES:
            raise ValueError(f"{where}: scheme is one of {', '.join(DUST_SCHEMES)}.")
        if s.box is not None:
            if len(s.box) != 4:
                raise ValueError(f"{where}: box is [lat_min, lat_max, lon_min, lon_max].")
            s.box = [float(v) for v in s.box]
            if s.box[1] <= s.box[0] or s.box[3] <= s.box[2]:
                raise ValueError(f"{where}: box maximum latitude / longitude must be above the minimum.")
        s.scale, s.threshold_factor = float(s.scale), float(s.threshold_factor)
        s.particles_per_hour, s.start_hour = int(s.particles_per_hour), int(s.start_hour)
        s.end_hour = None if s.end_hour is None else int(s.end_hour)
        return s


@dataclass
class RunSpec:
    """One run. wrf_files: one WRF output file or consecutive files (absolute paths, or relative to the
    current folder). direction forward or backward (backward: trajectories only; the sources are receptors
    and the release hours arrival hours). turbulence scales the random turbulent motion (0: none).
    dispersion makes it a Dispersion run; without it the run computes trajectories only. dust adds dust
    emission (Dispersion only); a run may have dust alone, sources alone, or both."""
    wrf_files: list
    hours: int
    sources: list = field(default_factory=list)
    release: Release = field(default_factory=Release)
    direction: str = "forward"
    time_step_minutes: int = 10
    turbulence: float = 1.0
    dispersion: DispersionSpec | None = None
    dust: DustSpec | None = None
    name: str = "run"
    spec_version: int = SPEC_VERSION

    @classmethod
    def from_dict(cls, d: Any) -> RunSpec:
        d = dict(_take(d, "spec", _names(cls)))
        v = int(d.get("spec_version", SPEC_VERSION))
        if v != SPEC_VERSION:
            raise ValueError(f"spec_version {v}: this engine reads spec_version {SPEC_VERSION}.")
        for k in ("wrf_files", "hours"):
            if k not in d:
                raise ValueError(f"spec: give {k}.")
        if isinstance(d["wrf_files"], str):
            d["wrf_files"] = [d["wrf_files"]]
        d["release"] = Release.from_dict(d.get("release"), "release")
        d["sources"] = [Source.from_dict(s, f"sources[{i}]") for i, s in enumerate(d.get("sources") or [])]
        if d.get("dispersion") is not None:
            d["dispersion"] = DispersionSpec.from_dict(d["dispersion"])
        if d.get("dust") is not None:
            d["dust"] = DustSpec.from_dict(d["dust"])
        s = cls(**d)
        s.wrf_files = [str(f) for f in s.wrf_files]
        s.hours, s.time_step_minutes, s.turbulence = int(s.hours), int(s.time_step_minutes), float(s.turbulence)
        s.name = str(s.name).strip() or "run"
        s._check()
        return s

    @classmethod
    def from_json(cls, text: str) -> RunSpec:
        return cls.from_dict(json.loads(text))

    def to_dict(self) -> dict:
        d = asdict(self)
        d["spec_version"] = SPEC_VERSION
        return d

    def to_json(self, indent: int = 2) -> str:
        return json.dumps(self.to_dict(), indent=indent)

    def _check(self) -> None:
        """The checks that need no WRF file."""
        if not self.wrf_files:
            raise ValueError("spec: give at least one WRF file.")
        if self.hours < 2:
            raise ValueError("spec: hours must be at least 2.")
        if self.direction not in ("forward", "backward"):
            raise ValueError("spec: direction is forward or backward.")
        if self.time_step_minutes not in TIME_STEPS_MINUTES:
            raise ValueError(f"spec: time_step_minutes must be one of {list(TIME_STEPS_MINUTES)}.")
        if self.turbulence < 0:
            raise ValueError("spec: turbulence cannot be negative.")
        back = self.direction == "backward"
        if back and self.dispersion is not None:
            raise ValueError("Backward runs compute trajectories only: leave out the dispersion block.")
        if self.dust is not None and self.dispersion is None:
            raise ValueError("Dust emission needs a dispersion block (it computes the emitted mass).")
        if not self.sources and self.dust is None:
            raise ValueError("spec: give at least one source, or dust.")
        self.release.check(self.hours, "release")
        names = [s.name for s in self.sources]
        if len(set(names)) != len(names):
            raise ValueError("spec: source names must be different.")
        pol_names = [p.name for p in self.dispersion.pollutants] if self.dispersion else []
        for i, s in enumerate(self.sources):
            if s.release is not None:
                s.release.check(self.hours, f"sources[{i}].release")
            if s.releases is not None and not all(0 <= h < self.hours for h, _ in s.releases):
                raise ValueError(f"sources[{i}]: releases must lie in the run's hours (0 to before {self.hours}).")
            if s.rates:
                if self.dispersion is None:
                    raise ValueError(f"sources[{i}]: rates need a dispersion block.")
                unknown = sorted(set(s.rates) - set(pol_names))
                if unknown:
                    raise ValueError(f"sources[{i}]: rates for unknown pollutant(s) {', '.join(unknown)}.")
        if self.dust is not None:
            end = self.hours - 1 if self.dust.end_hour is None else self.dust.end_hour
            if not 0 <= self.dust.start_hour <= end <= self.hours - 1:
                raise ValueError(f"dust: hours {self.dust.start_hour} to {end} must lie in the run's hours "
                                 f"0 to {self.hours - 1}, start first.")
            if self.dust.particles_per_hour < 1:
                raise ValueError("dust: particles_per_hour must be at least 1.")
        if self.dispersion is not None:
            self.dispersion.setup().validate(dust=self.dust is not None)


# --------------------------------------------------------------------------------------------------------------
# From the spec to the engine
# --------------------------------------------------------------------------------------------------------------

def _resolve(path: str) -> str:
    return os.path.abspath(os.path.expanduser(path))


def _release_times(r: Release, hours: int, back: bool) -> tuple[list[float], list[int]]:
    end = hours - 1 if r.end_hour is None else r.end_hour
    if back:
        # arrival hours counted back from the last, each on the hour (as the engine does for its own sources)
        hrs = [float(h) for h in range(end, r.start_hour - 1, -r.every_hours)][::-1]
        return hrs, [r.particles] * len(hrs)
    slots = (60 * r.every_hours) // r.interval_minutes if r.interval_minutes < 60 else 1
    times, counts = [], []
    for h in range(r.start_hour, end + 1, r.every_hours):
        for j in range(slots):
            # the engine's split (_subdivide_releases): slot counts differ by at most 1, the first slot first
            c = -(-r.particles * (j + 1) // slots) - -(-r.particles * j // slots)
            if c:
                times.append(float(h) + j * r.interval_minutes / 60.0)
                counts.append(int(c))
    return times, counts


def schedule(spec: RunSpec) -> EmissionSchedule:
    """The spec's sources as the engine's EmissionSchedule (each release at its own time, with its own
    particle count, layer, area, mass rates, group and heat)."""
    back = spec.direction == "backward"
    names = [p.name for p in spec.dispersion.pollutants] if spec.dispersion else []
    sched = EmissionSchedule()
    for s in spec.sources:
        if s.releases is not None:
            times = [h for h, _ in s.releases]
            counts = [n for _, n in s.releases]
        else:
            times, counts = _release_times(s.release or spec.release, spec.hours, back)
        sched.add_source(EmissionSource(
            lat=float(s.lat), lon=float(s.lon), height=s.height_m, name=s.name,
            emission_rate=counts[0] if counts else 1, emission_times=list(times), emission_counts=list(counts),
            height_top=s.top_m, area=tuple(s.box) if s.box else None, group=s.group,
            heat_mw=None if back else s.heat_mw,
            mass_rate={names.index(k): v for k, v in s.rates.items()} if s.rates else None,
            window_hours=s.release.every_hours if s.release is not None and s.releases is None else None,
        ))
    return sched


def engine_arguments(spec: RunSpec, out_dir: str, *,
                     progress: Callable[[dict], None] | None = None) -> dict:
    """The keyword arguments of the engine's run function (track_core.run._run_simulation) for the spec."""
    dust_only = not spec.sources
    disp = None
    if spec.dispersion is not None:
        disp = {"setup": spec.dispersion.setup(), "grid": spec.dispersion.grid.engine()}
    sched = None if dust_only else schedule(spec)
    sched_dust = None
    box = None
    dust_hours = (0, spec.hours - 1)
    if spec.dust is not None:
        box = tuple(spec.dust.box) if spec.dust.box else None
        end = spec.hours - 1 if spec.dust.end_hour is None else spec.dust.end_hour
        dust_hours = (spec.dust.start_hour, end)
        if not dust_only:
            sched_dust = {"hours": list(dust_hours), "particles_per_hour": spec.dust.particles_per_hour}
    aq = dict(spec.dispersion.aq) if spec.dispersion else {}
    window = aq.pop("window_hours", None) or (spec.dispersion.grid.averaging_hours if spec.dispersion else 1.0)
    return dict(
        config="dust" if dust_only else "schedule",
        schedule=sched, schedule_dust=sched_dust, area_box=box,
        direction=spec.direction,
        wrf_file=[_resolve(f) for f in spec.wrf_files], hours=spec.hours, noise=spec.turbulence,
        dt_minutes=spec.time_step_minutes,
        # dust alone: particles per hour, every hour of the dust window, ground to 10 m
        particles_per_source=spec.dust.particles_per_hour if dust_only else spec.release.particles,
        emission_frequency=1 if dust_only else spec.release.every_hours,
        release_start_hour=dust_hours[0] if dust_only else spec.release.start_hour,
        release_end_hour=dust_hours[1] if dust_only else (
            spec.hours - 1 if spec.release.end_hour is None else spec.release.end_hour),
        release_interval_minutes=60,
        height_m=0.0, release_top_m=10.0 if dust_only else 0.0,
        point_csv="", grid_csv="", clicked_lat=None, clicked_lon=None, heat_mw=0.0,
        dust_scheme=spec.dust.scheme if spec.dust else "wrf",
        dust_threshold_factor=spec.dust.threshold_factor if spec.dust else 1.0,
        dust_scale=spec.dust.scale if spec.dust else 1.0,
        dispersion=disp,
        receptors=[(r["name"], r["lat"], r["lon"]) for r in spec.dispersion.receptors] if spec.dispersion else [],
        aq={"window_hours": window, "threshold": aq.get("limit"), "percentile": aq.get("percentile")},
        output_prefix=spec.name, output_dir=_resolve(out_dir), settings=spec.to_dict(),
        progress=progress,
    )


# --------------------------------------------------------------------------------------------------------------
# WRF files, checks, running
# --------------------------------------------------------------------------------------------------------------

def domain(wrf_files) -> dict:
    """What a set of WRF files covers: the files the run uses, their hourly times, the number of hours, the
    latitude and longitude limits and the domain outline [[lon, lat], ...]."""
    from .run import _wrf_domain
    files = [wrf_files] if isinstance(wrf_files, str) else list(wrf_files)
    files = [_resolve(f) for f in files]
    for f in files:
        if not os.path.exists(f):
            raise FileNotFoundError(f"WRF file not found: {f}")
    d = _wrf_domain(files)
    return {
        "files": list(d["files"]), "times": [str(t) for t in d["times"]], "hours": int(d["hours"]),
        "lat_min": d["lat_min"], "lat_max": d["lat_max"], "lon_min": d["lon_min"], "lon_max": d["lon_max"],
        "outline": [[round(float(lo), 4), round(float(la), 4)] for lo, la in zip(d["ring_lon"], d["ring_lat"], strict=True)],
    }


def validate(spec: RunSpec) -> dict:
    """The checks a run makes before it computes: the spec's own checks, the WRF files exist and are long
    enough, and the sources, receptors and dust box lie in the domain. Returns the domain (see domain())."""
    from .run import _outside_domain, _wrf_domain
    spec._check()
    dom = domain(spec.wrf_files)
    if spec.hours > dom["hours"]:
        raise ValueError(f"hours ({spec.hours}) is more than the {dom['hours']} hours in the WRF file(s).")
    raw = _wrf_domain([_resolve(f) for f in spec.wrf_files])
    points = []
    for s in spec.sources:
        if s.box:
            la0, la1, lo0, lo1 = s.box
            points += [(f"{s.name} (area corner)", a, b) for a in (la0, la1) for b in (lo0, lo1)]
        else:
            points.append((s.name, s.lat, s.lon))
    if spec.dispersion:
        points += [(f"receptor {r['name']}", r["lat"], r["lon"]) for r in spec.dispersion.receptors]
    outside = list(dict.fromkeys(_outside_domain(raw, points)))
    if outside:
        listed = ", ".join(outside[:5]) + (f" and {len(outside) - 5} more" if len(outside) > 5 else "")
        raise ValueError(f"Outside the WRF domain (lat {dom['lat_min']:.2f} to {dom['lat_max']:.2f}, "
                         f"lon {dom['lon_min']:.2f} to {dom['lon_max']:.2f}): {listed}.")
    if spec.dust and spec.dust.box:
        la0, la1, lo0, lo1 = spec.dust.box
        if la1 < dom["lat_min"] or la0 > dom["lat_max"] or lo1 < dom["lon_min"] or lo0 > dom["lon_max"]:
            raise ValueError("dust: the box does not overlap the WRF domain.")
    return dom


@dataclass
class RunResult:
    """A finished run.

    trajectories: (n_particles, n_times, 3) latitude, longitude and height (m above ground) at the hours
    in t_span (NaN where a particle is not yet released, or has left the domain); particles: one row per
    particle (source_name, emission_time, ...). dispersion (Dispersion runs): the DispersionResult, with the
    concentration (mass/m³, period averages) and deposition grids; its .lats, .lons, .level_tops and
    .period_edges place them. origin (backward runs with turbulence): where the air came from.
    receptor_series and receptor_table: the receptors' time series and statistics. files: the files written,
    by kind. summary: a short text account of the run."""
    spec: RunSpec
    out_dir: str
    start_time: str
    trajectories: np.ndarray
    t_span: np.ndarray
    particles: pd.DataFrame
    dispersion: DispersionResult | None
    origin: dict | None
    receptor_series: pd.DataFrame | None
    receptor_table: pd.DataFrame | None
    files: dict
    summary: str
    notes: list = field(default_factory=list)

    def to_dict(self) -> dict:
        """A JSON account of the run (no arrays): files, summary, grid layout and released mass."""
        d = {"spec_version": SPEC_VERSION, "name": self.spec.name, "start_time": self.start_time,
             "out_dir": self.out_dir, "files": dict(self.files), "summary": self.summary, "notes": list(self.notes),
             "particles": int(len(self.particles)), "hours": [float(h) for h in self.t_span]}
        r = self.dispersion
        if r is not None:
            d["dispersion"] = {
                "units": r.units, "pollutants": [p.name for p in r.pollutants], "groups": list(r.groups),
                "emitted": {p.name: float(e) for p, e in zip(r.pollutants, r.emitted, strict=True)},
                "grid": {"lat_min": float(r.lats[0]), "lat_max": float(r.lats[-1]), "ny": int(r.lats.size),
                         "lon_min": float(r.lons[0]), "lon_max": float(r.lons[-1]), "nx": int(r.lons.size),
                         "layer_tops_m": [float(v) for v in r.level_tops],
                         "period_edges_hours": [float(v) for v in r.period_edges]},
            }
        return d


def run(spec: RunSpec | dict, out_dir: str, *,
        progress: Callable[[dict], None] | None = None) -> RunResult:
    """Run the spec, writing its files into out_dir: the trajectories (.npz), the spec (_settings.json), for
    Dispersion runs the grids (.nc, .csv), the grid statistics (_statistics.nc) and the receptor tables, and
    for backward runs with turbulence the origin products (_origin.json). progress, if given, is called with
    {"stage", "overall" (0-1), "detail", ...} as the run goes."""
    from .run import _run_simulation
    if isinstance(spec, dict):
        spec = RunSpec.from_dict(spec)
    dom = validate(spec)
    out = _run_simulation(**engine_arguments(spec, out_dir, progress=progress))
    files = {k: v for k, v in (
        ("trajectories", out.trajectory_npz), ("spec", out.settings_json), ("netcdf", out.netcdf),
        ("csv", out.csv), ("statistics", out.statistics_netcdf), ("receptors", out.receptors_csv),
        ("receptor_summary", out.receptors_csv.replace(".csv", "_summary.csv") if out.receptors_csv else None),
        ("origin", out.origin_json)) if v}
    disp = out.dispersion
    return RunResult(
        spec=spec, out_dir=_resolve(out_dir), start_time=dom["times"][0],
        trajectories=out.trajectories, t_span=out.t_span, particles=out.particles_df,
        dispersion=disp.result if disp is not None else None, origin=out.origin_products,
        receptor_series=out.receptor_series, receptor_table=out.receptor_table,
        files=files, summary=out.summary, notes=list(disp.notes) if disp is not None else [],
    )


def example() -> dict:
    """A small Dispersion spec to start from (the WRF path is a placeholder)."""
    return {
        "spec_version": SPEC_VERSION, "name": "stack",
        "wrf_files": ["wrfout_d01_2026-02-19_00_00_00.nc"], "hours": 12,
        "release": {"start_hour": 0, "end_hour": 5, "particles": 200, "interval_minutes": 15},
        "sources": [{"name": "Stack A", "lat": 24.45, "lon": 54.38, "height_m": 60, "heat_mw": 5,
                     "rates": {"SO2": 2.0}}],
        "dispersion": {
            "units": "kg",
            "pollutants": [{"name": "SO2", "rate": 1.0, "dry_deposition": "resistance", "henry": 1.24,
                            "molecular_weight": 64, "dry_henry": 1e5}],
            "grid": {"spacing_deg": 0.02, "span_lat_deg": 2, "span_lon_deg": 2, "layer_tops_m": [100]},
            "receptors": [{"name": "Town", "lat": 24.47, "lon": 54.6}],
            "aq": {"window_hours": 1, "limit": 350},
        },
    }


# --------------------------------------------------------------------------------------------------------------
# JSON Schema (draft 2020-12) of the spec
# --------------------------------------------------------------------------------------------------------------

_NUM = {"type": "number"}
_INT = {"type": "integer"}
_BOX = {"type": "array", "items": _NUM, "minItems": 4, "maxItems": 4,
        "description": "[lat_min, lat_max, lon_min, lon_max]"}


def _nullable(s: dict) -> dict:
    return {"anyOf": [s, {"type": "null"}]}


_RELEASE = {
    "type": "object", "additionalProperties": False,
    "description": "When a source releases (forward: release hours; backward: arrival hours).",
    "properties": {
        "start_hour": {**_INT, "minimum": 0, "default": 0},
        "end_hour": {**_nullable({**_INT, "minimum": 0}), "default": None,
                     "description": "Last release hour; null = the run's last hour."},
        "every_hours": {**_INT, "minimum": 1, "default": 1},
        "interval_minutes": {"enum": list(RELEASE_INTERVALS_MINUTES), "default": 60,
                             "description": "Forward runs: spread each release over sub-hourly times."},
        "particles": {**_INT, "minimum": 1, "default": 100, "description": "Particles per source per release."},
    },
}

SCHEMA: dict = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "$id": "https://github.com/scottlynn73/track-core/schemas/run-spec-v1.json",
    "title": "track-core run spec",
    "type": "object", "additionalProperties": False,
    "required": ["wrf_files", "hours"],
    "properties": {
        "spec_version": {"const": SPEC_VERSION},
        "name": {"type": "string", "default": "run", "description": "Prefix of the output files."},
        "wrf_files": {"anyOf": [{"type": "string"}, {"type": "array", "items": {"type": "string"}, "minItems": 1}],
                      "description": "One WRF output file, or consecutive files."},
        "hours": {**_INT, "minimum": 2, "description": "Hours of output from the first WRF time."},
        "direction": {"enum": ["forward", "backward"], "default": "forward"},
        "time_step_minutes": {"enum": list(TIME_STEPS_MINUTES), "default": 10,
                              "description": "Maximum integration step."},
        "turbulence": {**_NUM, "minimum": 0, "default": 1.0},
        "release": _RELEASE,
        "sources": {"type": "array", "items": {
            "type": "object", "additionalProperties": False, "required": ["name"],
            "properties": {
                "name": {"type": "string", "minLength": 1},
                "lat": _nullable(_NUM), "lon": _nullable(_NUM),
                "height_m": {**_NUM, "default": 10.0},
                "top_m": {**_nullable(_NUM), "description": "Top of a vertical line source."},
                "box": {**_nullable(_BOX), "description": "An area source: [lat_min, lat_max, lon_min, lon_max]."},
                "rates": _nullable({"type": "object", "additionalProperties": _NUM,
                                    "description": "Mass per hour by pollutant name."}),
                "release": _nullable(_RELEASE),
                "releases": _nullable({"type": "array", "items": {
                    "type": "array", "prefixItems": [_NUM, {**_INT, "minimum": 1}], "minItems": 2, "maxItems": 2},
                    "description": "[[hour, particles], ...]: release times outright."}),
                "group": _nullable({"type": "string"}),
                "heat_mw": {**_nullable(_NUM), "description": "Heat release for buoyant plume rise."},
            }}},
        "dispersion": _nullable({
            "type": "object", "additionalProperties": False, "required": ["pollutants"],
            "properties": {
                "units": {"enum": list(MASS_UNITS), "default": "kg"},
                "pollutants": {"type": "array", "minItems": 1, "maxItems": MAX_POLLUTANTS, "items": {
                    "type": "object", "additionalProperties": False, "required": ["name"],
                    "properties": {
                        "name": {"type": "string", "minLength": 1},
                        "rate": {**_NUM, "default": 1.0, "description": "Mass per hour per source."},
                        "bins": {**_nullable({"type": "array", "items": {
                            "type": "array", "items": _NUM, "minItems": 2, "maxItems": 2}}),
                            "description": "Particles: [[diameter µm, mass %], ...]; none = a gas."},
                        "density": {**_NUM, "default": 1.0, "description": "g/cm³"},
                        "shape": {**_NUM, "default": 1.0},
                        "dry_deposition": {"enum": list(DRY_DEPOSITION), "default": "none"},
                        "dry_velocity": {**_NUM, "default": 0.0, "description": "m/s (explicit)"},
                        "henry": {**_NUM, "default": 0.0}, "in_cloud": {**_NUM, "default": 0.0},
                        "below_cloud": {**_NUM, "default": 0.0}, "half_life_days": {**_NUM, "default": 0.0},
                        "molecular_weight": {**_NUM, "default": 0.0}, "reactivity": {**_NUM, "default": 0.0},
                        "diffusivity_ratio": {**_NUM, "default": 0.0}, "dry_henry": {**_NUM, "default": 0.0},
                    }}},
                "conversions": {"type": "array", "items": {
                    "type": "object", "additionalProperties": False, "required": ["from", "to"],
                    "properties": {"from": {"type": "string"}, "to": {"type": "string"},
                                   "rate_pct_per_hour": {**_NUM, "default": 1.0},
                                   "mass_factor": {**_NUM, "default": 1.0}}}},
                "by_source": {"type": "boolean", "default": True},
                "resuspension_factor_per_m": {**_NUM, "minimum": 0, "default": 0.0},
                "grid": {"type": "object", "additionalProperties": False, "properties": {
                    "spacing_deg": {**_NUM, "default": 0.05}, "span_lat_deg": {**_NUM, "default": 10.0},
                    "span_lon_deg": {**_NUM, "default": 10.0},
                    "centre": {**_nullable({"type": "array", "items": _NUM, "minItems": 2, "maxItems": 2}),
                               "description": "[lat, lon]; null = the middle of the releases."},
                    "layer_tops_m": {"type": "array", "items": _NUM, "minItems": 1, "default": [100.0]},
                    "averaging_hours": {**_NUM, "default": 1.0}, "sample_start_hour": {**_NUM, "default": 0.0},
                    "sample_stop_hour": _nullable(_NUM)}},
                "receptors": {"type": "array", "items": {
                    "type": "object", "additionalProperties": False, "required": ["name", "lat", "lon"],
                    "properties": {"name": {"type": "string"}, "lat": _NUM, "lon": _NUM}}},
                "aq": {"type": "object", "additionalProperties": False, "properties": {
                    "window_hours": _nullable(_NUM), "limit": _nullable(_NUM), "percentile": _nullable(_NUM)}},
            }}),
        "dust": _nullable({
            "type": "object", "additionalProperties": False,
            "properties": {
                "box": _nullable(_BOX), "scheme": {"enum": list(DUST_SCHEMES), "default": "wrf"},
                "scale": {**_NUM, "default": 1.0}, "threshold_factor": {**_NUM, "default": 1.0},
                "particles_per_hour": {**_INT, "minimum": 1, "default": 1000},
                "start_hour": {**_INT, "minimum": 0, "default": 0}, "end_hour": _nullable({**_INT, "minimum": 0}),
            }}),
    },
}
