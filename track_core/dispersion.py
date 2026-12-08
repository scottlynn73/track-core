# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""
Dispersion mode: HYSPLIT-style air concentration and deposition.

Particles move exactly as in trajectory mode (see trajectory_utils) and in
addition carry mass, settle, deposit (dry and wet) and decay; each time step
they add to a concentration grid (HYSPLIT's particle model: cell averages over
layers above ground, averaged over output periods) and a deposition grid.
The physics lives in the Numba kernel (trajectory_utils._integrate_particle);
this module sets it up and turns the accumulated sums into concentrations.

Inputs follow HYSPLIT's CONTROL file (User's Guide S312-S314):
  * pollutants (one or more): emission rate (mass units per hour per source),
    particle diameter / density / shape (a gas if no particle size is given),
    dry deposition velocity or method, wet removal (Henry's constant,
    in-cloud, below-cloud), radioactive half-life. Particle size distributions
    are given as bins (diameter, mass fraction); each bin of each pollutant is
    released as its own set of particles, like HYSPLIT's multiple pollutants.
    Every particle can carry mass of every pollutant (HYSPLIT's MAXDIM), so
    first-order conversion moves mass from one pollutant to another (e.g. SO2
    to sulphate) on the same particle;
  * concentration grid: centre, spacing and span (degrees), layer tops (m above
    ground), sampling start / stop and averaging period (hours);
  * optional: resuspension of deposited particles (HYSPLIT's resuspension
    factor K, 1/m: upward flux K k u* S from a deposit S, ARL-224), PM10 dust
    emission from desert land use (HYSPLIT's dust module, ICHEM=3: flux
    0.01 u*^4 g/m2/s where u* exceeds 0.28 m/s), and buoyant plume rise from
    a heat release (Briggs, as HYSPLIT's emission heat field).
Outputs: air concentration (mass/m3) per period and layer, dry and wet
deposition (mass/m2) per period, per pollutant and (optionally) per source
group; air-quality statistics and receptor time series.
"""

from __future__ import annotations

import math
import re
import threading
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numba
import numpy as np
import pandas as pd

from .trajectory_utils import (
    PP_BELOW, PP_DECAY, PP_DIAM, PP_DRATIO, PP_HENRY, PP_INCLOUD, PP_RHO, PP_SHAPE, PP_SIZE,
    PP_VD, PP_VD_MODE, USTAR_MIN,
)

R_EARTH = 6371000.0

# Dry deposition methods (PP_VD_MODE).
DRY_NONE, DRY_EXPLICIT, DRY_SETTLING, DRY_RESISTANCE = 0, 1, 2, 3
DRY_METHODS = {
    "None": DRY_NONE,
    "Explicit velocity": DRY_EXPLICIT,
    "Gravitational settling (particles)": DRY_SETTLING,
    "Resistance method": DRY_RESISTANCE,
}

# Mass units: label -> (output concentration label, factor, deposition label, factor)
MASS_UNITS = {
    "g": ("µg/m³", 1e6, "mg/m²", 1e3),
    "kg": ("µg/m³", 1e9, "mg/m²", 1e6),
    "t": ("µg/m³", 1e12, "mg/m²", 1e9),
    "Bq": ("Bq/m³", 1.0, "Bq/m²", 1.0),
}
GRAMS_PER_UNIT = {"g": 1.0, "kg": 1e3, "t": 1e6}

# Precipitation below this (mm/h) is treated as none (rounding noise in the
# accumulated WRF totals).
PRECIP_MIN_MM_H = 0.01

# Upper limit on the memory for the per-thread accumulation grids.
GRID_BYTES_MAX = 800e6

# Source groups kept apart for apportionment (more are summed together).
MAX_GROUPS = 20
ALL_SOURCES = "All sources"
RESUSPENSION_GROUP = "Resuspension"

# HYSPLIT dust module (simplified algorithm): flux = DUST_K u*^4 (g/m2/s) where
# u* > DUST_USTAR_T, from desert land-use cells.
DUST_K = 0.01
DUST_USTAR_T = 0.28
# Desert ("barren or sparsely vegetated") category per WRF land-use table.
DESERT_CATEGORY = {"MODIFIED_IGBP_MODIS_NOAH": 16, "MODIS": 16, "USGS": 19}
# Dust emission schemes: the WRF run's own dust emission (TOT_EDUST), HYSPLIT's
# formula over desert cells with land-surface checks, or HYSPLIT's simplified
# algorithm as it stands (ICHEM=3, threshold field -1).
DUST_SCHEMES = {
    "wrf": "WRF dust emission",
    "filtered": "HYSPLIT formula, filtered desert cells",
    "hysplit": "HYSPLIT simplified",
}
# Land-surface checks of the filtered scheme, set from where the WRF runs' own
# (AFWA) dust scheme emits: never from water, bedrock or land-ice soils
# (STATSGO ISLTYP 14, 15, 16); 95-99 % of its emitting cell-hours have
# vegetation cover below 30 % and top-layer soil moisture below 0.35 m3/m3.
DUST_NO_SOIL = (14, 15, 16)
DUST_VEGFRA_MAX = 30.0
DUST_SMOIS_MAX = 0.35
DUST_SNOWC_MAX = 0.5

# Resuspended particles start in the lowest metres above ground.
RESUSPENSION_HEIGHT = 10.0


@dataclass
class Pollutant:
    """One pollutant (HYSPLIT CONTROL lines 11-14 and 27-31).

    bins: [(diameter µm, mass fraction), ...]; empty = gas.
    density: g/cm3; shape: dynamic shape factor (1 = sphere), negative for the
    Ganser drag law with sphericity |shape|.
    dry_method: one of DRY_METHODS' values; dry_velocity (m/s) for the explicit method.
    henry: Henry's constant (M/atm) for gas wet removal.
    in_cloud: > 1 scavenging ratio (L/L), < 1 removal rate (1/s); below_cloud (1/s).
    half_life_days: radioactive half-life (0 = no decay).
    Gases with the resistance method (HYSPLIT's gas dry deposition line):
    molecular_weight (g/mol), reactivity f0 (0-1), diffusivity_ratio
    D(H2O) / D(gas) (0 = from the molecular weight, sqrt(MW / 18)) and
    dry_henry, the effective Henry's constant (M/atm; 0 = use henry).
    emission_rate: mass units per hour per source (0 = only formed by conversion).
    """
    name: str = "TEST"
    units: str = "kg"
    emission_rate: float = 1.0
    bins: List[Tuple[float, float]] = field(default_factory=list)
    density: float = 1.0
    shape: float = 1.0
    dry_method: int = DRY_NONE
    dry_velocity: float = 0.0
    henry: float = 0.0
    in_cloud: float = 0.0
    below_cloud: float = 0.0
    half_life_days: float = 0.0
    molecular_weight: float = 0.0
    reactivity: float = 0.0
    diffusivity_ratio: float = 0.0
    dry_henry: float = 0.0

    @property
    def gas_resistance(self) -> bool:
        return self.dry_method == DRY_RESISTANCE and not self.bins

    def wesely_params(self) -> Tuple[float, float, float]:
        """(effective Henry's constant, reactivity f0, diffusivity ratio)."""
        dratio = self.diffusivity_ratio
        if dratio <= 0 and self.molecular_weight > 0:
            dratio = math.sqrt(self.molecular_weight / 18.0)
        return (self.dry_henry if self.dry_henry > 0 else self.henry), self.reactivity, dratio

    @property
    def is_particle(self) -> bool:
        return bool(self.bins)

    def bin_list(self) -> List[Tuple[float, float]]:
        """[(diameter m, mass fraction)], fractions normalised; [(0, 1)] for a gas."""
        if not self.bins:
            return [(0.0, 1.0)]
        total = sum(f for _, f in self.bins)
        if total <= 0:
            raise ValueError(f"{self.name}: particle size bins need positive mass fractions.")
        return [(d * 1e-6, f / total) for d, f in self.bins]

    def params(self, diameter_m: float) -> np.ndarray:
        pp = np.zeros(PP_SIZE)
        pp[PP_DIAM] = diameter_m
        pp[PP_RHO] = self.density * 1000.0
        pp[PP_SHAPE] = self.shape
        pp[PP_VD_MODE] = self.dry_method
        pp[PP_VD] = self.dry_velocity
        pp[PP_HENRY] = self.henry
        pp[PP_INCLOUD] = self.in_cloud
        pp[PP_BELOW] = self.below_cloud
        pp[PP_DECAY] = math.log(2.0) / (self.half_life_days * 86400.0) if self.half_life_days > 0 else 0.0
        if self.gas_resistance:
            pp[PP_DRATIO] = self.wesely_params()[2]
        return pp

    def validate(self, allow_zero_rate: bool = False) -> None:
        if self.emission_rate < 0 or (self.emission_rate == 0 and not allow_zero_rate):
            raise ValueError(f"{self.name}: emission rate must be positive.")
        if self.units not in MASS_UNITS:
            raise ValueError(f"Mass units must be one of {', '.join(MASS_UNITS)}.")
        for d, f in self.bins:
            if d <= 0 or f < 0:
                raise ValueError(f"{self.name}: particle diameters must be positive and mass fractions non-negative.")
        if self.bins and self.density <= 0:
            raise ValueError(f"{self.name}: particle density must be positive.")
        if self.dry_method == DRY_SETTLING and not self.bins:
            raise ValueError(f"{self.name}: settling needs particle sizes (a gas has none).")
        if self.gas_resistance:
            hstar, f0, dratio = self.wesely_params()
            if min(self.molecular_weight, self.reactivity, self.diffusivity_ratio, self.dry_henry) < 0:
                raise ValueError(f"{self.name}: resistance method parameters cannot be negative.")
            if dratio <= 0:
                raise ValueError(f"{self.name}: the resistance method needs the molecular weight or the diffusivity ratio.")
            if hstar <= 0 and f0 <= 0:
                raise ValueError(f"{self.name}: the resistance method needs an effective Henry's constant or a reactivity above 0.")
            if f0 > 1:
                raise ValueError(f"{self.name}: reactivity f0 runs from 0 to 1.")
        if self.dry_method == DRY_EXPLICIT and self.dry_velocity <= 0:
            raise ValueError(f"{self.name}: give a positive dry deposition velocity, or pick another method.")
        if min(self.henry, self.in_cloud, self.below_cloud, self.half_life_days) < 0:
            raise ValueError(f"{self.name}: wet removal parameters and half-life cannot be negative.")


@dataclass
class Conversion:
    """First-order conversion of pollutant ``source`` into ``target`` (indices
    into the pollutant list): a fraction rate_per_hour of the source mass is
    converted each hour, and becomes mass_factor times as much target mass
    (e.g. 96/64 = 1.5 for SO2 to sulphate)."""
    source: int
    target: int
    rate_per_hour: float
    mass_factor: float = 1.0


@dataclass
class DispersionSetup:
    pollutants: List[Pollutant]
    conversions: List[Conversion] = field(default_factory=list)
    apportion: bool = True
    resuspension_factor: float = 0.0   # 1/m (HYSPLIT: ~1e-6); 0 = none

    @property
    def units(self) -> str:
        return self.pollutants[0].units

    def validate(self, dust: bool = False) -> None:
        if not self.pollutants:
            raise ValueError("Define at least one pollutant.")
        names = [p.name for p in self.pollutants]
        if len(set(names)) != len(names):
            raise ValueError("Pollutant names must be different.")
        if any(p.units != self.units for p in self.pollutants):
            raise ValueError("All pollutants must use the same mass units.")
        targets = {c.target for c in self.conversions}
        for i, p in enumerate(self.pollutants):
            p.validate(allow_zero_rate=dust or i in targets or i > 0)
        if dust:
            if not self.pollutants[0].is_particle:
                raise ValueError("Dust emission needs particle sizes for pollutant 1 (e.g. 10 µm PM10).")
            if self.units == "Bq":
                raise ValueError("Dust emission is a mass: use g, kg or t.")
        elif not any(p.emission_rate > 0 for p in self.pollutants):
            raise ValueError("At least one pollutant needs a positive emission rate.")
        n = len(self.pollutants)
        for c in self.conversions:
            if not (0 <= c.source < n and 0 <= c.target < n) or c.source == c.target:
                raise ValueError("A conversion needs two different pollutants.")
            if c.rate_per_hour < 0 or c.mass_factor <= 0:
                raise ValueError("Conversion rate cannot be negative and the mass factor must be positive.")
        if self.resuspension_factor < 0:
            raise ValueError("Resuspension factor cannot be negative.")
        if self.resuspension_factor > 0 and not any(p.is_particle for p in self.pollutants):
            raise ValueError("Resuspension applies to particles: give a particle pollutant.")

    def conversion_array(self) -> np.ndarray:
        """Kernel conversions: rows [from, to, rate 1/s, mass factor]."""
        rows = [[c.source, c.target, c.rate_per_hour / 3600.0, c.mass_factor]
                for c in self.conversions if c.rate_per_hour > 0]
        return np.array(rows, dtype=np.float64).reshape(-1, 4)

    def bin_rows(self) -> List[Tuple[int, int, float]]:
        """Every (pollutant, bin, diameter m): a particle 'kind'; the reservoir
        row of a deposited particle pollutant (see the kernel's binid)."""
        rows = []
        for s, p in enumerate(self.pollutants):
            for b, (d, _) in enumerate(p.bin_list()):
                rows.append((s, b, d))
        return rows


@dataclass
class ConcentrationGrid:
    """Concentration grid (HYSPLIT CONTROL lines 16-25). Levels are layer tops
    (m above ground, ascending); times are hours from the start of the run."""
    center_lat: float
    center_lon: float
    spacing: float = 0.05
    span_lat: float = 10.0
    span_lon: float = 10.0
    level_tops: Sequence[float] = (100.0,)
    sample_start: float = 0.0
    sample_stop: Optional[float] = None
    average_hours: float = 1.0

    def nodes(self) -> Tuple[np.ndarray, np.ndarray]:
        ny = int(round(self.span_lat / self.spacing)) + 1
        nx = int(round(self.span_lon / self.spacing)) + 1
        lats = self.center_lat + (np.arange(ny) - (ny - 1) / 2.0) * self.spacing
        lons = self.center_lon + (np.arange(nx) - (nx - 1) / 2.0) * self.spacing
        return lats, lons

    def period_edges(self, run_end: float) -> np.ndarray:
        stop = run_end if self.sample_stop is None else min(self.sample_stop, run_end)
        if self.average_hours <= 0:
            raise ValueError("Averaging period must be positive.")
        if stop <= self.sample_start:
            raise ValueError("Sampling stop must be after sampling start.")
        n = int(math.ceil((stop - self.sample_start) / self.average_hours - 1e-9))
        return self.sample_start + np.arange(n + 1) * self.average_hours

    def validate(self) -> None:
        if self.spacing <= 0 or self.span_lat <= 0 or self.span_lon <= 0:
            raise ValueError("Grid spacing and span must be positive.")
        tops = list(self.level_tops)
        if not tops or any(t <= 0 for t in tops) or any(b >= a for b, a in zip(tops, tops[1:])):
            raise ValueError("Concentration layer tops must be positive and ascending (m above ground).")


@dataclass
class ParticleSet:
    """Per-particle dispersion inputs for the kernel (see _dispersion_batch_kernel)."""
    df: pd.DataFrame          # lat, lon, height, emission_time, source_name, group, kind
    pp: np.ndarray            # (n, n_pollutants, PP_SIZE)
    own: np.ndarray           # (n,) pollutant each particle was released as
    mass0: np.ndarray         # (n, n_pollutants)
    src: np.ndarray           # (n,) source group index
    binid: np.ndarray         # (n, n_pollutants) reservoir row per pollutant
    groups: List[str]
    emitted: np.ndarray       # (n_pollutants,) mass released


@dataclass
class DispersionResult:
    lats: np.ndarray               # grid node latitudes (ny)
    lons: np.ndarray               # grid node longitudes (nx)
    level_tops: np.ndarray         # m AGL (nlev)
    period_edges: np.ndarray       # hours from run start (nper + 1)
    conc_by: np.ndarray            # mass/m3, (npol, ngroup, nper, nlev, ny, nx), period averages
    dry_by: np.ndarray             # mass/m2 deposited in each period, (npol, ngroup, nper, ny, nx)
    wet_by: np.ndarray
    mass_fraction: np.ndarray      # (n_particles, n_times) mass left, NaN where no position
    pollutants: List[Pollutant]
    groups: List[str]
    emitted: np.ndarray            # (npol,) mass released per pollutant
    start_time: str = ""           # first WRF time (for labels)
    resuspended: Optional[np.ndarray] = None   # mass/m2 lifted in each period, (npol, nper, ny, nx)
    conversions: List[Conversion] = field(default_factory=list)
    dust_emitted: float = 0.0

    # Totals over source groups.
    @property
    def concentration(self) -> np.ndarray:      # (npol, nper, nlev, ny, nx)
        return self.conc_by.sum(axis=1)

    @property
    def dry_deposition(self) -> np.ndarray:     # (npol, nper, ny, nx)
        return self.dry_by.sum(axis=1)

    @property
    def wet_deposition(self) -> np.ndarray:
        return self.wet_by.sum(axis=1)

    @property
    def deposition(self) -> np.ndarray:
        """Net deposition per period: dry + wet - resuspended."""
        d = self.dry_deposition + self.wet_deposition
        if self.resuspended is not None:
            d = d - self.resuspended
        return d

    @property
    def units(self) -> str:
        return self.pollutants[0].units

    @property
    def pollutant(self) -> Pollutant:
        return self.pollutants[0]

    @property
    def emitted_mass(self) -> float:
        return float(np.sum(self.emitted))

    @property
    def average_hours(self) -> float:
        return float(self.period_edges[1] - self.period_edges[0])


# ---------------------------------------------------------------------------
# Meteorology needed only for dispersion (read once per WRF file set, cached)
# ---------------------------------------------------------------------------

_MET_LOCK = threading.Lock()


def dispersion_met(arrays: dict) -> dict:
    """Precipitation rate (m/s), cloud base / top (m AGL, -1 where it is not
    raining or there is no cloud layer), 2 m temperature (K), roughness length
    (m) per (time, y, x), and land use, cached in the WRF array dict."""
    from netCDF4 import Dataset

    with _MET_LOCK:
        if "disp_met" in arrays:
            return arrays["disp_met"]
        z3d = arrays["z3d"]
        nt, nzw, ny, nx = z3d.shape
        precip = np.zeros((nt, ny, nx))
        cbase = np.full((nt, ny, nx), -1.0)
        ctop = np.full((nt, ny, nx), -1.0)
        t2 = np.empty((nt, ny, nx))
        swdown = np.zeros((nt, ny, nx))
        rh2 = np.zeros((nt, ny, nx))
        snowc = np.zeros((nt, ny, nx))
        vegfra = np.zeros((nt, ny, nx))
        smois1 = np.zeros((nt, ny, nx))
        edust_acc = np.zeros((nt, ny, nx))
        have_edust = True
        isltyp = None
        lu = None
        mminlu = ""
        t_off = 0
        for f, keep in zip(arrays["files"], arrays["file_slices"]):
            ft = keep.stop - keep.start
            with Dataset(f) as nc:
                v = nc.variables

                def surface(name, default):
                    if name in v:
                        return np.asarray(np.ma.getdata(v[name][keep]), dtype=np.float64)
                    return np.full((ft, ny, nx), float(default))

                acc = surface("RAINC", 0.0) + surface("RAINNC", 0.0)  # mm, accumulated
                if "XTIME" in v and v["XTIME"].shape[0] >= keep.stop:
                    hours = (np.asarray(v["XTIME"][keep], dtype=np.float64) - float(v["XTIME"][keep.start])) / 60.0
                else:
                    hours = np.arange(ft, dtype=np.float64)
                # Rate over each output interval from the accumulated totals (the
                # last hour of each file has no following total and stays dry).
                rate = np.zeros((ft, ny, nx))
                if ft > 1:
                    dh = np.maximum(np.diff(hours), 1e-6)[:, None, None]
                    rate[:-1] = np.maximum(np.diff(acc, axis=0), 0.0) / dh
                rate[rate < PRECIP_MIN_MM_H] = 0.0  # rounding noise in the accumulations
                precip[t_off:t_off + ft] = rate / 1000.0 / 3600.0
                t2[t_off:t_off + ft] = surface("T2", 288.0)
                swdown[t_off:t_off + ft] = surface("SWDOWN", 0.0)
                snowc[t_off:t_off + ft] = surface("SNOWC", 0.0)
                vegfra[t_off:t_off + ft] = surface("VEGFRA", 0.0)
                if "SMOIS" in v:
                    smois1[t_off:t_off + ft] = np.asarray(np.ma.getdata(v["SMOIS"][keep, 0]), dtype=np.float64)
                if "TOT_EDUST" in v:  # dust emission accumulated since the WRF run began, kg/m2
                    edust_acc[t_off:t_off + ft] = surface("TOT_EDUST", 0.0)
                else:
                    have_edust = False
                if isltyp is None and "ISLTYP" in v:
                    isltyp = np.asarray(np.ma.getdata(v["ISLTYP"][0]), dtype=np.int32)
                # 2 m relative humidity (for wet surfaces in the gas resistance method).
                q2 = surface("Q2", 0.0)
                psfc = surface("PSFC", 101325.0)
                es2 = 611.2 * np.exp(17.67 * (t2[t_off:t_off + ft] - 273.15) / (t2[t_off:t_off + ft] - 29.65))
                rh2[t_off:t_off + ft] = q2 / (0.622 * es2 / np.maximum(psfc - es2, 1.0))
                if lu is None and "LU_INDEX" in v:
                    lu = np.asarray(np.ma.getdata(v["LU_INDEX"][0]), dtype=np.int32)
                    mminlu = str(getattr(nc, "MMINLU", "")).strip()

                # Cloud layer where it rains (HYSPLIT: base where RH first reaches
                # 80 %, top where it then drops below 60 %), from mass-level RH.
                have_rh = all(name in v for name in ("QVAPOR", "P", "PB", "T"))
                for tt in range(ft):
                    t = t_off + tt
                    raining = precip[t] > 0.0
                    if not have_rh or not raining.any():
                        continue
                    k_src = keep.start + tt
                    p = np.asarray(v["P"][k_src], dtype=np.float64) + np.asarray(v["PB"][k_src], dtype=np.float64)
                    temp = (np.asarray(v["T"][k_src], dtype=np.float64) + 300.0) * (p / 1e5) ** 0.2857
                    es = 611.2 * np.exp(17.67 * (temp - 273.15) / (temp - 29.65))
                    qs = 0.622 * es / np.maximum(p - es, 1.0)
                    rh = np.asarray(v["QVAPOR"][k_src], dtype=np.float64) / qs
                    zm = 0.5 * (z3d[t, :-1] + z3d[t, 1:]) - z3d[t, 0]  # mass-level heights AGL
                    nz = rh.shape[0]
                    wet = rh >= 0.8
                    has_base = wet.any(axis=0) & raining
                    kb = np.argmax(wet, axis=0)
                    above = (np.arange(nz)[:, None, None] > kb[None]) & (rh < 0.6)
                    has_top = above.any(axis=0)
                    kt = np.where(has_top, np.argmax(above, axis=0), nz - 1)
                    jj, ii = np.nonzero(has_base)
                    cbase[t, jj, ii] = zm[kb[jj, ii], jj, ii]
                    ctop[t, jj, ii] = zm[kt[jj, ii], jj, ii]
            t_off += ft

        # Roughness length from the neutral log law at the lowest mass level
        # (the files carry no ZNT): z0 = z1 exp(-k U1 / u*).
        u = arrays["u"][:, 0]
        vv = arrays["v"][:, 0]
        speed = np.hypot(0.5 * (u[:, :, :-1] + u[:, :, 1:]), 0.5 * (vv[:, :-1, :] + vv[:, 1:, :]))
        z1 = 0.5 * (z3d[:, 1] - z3d[:, 0])
        z0 = np.clip(z1 * np.exp(-0.4 * speed / np.maximum(arrays["ust"], USTAR_MIN)), 1e-5, 2.0)

        # Dust emitted in each hour (kg/m2): the rise of the accumulation to the
        # next output time. A fall (a run restarting between files) counts as
        # none; the last hour has no following total.
        edust = None
        if have_edust:
            edust = np.zeros((nt, ny, nx))
            if nt > 1:
                edust[:-1] = np.maximum(np.diff(edust_acc, axis=0), 0.0)

        met = {
            "precip": np.ascontiguousarray(precip),
            "cbase": np.ascontiguousarray(cbase),
            "ctop": np.ascontiguousarray(ctop),
            "t2": np.ascontiguousarray(t2),
            "z0": np.ascontiguousarray(z0),
            "swdown": swdown,
            "rh2": rh2,
            "snowc": snowc,
            "vegfra": vegfra,
            "smois1": smois1,
            "edust": edust,
            "isltyp": isltyp,
            "lu": lu,
            "mminlu": mminlu,
        }
        arrays["disp_met"] = met
        return met


# ---------------------------------------------------------------------------
# Particles and their masses
# ---------------------------------------------------------------------------

def source_groups(names: Sequence[str], apportion: bool, extra: Sequence[str] = ()) -> Tuple[List[str], Dict[str, int]]:
    """Group names and a name -> index map. Without apportionment (or with
    more than MAX_GROUPS groups) everything is one group."""
    unique = list(dict.fromkeys(list(names) + list(extra)))
    if not apportion or len(unique) > MAX_GROUPS:
        return [ALL_SOURCES], {n: 0 for n in unique}
    return unique, {n: i for i, n in enumerate(unique)}


def build_particle_set(df: pd.DataFrame, kinds: np.ndarray, masses: np.ndarray,
                       setup: DispersionSetup, groups: List[str], group_index: Dict[str, int]) -> ParticleSet:
    """Kernel arrays for particles of given kinds (rows of setup.bin_rows())
    each carrying ``masses`` of its own pollutant. Other pollutants (formed by
    conversion) take their first size."""
    rows = setup.bin_rows()
    npol = len(setup.pollutants)
    first = {}
    for r, (s, b, d) in enumerate(rows):
        first.setdefault(s, r)
    pp_kind = np.zeros((len(rows), npol, PP_SIZE))
    bin_kind = np.zeros((len(rows), npol), dtype=np.int64)
    for r, (s, b, d) in enumerate(rows):
        for s2, p in enumerate(setup.pollutants):
            r2 = r if s2 == s else first[s2]
            pp_kind[r, s2] = p.params(rows[r2][2])
            bin_kind[r, s2] = r2
    own_kind = np.array([s for s, _, _ in rows], dtype=np.int64)
    kinds = np.asarray(kinds, dtype=np.int64)
    own = own_kind[kinds]
    mass0 = np.zeros((len(kinds), npol))
    mass0[np.arange(len(kinds)), own] = masses
    emitted = np.bincount(own, weights=masses, minlength=npol).astype(float)
    df = df.copy()
    df["kind"] = kinds
    src = df["group"].map(group_index).to_numpy(dtype=np.int64)
    return ParticleSet(
        df=df, pp=np.ascontiguousarray(pp_kind[kinds]), own=np.ascontiguousarray(own),
        mass0=np.ascontiguousarray(mass0), src=np.ascontiguousarray(src),
        binid=np.ascontiguousarray(bin_kind[kinds]), groups=groups, emitted=emitted,
    )


def assign_particles(
    particles_df: pd.DataFrame,
    setup: DispersionSetup,
    emission_frequency_hours: float,
    source_rates: Optional[dict] = None,
    extra_groups: Sequence[str] = (),
    source_window_hours: Optional[dict] = None,
) -> ParticleSet:
    """Give every scheduled particle a kind (pollutant and size bin) and a mass.

    Each release window (per source, counted from its first release) emits
    rate x window hours of each pollutant, shared by the particles released
    in it: kinds are assigned in turn so every kind gets particles, and a
    kind's share of the mass (its pollutant's rate times its mass fraction)
    is divided equally among its particles. A window is
    emission_frequency_hours long, or source_window_hours[name] for a source
    with its own release interval. source_rates maps a source name to
    {pollutant index: rate}, overriding the pollutant's emission rate."""
    rows = setup.bin_rows()
    frac = {}
    for s, p in enumerate(setup.pollutants):
        for b, (d, f) in enumerate(p.bin_list()):
            frac[(s, b)] = f
    df = particles_df.copy()
    if "group" not in df.columns:
        df["group"] = df["source_name"]
    names = list(dict.fromkeys(df["source_name"]))
    rates = {}
    for name in names:
        r = {s: p.emission_rate for s, p in enumerate(setup.pollutants)}
        r.update((source_rates or {}).get(name, {}))
        rates[name] = r
    windows = {name: float((source_window_hours or {}).get(name) or emission_frequency_hours) for name in names}
    t0 = df.groupby("source_name")["emission_time"].transform("min")
    freq_row = df["source_name"].map(windows)
    df["_window"] = np.floor((df["emission_time"] - t0) / freq_row + 1e-9).astype(int)
    kinds = np.empty(len(df), dtype=np.int64)
    masses = np.zeros(len(df))
    pos = 0
    for (name, win), idx in df.groupby(["source_name", "_window"], sort=False).indices.items():
        active = [r for r, (s, b, d) in enumerate(rows) if rates[name].get(s, 0.0) > 0]
        if not active:
            raise ValueError(f"Source {name} emits nothing (all its emission rates are 0).")
        if len(idx) < len(active):
            raise ValueError(
                f"Each release needs at least {len(active)} particles (one per pollutant and size bin); "
                "increase the particles per source."
            )
        k = np.array(active)[np.arange(len(idx)) % len(active)]
        counts = np.bincount(np.arange(len(idx)) % len(active))
        kinds[idx] = k
        for j, r in enumerate(active):
            s, b, _ = rows[r]
            sel = idx[np.arange(len(idx)) % len(active) == j]
            masses[sel] = rates[name][s] * windows[name] * frac[(s, b)] / counts[j]
        pos += len(idx)
    df = df.drop(columns="_window")
    groups, gi = source_groups(df["group"], setup.apportion, extra_groups)
    return build_particle_set(df, kinds, masses, setup, groups, gi)


def merge_particle_sets(a: ParticleSet, b: ParticleSet) -> ParticleSet:
    return ParticleSet(
        df=pd.concat([a.df, b.df], ignore_index=True),
        pp=np.ascontiguousarray(np.concatenate([a.pp, b.pp])),
        own=np.ascontiguousarray(np.concatenate([a.own, b.own])),
        mass0=np.ascontiguousarray(np.concatenate([a.mass0, b.mass0])),
        src=np.ascontiguousarray(np.concatenate([a.src, b.src])),
        binid=np.ascontiguousarray(np.concatenate([a.binid, b.binid])),
        groups=a.groups, emitted=a.emitted + b.emitted,
    )


def _systematic_sample(weights: np.ndarray, n: int, rng: np.random.Generator) -> np.ndarray:
    """n indices drawn in proportion to weights (systematic sampling: every
    index with weight above total / n is drawn at least once)."""
    c = np.cumsum(weights, dtype=np.float64)
    total = c[-1]
    u = (rng.random() + np.arange(n)) * total / n
    return np.minimum(np.searchsorted(c, u, side="right"), len(weights) - 1)


# ---------------------------------------------------------------------------
# Dust emission (HYSPLIT simplified PM10 dust module)
# ---------------------------------------------------------------------------

def gas_resistance_fields(arrays: dict, setup: "DispersionSetup") -> np.ndarray:
    """Wesely surface resistance Rc (s/m) per (pollutant, time, y, x) for the
    pollutants that are gases with the resistance method (other rows are
    unused); a (1, 1, 1, 1) placeholder when there are none."""
    from .wesely import resistance_fields

    gases = [i for i, p in enumerate(setup.pollutants) if p.gas_resistance]
    if not gases:
        return np.zeros((1, 1, 1, 1))
    met = dispersion_met(arrays)
    months = [int(str(t)[5:7]) for t in arrays["times"]]
    rc = resistance_fields(met, arrays["lat2d"], months, [setup.pollutants[i].wesely_params() for i in gases])
    nt, ny, nx = rc.shape[1:]
    out = np.full((len(setup.pollutants), nt, ny, nx), 1e10)
    out[gases] = rc
    return out


def desert_mask(met: dict) -> np.ndarray:
    lu = met.get("lu")
    if lu is None:
        raise ValueError("The WRF file has no land use (LU_INDEX): dust emission needs it.")
    mminlu = met.get("mminlu", "")
    cat = DESERT_CATEGORY.get(mminlu)
    if cat is None:
        cat = 19 if "USGS" in mminlu.upper() else 16
    return lu == cat


def _box_mask(arrays: dict, box: Optional[Tuple[float, float, float, float]]) -> np.ndarray:
    lat2d, lon2d = arrays["lat2d"], arrays["lon2d"]
    if box is None:
        return np.ones(lat2d.shape, dtype=bool)
    la0, la1, lo0, lo1 = box
    return (lat2d >= min(la0, la1)) & (lat2d <= max(la0, la1)) & (lon2d >= min(lo0, lo1)) & (lon2d <= max(lo0, lo1))


def wrf_dust_grams(arrays: dict, met: dict, box, hours: Sequence[int]) -> Optional[float]:
    """Grams the WRF run's own dust scheme emitted in the box over the release
    hours (None when the files have no TOT_EDUST)."""
    edust = met.get("edust")
    if edust is None:
        return None
    area = (arrays["dx"] / arrays["mapfac"][0]) ** 2
    mask = _box_mask(arrays, box)
    nt = edust.shape[0]
    return float(sum((edust[int(h)][mask] * area[mask]).sum() for h in hours if 0 <= int(h) < nt) * 1000.0)


def dust_emissions(arrays: dict, met: dict, box: Optional[Tuple[float, float, float, float]],
                   hours: Sequence[int], ustar_threshold: float = DUST_USTAR_T, scheme: str = "hysplit",
                   threshold_factor: float = 1.0, scale: float = 1.0) -> List[Tuple[np.ndarray, np.ndarray]]:
    """Per release hour: (indices of emitting WRF cells (flat), grams emitted
    in the hour per cell) inside box (lat_min, lat_max, lon_min, lon_max;
    None = the whole domain), times scale.

    scheme "wrf": the WRF run's own dust emission (the hour's rise in
    TOT_EDUST). "hysplit": HYSPLIT's simplified algorithm, 0.01 u*^4 g/m2/s
    from desert cells where u* exceeds the threshold (times threshold_factor,
    HYSPLIT's P10F) and no rain falls in the hour (HYSPLIT v5.2.2 and v5.4.2
    emit nothing from a raining cell: tests/hysplit_equivalence). "filtered":
    the same, but also not from water, bedrock or land-ice soils, nor where
    vegetation cover, top-layer soil moisture or snow cover exceed
    DUST_VEGFRA_MAX, DUST_SMOIS_MAX, DUST_SNOWC_MAX."""
    if scheme not in DUST_SCHEMES:
        raise ValueError(f"Unknown dust scheme {scheme!r}: use one of {', '.join(DUST_SCHEMES)}.")
    if threshold_factor <= 0 or scale <= 0:
        raise ValueError("The dust threshold factor and scale factor must be positive.")
    area = ((arrays["dx"] / arrays["mapfac"][0]) ** 2).ravel()  # m2 per cell
    box_mask = _box_mask(arrays, box)
    out = []
    if scheme == "wrf":
        edust = met.get("edust")
        if edust is None:
            raise ValueError("The WRF file(s) have no dust emission output (TOT_EDUST): use the "
                             "'filtered' or 'HYSPLIT simplified' dust scheme.")
        flat = np.flatnonzero(box_mask)
        for h in hours:
            t = min(max(int(h), 0), edust.shape[0] - 1)
            e = edust[t].ravel()[flat]
            on = e > 0.0
            out.append((flat[on], e[on] * 1000.0 * area[flat[on]] * scale))
        return out

    mask = desert_mask(met) & box_mask
    if scheme == "filtered" and met.get("isltyp") is not None:
        mask &= ~np.isin(met["isltyp"], DUST_NO_SOIL)
    flat = np.flatnonzero(mask)
    ust = arrays["ust"]
    threshold = ustar_threshold * threshold_factor
    for h in hours:
        t = min(max(int(h), 0), ust.shape[0] - 1)
        u = ust[t].ravel()[flat]
        on = u > threshold
        if scheme == "filtered":
            for name, limit in (("vegfra", DUST_VEGFRA_MAX), ("smois1", DUST_SMOIS_MAX), ("snowc", DUST_SNOWC_MAX)):
                field_ = met.get(name)
                if field_ is not None:
                    on &= field_[t].ravel()[flat] <= limit
        on &= met["precip"][t].ravel()[flat] <= 0.0     # no dust from a raining cell, as in HYSPLIT
        g = DUST_K * u[on] ** 4 * area[flat[on]] * 3600.0 * scale
        out.append((flat[on], g))
    return out


def dust_particle_set(arrays: dict, met: dict, setup: DispersionSetup,
                      box: Optional[Tuple[float, float, float, float]], hours: Sequence[int],
                      particles_per_hour: int, height: float, height_top: Optional[float],
                      seed: int = 0, extra_groups: Sequence[str] = (), scheme: str = "hysplit",
                      threshold_factor: float = 1.0, scale: float = 1.0) -> Tuple[ParticleSet, int]:
    """Dust particles: each release hour's emission (see dust_emissions) is
    carried by particles_per_hour particles of equal mass, placed at emitting
    cells in proportion to their emission and spread over the cell and the
    hour; pollutant 1's size bins are assigned in turn. Returns the set and
    the number of emitting cell-hours."""
    rng = np.random.default_rng(seed)
    per_unit = 1.0 / GRAMS_PER_UNIT[setup.units]
    rows = setup.bin_rows()
    p0 = setup.pollutants[0]
    bins = p0.bin_list()
    nb = len(bins)
    lat2d, lon2d = arrays["lat2d"], arrays["lon2d"]
    dlat = np.gradient(lat2d, axis=0).ravel()
    dlon = np.gradient(lon2d, axis=1).ravel()
    frames, kinds, masses = [], [], []
    n_cells = 0
    emissions = dust_emissions(arrays, met, box, hours, scheme=scheme, threshold_factor=threshold_factor, scale=scale)
    for h, (cells, grams) in zip(hours, emissions):
        total = grams.sum() * per_unit
        if total <= 0:
            continue
        n_cells += len(cells)
        n = max(int(particles_per_hour), nb)
        pick = cells[_systematic_sample(grams, n, rng)]
        k = np.arange(n) % nb
        counts = np.bincount(k, minlength=nb)
        m = np.array([bins[b][1] for b in k]) * total / counts[k]
        lo = top = height
        if height_top is not None and height_top > height:
            top = height_top
        frames.append(pd.DataFrame({
            "lat": lat2d.ravel()[pick] + (rng.random(n) - 0.5) * dlat[pick],
            "lon": lon2d.ravel()[pick] + (rng.random(n) - 0.5) * dlon[pick],
            "height": lo + (top - lo) * rng.random(n),
            "emission_time": float(h) + rng.random(n) * 0.999,
            "source_name": "Dust",
            "group": "Dust",
        }))
        kinds.append(k)  # pollutant 1's bins are rows 0..nb-1
        masses.append(m)
    if not frames:
        if scheme == "wrf":
            raise ValueError("No dust was emitted: the WRF run's dust scheme emitted none in the area "
                             "during the release hours.")
        raise ValueError("No dust was emitted: no rain-free desert cells in the area had a friction velocity "
                         f"above {DUST_USTAR_T * threshold_factor:g} m/s"
                         + (" (with dry, unvegetated, snow-free ground)" if scheme == "filtered" else "")
                         + " during the release hours.")
    df = pd.concat(frames, ignore_index=True)
    df.insert(0, "particle_id", np.arange(len(df)))
    groups, gi = source_groups(["Dust"], setup.apportion, extra_groups)
    ps = build_particle_set(df, np.concatenate(kinds), np.concatenate(masses), setup, groups, gi)
    return ps, n_cells


# ---------------------------------------------------------------------------
# Plume rise (Briggs, from a heat release; HYSPLIT's emission heat field)
# ---------------------------------------------------------------------------

def briggs_rise(arrays: dict, lat: float, lon: float, stack_height: float, t_hours: float, heat_mw: float) -> float:
    """Final buoyant plume rise (m) for a heat release heat_mw (MW) at
    stack_height (m AGL) at time t_hours: Briggs (1975) as in HYSPLIT, with the
    WRF wind at the stack top (at least 1 m/s) and stability from the surface
    heat flux (unstable / neutral) or the potential temperature gradient."""
    if heat_mw <= 0:
        return 0.0
    lat2d, lon2d = arrays["lat2d"], arrays["lon2d"]
    j, i = np.unravel_index(np.argmin((lat2d - lat) ** 2 + (lon2d - lon) ** 2), lat2d.shape)
    nt = arrays["u"].shape[0]
    t = min(max(int(round(t_hours)), 0), nt - 1)
    z = arrays["z3d"][t, :, j, i]
    zm = 0.5 * (z[:-1] + z[1:]) - z[0]
    u = 0.5 * (arrays["u"][t, :, j, i] + arrays["u"][t, :, j, i + 1])
    v = 0.5 * (arrays["v"][t, :, j, i] + arrays["v"][t, :, j + 1, i])
    speed = max(float(np.interp(stack_height, zm, np.hypot(u, v))), 1.0)
    f = 8.8 * heat_mw  # buoyancy flux, m4/s3 (g Q / (pi cp rho T))
    th = arrays["theta"][t, :, j, i]
    k = int(np.clip(np.searchsorted(zm, stack_height), 1, len(zm) - 1))
    dthdz = float((th[k] - th[k - 1]) / max(zm[k] - zm[k - 1], 1.0))
    unstable = arrays["linv"][t, j, i] < 0 and stack_height < arrays["pblh"][t, j, i]
    if not unstable and dthdz > 1e-3:
        s = 9.81 / float(th[k]) * dthdz
        rise = 2.6 * (f / (speed * s)) ** (1.0 / 3.0)
    elif f < 55.0:
        rise = 21.425 * f ** 0.75 / speed
    else:
        rise = 38.71 * f ** 0.6 / speed
    return float(min(rise, 5000.0))


def apply_plume_rise(particles_df: pd.DataFrame, arrays: dict, sources: Sequence) -> Dict[str, float]:
    """Raise particles of sources with a heat release by their plume rise at
    each release time (in place). Returns the largest rise per source."""
    out = {}
    for s in sources:
        heat = getattr(s, "heat_mw", None)
        if not heat:
            continue
        sel = particles_df["source_name"] == s.name
        times = particles_df.loc[sel, "emission_time"]
        rise = {t: briggs_rise(arrays, s.lat, s.lon, s.height, t, heat) for t in np.unique(times)}
        particles_df.loc[sel, "height"] += times.map(rise).to_numpy()
        out[s.name] = max(rise.values()) if rise else 0.0
    return out


# ---------------------------------------------------------------------------
# Grids
# ---------------------------------------------------------------------------

def grid_nbytes(grid: ConcentrationGrid, run_end: float, npol: int, ngroup: int, nres: int) -> int:
    lats, lons = grid.nodes()
    nper = len(grid.period_edges(run_end)) - 1
    cells = len(lats) * len(lons) * nper
    return 8 * cells * (npol * ngroup * (len(grid.level_tops) + 2) + nres)


def accumulation_grids(grid: ConcentrationGrid, run_end: float, npol: int = 1, ngroup: int = 1, nres: int = 0):
    """Zeroed per-thread grids and the kernel's grid description; nres ground
    reservoir rows (particle kinds) for resuspension, 0 = none. Fewer thread
    blocks are used when the grids are large. Returns (gridp, level_tops,
    period_edges, conc, dep, res, (lats, lons))."""
    grid.validate()
    lats, lons = grid.nodes()
    edges = grid.period_edges(run_end)
    tops = np.asarray(grid.level_tops, dtype=np.float64)
    per_block = grid_nbytes(grid, run_end, npol, ngroup, nres)
    nb = min(numba.get_num_threads(), int(GRID_BYTES_MAX // max(per_block, 1)))
    if nb < 1:
        raise ValueError(
            f"Concentration grid too large ({len(lats)} x {len(lons)} cells, {len(edges) - 1} periods, "
            f"{len(tops)} layers, {npol} pollutants, {ngroup} source groups): use a coarser spacing, a smaller "
            "span, a longer averaging period, fewer layers or turn off per-source results."
        )
    cell_m = grid.spacing * math.pi / 180.0 * R_EARTH * max(math.cos(math.radians(abs(grid.center_lat))), 0.1)
    gridp = np.array([lats[0], lons[0], grid.spacing, grid.spacing, cell_m])
    nper = len(edges) - 1
    conc = np.zeros((nb, npol, ngroup, nper, len(tops), len(lats), len(lons)))
    dep = np.zeros((nb, npol, ngroup, 2, nper, len(lats), len(lons)))
    res = np.zeros((nb, nres, nper, len(lats), len(lons))) if nres > 0 else np.zeros((nb, 1, 0, 1, 1))
    return gridp, tops, edges, conc, dep, res, (lats, lons)


def cell_areas(lats: np.ndarray, spacing: float) -> np.ndarray:
    """Area (m2) of grid cells centred on lats, spacing degrees square."""
    d = spacing
    return R_EARTH ** 2 * math.radians(d) * (np.sin(np.radians(lats + d / 2)) - np.sin(np.radians(lats - d / 2)))


# ---------------------------------------------------------------------------
# Resuspension (HYSPLIT resuspension factor)
# ---------------------------------------------------------------------------

def resuspension_set(res_sum: np.ndarray, setup: DispersionSetup, lats: np.ndarray, lons: np.ndarray,
                     spacing: float, edges: np.ndarray, arrays: dict, n_particles: int,
                     groups: List[str], group_index: Dict[str, int], seed: int = 1
                     ) -> Tuple[Optional[ParticleSet], np.ndarray]:
    """Particles lifted from the ground deposit. res_sum[row, period, j, i] is
    the mass of particle kind row deposited in each period (from the first
    pass). The deposit S of each cell is lifted at the rate K k u* (1/s)
    (HYSPLIT resuspension factor K, 1/m; von Karman k = 0.4; u* of the WRF
    cell): in each period the deposit from earlier periods loses
    S (1 - exp(-K k u* dt)), released as new particles from the lowest
    RESUSPENSION_HEIGHT metres, spread over the cell and the period. One
    generation: deposits of resuspended particles are not lifted again.
    Returns (particle set or None, mass lifted per (pollutant, period, j, i))."""
    from scipy.spatial import cKDTree

    rows = setup.bin_rows()
    npol = len(setup.pollutants)
    nper = len(edges) - 1
    ny, nx = len(lats), len(lons)
    lifted = np.zeros((npol, nper, ny, nx))
    cells = np.flatnonzero(res_sum.sum(axis=(0, 1)) > 0)
    if not len(cells) or setup.resuspension_factor <= 0:
        return None, lifted
    jj, ii = np.unravel_index(cells, (ny, nx))
    tree = cKDTree(np.column_stack([arrays["lat2d"].ravel(), arrays["lon2d"].ravel()]))
    _, wrf_idx = tree.query(np.column_stack([lats[jj], lons[ii]]))
    ust = arrays["ust"].reshape(arrays["ust"].shape[0], -1)
    nt = ust.shape[0]
    us = np.empty((nper, len(cells)))
    for k in range(nper):
        hrs = np.arange(int(math.floor(edges[k])), max(int(math.ceil(edges[k + 1])), int(math.floor(edges[k])) + 1))
        hrs = np.clip(hrs, 0, nt - 1)
        us[k] = ust[hrs][:, wrf_idx].mean(axis=0)
    dt = np.diff(edges) * 3600.0
    lift_rows = np.zeros((len(rows), nper, len(cells)))
    for r, (s, b, d) in enumerate(rows):
        if d <= 0:
            continue
        dep_r = res_sum[r][:, jj, ii]
        if not dep_r.any():
            continue
        stock = np.zeros(len(cells))
        for k in range(nper):
            lift = stock * (1.0 - np.exp(-setup.resuspension_factor * 0.4 * us[k] * dt[k]))
            lift_rows[r, k] = lift
            stock += dep_r[k] - lift
    total = lift_rows.sum()
    if total <= 0:
        return None, lifted
    area = cell_areas(lats, spacing)[jj]
    for r, (s, b, d) in enumerate(rows):
        lifted[s][:, jj, ii] += lift_rows[r] / area[None, :]
    rng = np.random.default_rng(seed)
    flat = lift_rows.ravel()
    n = max(int(n_particles), 1)
    pick = _systematic_sample(flat, n, rng)
    r_idx, k_idx, c_idx = np.unravel_index(pick, lift_rows.shape)
    # Each particle carries an equal share of its kind's lifted mass.
    per_row_mass = lift_rows.sum(axis=(1, 2))
    per_row_n = np.bincount(r_idx, minlength=len(rows))
    masses = per_row_mass[r_idx] / per_row_n[r_idx]
    t0 = edges[:-1][k_idx]
    df = pd.DataFrame({
        "particle_id": np.arange(n),
        "lat": lats[jj[c_idx]] + (rng.random(n) - 0.5) * spacing,
        "lon": lons[ii[c_idx]] + (rng.random(n) - 0.5) * spacing,
        "height": RESUSPENSION_HEIGHT * rng.random(n),
        "emission_time": t0 + rng.random(n) * np.diff(edges)[k_idx] * 0.999,
        "source_name": RESUSPENSION_GROUP,
        "group": RESUSPENSION_GROUP,
    })
    ps = build_particle_set(df, r_idx, masses, setup, groups, group_index)
    ps.emitted = np.zeros(npol)  # lifted mass was already counted when it was released
    return ps, lifted


# ---------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------

def finish(
    conc_sum: np.ndarray, dep_sum: np.ndarray, lats: np.ndarray, lons: np.ndarray,
    grid: ConcentrationGrid, tops: np.ndarray, edges: np.ndarray,
    mass_fraction: np.ndarray, setup: DispersionSetup, groups: List[str], emitted: np.ndarray,
    start_time: str = "", resuspended: Optional[np.ndarray] = None, dust_emitted: float = 0.0,
) -> DispersionResult:
    """Turn the kernel sums (mass x seconds; mass) into mass/m3 and mass/m2.
    conc_sum (npol, ngroup, nper, nlev, ny, nx); dep_sum (npol, ngroup, 2, nper, ny, nx)."""
    area = np.broadcast_to(cell_areas(lats, grid.spacing)[:, None], (len(lats), len(lons)))
    depth = np.diff(np.concatenate([[0.0], tops]))
    seconds = np.diff(edges) * 3600.0
    conc = conc_sum / (area * depth[:, None, None] * seconds[:, None, None, None])
    return DispersionResult(
        lats=lats, lons=lons, level_tops=tops, period_edges=edges,
        conc_by=conc,
        dry_by=dep_sum[:, :, 0] / area,
        wet_by=dep_sum[:, :, 1] / area,
        mass_fraction=mass_fraction, pollutants=list(setup.pollutants), groups=list(groups),
        emitted=np.asarray(emitted, dtype=float), start_time=start_time, resuspended=resuspended,
        conversions=list(setup.conversions), dust_emitted=dust_emitted,
    )


# ---------------------------------------------------------------------------
# Air-quality statistics and receptors
# ---------------------------------------------------------------------------

def rolling_mean(series: np.ndarray, window_periods: int) -> np.ndarray:
    """Means over window_periods consecutive periods along axis 0 (one value
    per complete window)."""
    n = max(int(window_periods), 1)
    if n == 1:
        return series
    if series.shape[0] < n:
        return series[:0]
    c = np.cumsum(np.concatenate([np.zeros((1,) + series.shape[1:]), series], axis=0), axis=0)
    return (c[n:] - c[:-n]) / n


def window_periods(result: DispersionResult, window_hours: float) -> int:
    return max(int(round(window_hours / result.average_hours)), 1)


def percentile_nearest_rank(series: np.ndarray, pct: float) -> np.ndarray:
    """Nearest-rank percentile along axis 0 (the value with pct % of samples at
    or below it, as used for air-quality limit values)."""
    n = series.shape[0]
    if n == 0:
        return np.zeros(series.shape[1:])
    rank = min(max(int(math.ceil(pct / 100.0 * n)), 1), n)
    return np.sort(series, axis=0)[rank - 1]


def aq_statistics(result: DispersionResult, pollutant: int = 0, level: int = 0, window_hours: float = 1.0,
                  threshold: Optional[float] = None, percentile: Optional[float] = None) -> Dict[str, np.ndarray]:
    """Per grid cell, in the display units (µg/m³ for mass): highest period
    average, run mean, highest rolling window_hours average, number of rolling
    averages above threshold, and the percentile of the rolling averages."""
    _, f, _, _ = MASS_UNITS[result.units]
    c = result.concentration[pollutant][:, level] * f
    roll = rolling_mean(c, window_periods(result, window_hours))
    out = {
        "max_period": c.max(axis=0),
        "mean": c.mean(axis=0),
        "max_rolling": roll.max(axis=0) if len(roll) else np.zeros(c.shape[1:]),
    }
    if threshold is not None:
        out["exceedances"] = (roll > threshold).sum(axis=0)
    if percentile is not None:
        out["percentile"] = percentile_nearest_rank(roll, percentile)
    return out


def _receptor_cells(result: DispersionResult, receptors: Sequence[Tuple[str, float, float]]):
    d = result.lats[1] - result.lats[0] if len(result.lats) > 1 else 1.0
    cells = []
    for name, lat, lon in receptors:
        j = int(math.floor((lat - result.lats[0]) / d + 0.5))
        i = int(math.floor((lon - result.lons[0]) / d + 0.5))
        inside = 0 <= j < len(result.lats) and 0 <= i < len(result.lons)
        cells.append((name, lat, lon, j, i, inside))
    return cells


def receptor_series(result: DispersionResult, receptors: Sequence[Tuple[str, float, float]]) -> pd.DataFrame:
    """Time series at receptors (the grid cell containing each): one row per
    receptor, pollutant and period; concentration per layer (display units),
    dry / wet deposition (display units), and each source group's share of the
    first layer's concentration."""
    conc_label, cf, dep_label, df_ = MASS_UNITS[result.units]
    rows = []
    edges = result.period_edges
    conc_by = result.conc_by
    for name, lat, lon, j, i, inside in _receptor_cells(result, receptors):
        for s, p in enumerate(result.pollutants):
            for k in range(len(edges) - 1):
                row = {"receptor": name, "lat": lat, "lon": lon, "pollutant": p.name,
                       "period_start_h": edges[k], "period_end_h": edges[k + 1]}
                bottom = 0.0
                for lv, top in enumerate(result.level_tops):
                    row[f"conc_{bottom:g}-{top:g}m ({conc_label})"] = (
                        float(conc_by[s, :, k, lv, j, i].sum()) * cf if inside else np.nan)
                    bottom = top
                row[f"dry_dep ({dep_label})"] = float(result.dry_by[s, :, k, j, i].sum()) * df_ if inside else np.nan
                row[f"wet_dep ({dep_label})"] = float(result.wet_by[s, :, k, j, i].sum()) * df_ if inside else np.nan
                if len(result.groups) > 1:
                    for g, gname in enumerate(result.groups):
                        row[f"conc_layer1_from_{gname} ({conc_label})"] = (
                            float(conc_by[s, g, k, 0, j, i]) * cf if inside else np.nan)
                rows.append(row)
    return pd.DataFrame(rows)


def receptor_summary(result: DispersionResult, receptors: Sequence[Tuple[str, float, float]],
                     window_hours: float = 1.0, threshold: Optional[float] = None,
                     percentile: Optional[float] = None) -> pd.DataFrame:
    """Per receptor and pollutant (first layer, display units): highest period
    average, run mean, highest rolling average, exceedances and percentile."""
    conc_label, cf, _, _ = MASS_UNITS[result.units]
    w = window_periods(result, window_hours)
    rows = []
    for name, lat, lon, j, i, inside in _receptor_cells(result, receptors):
        for s, p in enumerate(result.pollutants):
            row = {"receptor": name, "lat": lat, "lon": lon, "pollutant": p.name,
                   "inside_grid": inside}
            if inside:
                c = result.conc_by[s, :, :, 0, j, i].sum(axis=0) * cf
                roll = rolling_mean(c, w)
                row[f"max period average ({conc_label})"] = float(c.max())
                row[f"mean ({conc_label})"] = float(c.mean())
                row[f"max {window_hours:g}-h rolling average ({conc_label})"] = float(roll.max()) if len(roll) else np.nan
                if threshold is not None:
                    row[f"{window_hours:g}-h averages above {threshold:g}"] = int((roll > threshold).sum())
                if percentile is not None:
                    row[f"{percentile:g}th percentile ({conc_label})"] = float(percentile_nearest_rank(roll[:, None], percentile)[0])
            rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------

def _var_name(name: str) -> str:
    v = re.sub(r"[^A-Za-z0-9_]", "_", name).strip("_") or "pollutant"
    return v if v[0].isalpha() else f"p_{v}"


def write_netcdf(result: DispersionResult, path: str) -> str:
    """CF-style NetCDF: per pollutant, concentration (time, level, lat, lon)
    and dry / wet deposition (time, lat, lon), plus per-source versions
    (source, ...) when results are kept by source; time is the end of each
    averaging period."""
    from netCDF4 import Dataset

    units = result.units
    with Dataset(path, "w") as nc:
        nc.title = "track-core dispersion: " + ", ".join(p.name for p in result.pollutants)
        nc.source = "track-core (HYSPLIT-style Lagrangian particle model driven by WRF)"
        nc.pollutants = ", ".join(p.name for p in result.pollutants)
        for p, e in zip(result.pollutants, result.emitted):
            setattr(nc, f"emitted_{_var_name(p.name)}", f"{e:g} {units}")
        for c in result.conversions:
            setattr(nc, f"conversion_{_var_name(result.pollutants[c.source].name)}_to_{_var_name(result.pollutants[c.target].name)}",
                    f"{c.rate_per_hour:g} per hour, mass factor {c.mass_factor:g}")
        nc.createDimension("time", len(result.period_edges) - 1)
        nc.createDimension("level", len(result.level_tops))
        nc.createDimension("lat", len(result.lats))
        nc.createDimension("lon", len(result.lons))
        by_source = len(result.groups) > 1
        if by_source:
            nc.createDimension("source", len(result.groups))
            sv = nc.createVariable("source", str, ("source",))
            sv.long_name = "source group"
            for g, name in enumerate(result.groups):
                sv[g] = name
        t = nc.createVariable("time", "f8", ("time",))
        t.units = f"hours since {result.start_time}" if result.start_time else "hours since run start"
        t.long_name = "end of averaging period"
        t[:] = result.period_edges[1:]
        tb = nc.createVariable("time_start", "f8", ("time",))
        tb.units = t.units
        tb[:] = result.period_edges[:-1]
        lv = nc.createVariable("level", "f8", ("level",))
        lv.units = "m"
        lv.long_name = "top of layer above ground"
        lv[:] = result.level_tops
        la = nc.createVariable("lat", "f8", ("lat",))
        la.units = "degrees_north"
        la[:] = result.lats
        lo = nc.createVariable("lon", "f8", ("lon",))
        lo.units = "degrees_east"
        lo[:] = result.lons
        for s, p in enumerate(result.pollutants):
            vn = _var_name(p.name)
            single = len(result.pollutants) == 1
            cname = "concentration" if single else f"{vn}_concentration"
            c = nc.createVariable(cname, "f4", ("time", "level", "lat", "lon"), zlib=True)
            c.units = f"{units}/m3"
            c.long_name = f"{p.name} air concentration, layer and period average"
            c[:] = result.conc_by[s].sum(axis=0)
            for kind, arr in (("dry_deposition", result.dry_by[s]), ("wet_deposition", result.wet_by[s])):
                v = nc.createVariable(kind if single else f"{vn}_{kind}", "f4", ("time", "lat", "lon"), zlib=True)
                v.units = f"{units}/m2"
                v.long_name = f"{p.name} {kind.replace('_', ' ')} during the period"
                v[:] = arr.sum(axis=0)
            if result.resuspended is not None:
                v = nc.createVariable("resuspended" if single else f"{vn}_resuspended", "f4", ("time", "lat", "lon"), zlib=True)
                v.units = f"{units}/m2"
                v.long_name = f"{p.name} lifted from the ground deposit during the period"
                v[:] = result.resuspended[s]
            if by_source:
                c = nc.createVariable(f"{cname}_by_source", "f4", ("source", "time", "level", "lat", "lon"), zlib=True)
                c.units = f"{units}/m3"
                c.long_name = f"{p.name} air concentration from each source group"
                c[:] = result.conc_by[s]
                for kind, arr in (("dry_deposition", result.dry_by[s]), ("wet_deposition", result.wet_by[s])):
                    v = nc.createVariable(f"{kind if single else vn + '_' + kind}_by_source", "f4",
                                          ("source", "time", "lat", "lon"), zlib=True)
                    v.units = f"{units}/m2"
                    v[:] = arr
    return path


def write_statistics_netcdf(result: DispersionResult, path: str, window_hours: float,
                            threshold: Optional[float] = None, percentile: Optional[float] = None) -> str:
    """The air-quality statistics of every grid cell (aq_statistics, for every layer) and the deposition over
    the whole run, in the display units (µg/m³ and mg/m² for a mass unit, Bq/m³ and Bq/m² for Bq): per
    pollutant, max_period, mean and max_rolling (level, lat, lon), exceedances and percentile when a limit and
    a percentile are given, and dry_deposition_total, wet_deposition_total (lat, lon)."""
    from netCDF4 import Dataset

    conc_units, _, dep_units, dep_f = MASS_UNITS[result.units]
    sampled = float(result.period_edges[-1] - result.period_edges[0])
    with Dataset(path, "w") as nc:
        nc.title = "track-core dispersion statistics: " + ", ".join(p.name for p in result.pollutants)
        nc.source = "track-core (HYSPLIT-style Lagrangian particle model driven by WRF)"
        nc.averaging_hours = float(result.average_hours)
        nc.window_hours = float(window_hours)
        nc.window_complete = int(window_hours <= sampled + 1e-9)
        if threshold is not None:
            nc.limit = float(threshold)
        if percentile is not None:
            nc.percentile = float(percentile)
        nc.createDimension("level", len(result.level_tops))
        nc.createDimension("lat", len(result.lats))
        nc.createDimension("lon", len(result.lons))
        lv = nc.createVariable("level", "f8", ("level",))
        lv.units = "m"
        lv.long_name = "top of layer above ground"
        lv[:] = result.level_tops
        la = nc.createVariable("lat", "f8", ("lat",))
        la.units = "degrees_north"
        la[:] = result.lats
        lo = nc.createVariable("lon", "f8", ("lon",))
        lo.units = "degrees_east"
        lo[:] = result.lons
        h = f"{window_hours:g}-hour"
        names = {
            "max_period": (f"highest {result.average_hours:g}-hour average", conc_units),
            "mean": ("average over all periods", conc_units),
            "max_rolling": (f"highest rolling {h} average", conc_units),
            "exceedances": (f"number of rolling {h} averages above the limit", "1"),
            "percentile": (f"percentile of the rolling {h} averages", conc_units),
        }
        single = len(result.pollutants) == 1
        for s, p in enumerate(result.pollutants):
            prefix = "" if single else f"{_var_name(p.name)}_"
            per_level = [aq_statistics(result, s, k, window_hours, threshold, percentile)
                         for k in range(len(result.level_tops))]
            for key, (long_name, units) in names.items():
                if key not in per_level[0]:
                    continue
                v = nc.createVariable(prefix + key, "i4" if key == "exceedances" else "f4",
                                      ("level", "lat", "lon"), zlib=True)
                v.units = units
                v.long_name = f"{p.name} air concentration: {long_name}"
                v[:] = np.stack([st[key] for st in per_level])
            for kind, arr in (("dry_deposition_total", result.dry_by[s]), ("wet_deposition_total", result.wet_by[s])):
                v = nc.createVariable(prefix + kind, "f4", ("lat", "lon"), zlib=True)
                v.units = dep_units
                v.long_name = f"{p.name} {kind.replace('_total', '').replace('_', ' ')} over the run"
                v[:] = arr.sum(axis=(0, 1)) * dep_f
    return path


def write_csv(result: DispersionResult, path: str) -> str:
    """One row per period and grid cell with any non-zero value (like HYSPLIT's
    con2asc): period start / end (h), lat, lon, and per pollutant the
    concentration per layer (units/m3), dry and wet deposition (units/m2)."""
    units = result.units
    rows = []
    nper = len(result.period_edges) - 1
    conc = result.concentration
    dry = result.dry_deposition
    wet = result.wet_deposition
    for k in range(nper):
        nz = (conc[:, k] > 0).any(axis=(0, 1)) | (dry[:, k] > 0).any(axis=0) | (wet[:, k] > 0).any(axis=0)
        jj, ii = np.nonzero(nz)
        if not len(jj):
            continue
        block = {
            "period_start_h": result.period_edges[k],
            "period_end_h": result.period_edges[k + 1],
            "lat": result.lats[jj],
            "lon": result.lons[ii],
        }
        for s, p in enumerate(result.pollutants):
            prefix = "" if len(result.pollutants) == 1 else f"{p.name}_"
            bottom = 0.0
            for lv, top in enumerate(result.level_tops):
                block[f"{prefix}conc_{bottom:g}-{top:g}m_{units}_per_m3"] = conc[s, k, lv, jj, ii]
                bottom = top
            block[f"{prefix}dry_dep_{units}_per_m2"] = dry[s, k, jj, ii]
            block[f"{prefix}wet_dep_{units}_per_m2"] = wet[s, k, jj, ii]
        rows.append(pd.DataFrame(block))
    df = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=["period_start_h", "period_end_h", "lat", "lon"])
    df.to_csv(path, index=False, float_format="%.6g")
    return path
