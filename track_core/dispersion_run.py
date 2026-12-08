# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""
One dispersion run from start to finish, independent of the UI: particles
(scheduled sources with plume rise, or dust emission), the kernel pass, the
optional resuspension pass, and the result grids (see dispersion.py).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from .dispersion import (
    ALL_SOURCES,
    DUST_SCHEMES,
    DUST_USTAR_T,
    GRAMS_PER_UNIT,
    MAX_GROUPS,
    RESUSPENSION_GROUP,
    ConcentrationGrid,
    DispersionResult,
    DispersionSetup,
    apply_plume_rise,
    assign_particles,
    dispersion_met,
    dust_particle_set,
    wrf_dust_grams,
    gas_resistance_fields,
    finish,
    merge_particle_sets,
    resuspension_set,
)


@dataclass
class DustSource:
    """Dust emission in a box (None = the WRF domain). scheme: "wrf" (the WRF
    run's own dust emission), "filtered" or "hysplit" (see
    dispersion.dust_emissions); threshold_factor is HYSPLIT's P10F, scale
    multiplies the emitted mass."""
    box: Optional[Tuple[float, float, float, float]]
    hours: Sequence[int]
    particles_per_hour: int = 500
    height: float = 0.0
    height_top: Optional[float] = 10.0
    scheme: str = "hysplit"
    threshold_factor: float = 1.0
    scale: float = 1.0


def _merge_groups(a, b, apportion: bool):
    """Two particle sets as one, with their source groups joined: b's group
    indices are remapped onto the joined list, or everything is one group
    without apportionment (or past MAX_GROUPS)."""
    names = list(dict.fromkeys(list(a.groups) + list(b.groups)))
    if not apportion or ALL_SOURCES in names or len(names) > MAX_GROUPS:
        groups = [ALL_SOURCES]
        src_a, src_b = np.zeros_like(a.src), np.zeros_like(b.src)
    else:
        groups = names
        src_a = np.array([names.index(a.groups[i]) for i in range(len(a.groups))], dtype=a.src.dtype)[a.src]
        src_b = np.array([names.index(b.groups[i]) for i in range(len(b.groups))], dtype=b.src.dtype)[b.src]
    m = merge_particle_sets(a, b)
    m.src = np.ascontiguousarray(np.concatenate([src_a, src_b]))
    m.groups = groups
    return m


@dataclass
class DispersionRun:
    result: DispersionResult
    particles_df: pd.DataFrame
    trajectories: np.ndarray
    mass_fraction: np.ndarray
    grid: ConcentrationGrid
    notes: List[str] = field(default_factory=list)


def source_rates(sources) -> Dict[str, Dict[int, float]]:
    """Per-source emission rates from EmissionSource.mass_rate (a number is the
    first pollutant's rate; a dict maps pollutant index to rate)."""
    rates = {}
    for s in sources:
        if s.mass_rate is None:
            continue
        rates[s.name] = dict(s.mass_rate) if isinstance(s.mass_rate, dict) else {0: float(s.mass_rate)}
    return rates


def source_windows(sources) -> dict[str, float]:
    """Hours between releases for the sources that set their own (EmissionSource.window_hours)."""
    return {s.name: float(s.window_hours) for s in sources if s.window_hours}


def run_dispersion(
    calc,
    setup: DispersionSetup,
    grid: dict,
    *,
    schedule=None,
    emission_frequency: float = 1.0,
    dust: Optional[DustSource] = None,
    progress: Optional[Callable] = None,
    resuspension_particles: Optional[int] = None,
) -> DispersionRun:
    """Run dispersion on calc (a ParticleFlowCalculator) for the sources of
    ``schedule`` (an EmissionSchedule), ``dust``, or both together. grid holds
    ConcentrationGrid fields; a centre of None centres it on the releases."""
    setup.validate(dust=dust is not None)
    arrays = calc.met
    notes: List[str] = []
    resusp = setup.resuspension_factor > 0
    extra = [RESUSPENSION_GROUP] if resusp else []
    with_schedule = schedule is not None and bool(schedule.sources)
    if dust is not None:
        met = dispersion_met(arrays)
        try:
            ps, n_cells = dust_particle_set(arrays, met, setup, dust.box, dust.hours, dust.particles_per_hour,
                                            dust.height, dust.height_top, extra_groups=extra, scheme=dust.scheme,
                                            threshold_factor=dust.threshold_factor, scale=dust.scale)
        except ValueError as e:
            if not with_schedule:
                raise
            notes.append(f"Added dust: none ({e})")
            dust = None
    if dust is not None:
        label = DUST_SCHEMES[dust.scheme]
        extras = []
        if dust.scheme != "wrf" and dust.threshold_factor != 1.0:
            extras.append(f"threshold {DUST_USTAR_T * dust.threshold_factor:g} m/s")
        if dust.scale != 1.0:
            extras.append(f"scaled x{dust.scale:g}")
        notes.append(f"Dust ({label}{', ' + ', '.join(extras) if extras else ''}): {ps.emitted[0]:.4g} "
                     f"{setup.units} from {n_cells} emitting cell-hours")
        if dust.scheme != "wrf":
            wrf_g = wrf_dust_grams(arrays, met, dust.box, dust.hours)
            if wrf_g:
                wrf_units = wrf_g / GRAMS_PER_UNIT[setup.units]
                notes.append(f"The WRF run's own dust scheme emitted {wrf_units:.4g} {setup.units} in the same "
                             f"area and hours: a dust scale factor of {wrf_units / ps.emitted[0]:.3g} would match it")

    if with_schedule:
        df = schedule.generate_particles()
        rises = apply_plume_rise(df, arrays, schedule.sources)
        for name, rise in rises.items():
            notes.append(f"Plume rise at {name}: up to {rise:.0f} m")
        sp = assign_particles(df, setup, emission_frequency, source_rates(schedule.sources), extra_groups=extra,
                              source_window_hours=source_windows(schedule.sources))
        ps = sp if dust is None else _merge_groups(sp, ps, setup.apportion)
    dust_emitted = float(ps.emitted[0]) if dust is not None else 0.0
    if dust is not None and with_schedule:
        dust_emitted = float(ps.emitted[0] - sp.emitted[0])
    g = dict(grid)
    if g.get("center_lat") is None or g.get("center_lon") is None:
        g["center_lat"] = float(ps.df["lat"].mean())
        g["center_lon"] = float(ps.df["lon"].mean())
    cgrid = ConcentrationGrid(**g)
    conv = setup.conversion_array()
    nres = len(setup.bin_rows()) if resusp else 0
    rcg = gas_resistance_fields(arrays, setup)
    for i, p in enumerate(setup.pollutants):
        if p.gas_resistance:
            notes.append(f"{p.name}: Wesely surface resistance {np.percentile(rcg[i], 5):.0f}-"
                         f"{np.percentile(rcg[i], 95):.0f} s/m (5th-95th percentile over the domain and hours)")
    traj, mass_frac, conc, dep, res, lats, lons, tops, edges, grids = calc.calculate_dispersion(
        ps, conv, cgrid, nres=nres, progress=progress, rcg=rcg)
    lifted = None
    if resusp:
        group_index = {name: i for i, name in enumerate(ps.groups)}
        group_index.setdefault(RESUSPENSION_GROUP, 0)  # all sources in one group
        n_res = resuspension_particles or max(500, min(len(ps.df), 20000))
        rs, lifted = resuspension_set(res, setup, lats, lons, cgrid.spacing, edges, arrays, n_res,
                                      ps.groups, group_index)
        if rs is not None:
            traj2, mass2, conc, dep, _, _, _, _, _, _ = calc.calculate_dispersion(
                rs, conv, cgrid, nres=nres, progress=progress, grids=grids, rcg=rcg)
            traj = np.concatenate([traj, traj2])
            mass_frac = np.concatenate([mass_frac, mass2])
            ps = merge_particle_sets(ps, rs)
            notes.append(f"Resuspension: {len(rs.df)} particles lifted from the deposit")
        else:
            notes.append("Resuspension: nothing deposited to lift")
    result = finish(conc, dep, lats, lons, cgrid, tops, edges, mass_frac, setup, ps.groups, ps.emitted,
                    start_time=arrays.get("start_time", ""), resuspended=lifted,
                    dust_emitted=dust_emitted)
    df = ps.df.reset_index(drop=True)
    df["particle_id"] = np.arange(len(df))
    df["mass"] = ps.mass0.sum(axis=1)       # mass released on each particle (all pollutants), in setup.units
    return DispersionRun(result=result, particles_df=df, trajectories=traj, mass_fraction=mass_frac,
                         grid=cgrid, notes=notes)
