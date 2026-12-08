# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""Where did the air come from? Products of an ensemble of back trajectories.

For each receptor (a source in the run, here the arrival point), the
ensemble's members (back trajectories with turbulence, each arriving at the
receptor at its release time) give:

* origin probability: for each hour before arrival, the share of members in
  each grid cell at that time;
* path probability: the share of members that passed through each cell at
  any time before arrival;
* the share of members outside the WRF domain at each hour (air that entered
  the domain later than that);
* the central path: the members' median position and height at each hour
  before arrival, with the 10-90 % height range;
* the members' own tracks (up to max_tracks of them), from arrival backward;
* the footprint: the hours members spent below the boundary-layer top over
  each cell before arrival (mean per member), where surface emissions
  would be mixed into the air.

A run writes them to <name>_<id>_origin.json (write_json) for any viewer to draw."""

from __future__ import annotations

import json
import math
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd


def _grid(lat: np.ndarray, lon: np.ndarray, spacing: float, margin: float = 0.5):
    ok = np.isfinite(lat) & np.isfinite(lon)
    la0, la1 = np.floor((lat[ok].min() - margin) / spacing) * spacing, np.ceil((lat[ok].max() + margin) / spacing) * spacing
    lo0, lo1 = np.floor((lon[ok].min() - margin) / spacing) * spacing, np.ceil((lon[ok].max() + margin) / spacing) * spacing
    ny = int(round((la1 - la0) / spacing)) + 1
    nx = int(round((lo1 - lo0) / spacing)) + 1
    return float(la0), float(lo0), ny, nx


def _footprint(tr: np.ndarray, arr: np.ndarray, t: np.ndarray, below: np.ndarray, la0: float, lo0: float,
               ny: int, nx: int, spacing: float):
    """Hours below the boundary-layer top per cell, as a mean per member: each
    output step before arrival with the member below the top counts the
    output interval in its cell."""
    dt = float(np.median(np.diff(t))) if len(t) > 1 else 1.0
    hours = np.zeros(ny * nx)
    for m in range(len(tr)):
        ok = np.isfinite(tr[m, :, 0]) & (t < arr[m] - 1e-9) & below[m]
        if not ok.any():
            continue
        j = np.clip(np.rint((tr[m, ok, 0] - la0) / spacing).astype(int), 0, ny - 1)
        i = np.clip(np.rint((tr[m, ok, 1] - lo0) / spacing).astype(int), 0, nx - 1)
        np.add.at(hours, j * nx + i, dt)
    hours /= max(len(tr), 1)
    fc = np.flatnonzero(hours > 0)
    return fc.tolist(), [round(float(x), 4) for x in hours[fc]], round(float(hours.sum()), 3)


def _ages_and_path(tr: np.ndarray, arr: np.ndarray, t: np.ndarray, la0: float, lo0: float, ny: int, nx: int,
                   spacing: float):
    """Origin probability per hour before arrival, and path probability, for
    the members tr (n, nt, 3) arriving at times arr."""
    ages = []
    max_age = int(round(np.max(arr) - t[0]))
    for a in range(max_age + 1):
        tt = arr - a                                   # time each member is a hours before its arrival
        in_run = tt >= t[0] - 1e-6
        if not in_run.any():
            break
        # nearest output time (members arriving between whole hours use the closest one)
        k = np.rint(np.interp(tt, t, np.arange(len(t)))).astype(int)
        pos = tr[np.flatnonzero(in_run), k[in_run]]
        inside = np.isfinite(pos[:, 0])
        p = pos[inside]
        j = np.clip(np.rint((p[:, 0] - la0) / spacing).astype(int), 0, ny - 1)
        i = np.clip(np.rint((p[:, 1] - lo0) / spacing).astype(int), 0, nx - 1)
        cells, counts = np.unique(j * nx + i, return_counts=True)
        q = np.percentile(p[:, 2], [10, 50, 90]) if len(p) else [np.nan] * 3
        ages.append(dict(age=a, members=int(in_run.sum()), outside=int((~inside).sum()),
                         cells=cells.tolist(), counts=counts.tolist(),
                         lat=float(np.median(p[:, 0])) if len(p) else None,
                         lon=float(np.median(p[:, 1])) if len(p) else None,
                         z10=float(q[0]) if len(p) else None, z50=float(q[1]) if len(p) else None,
                         z90=float(q[2]) if len(p) else None))
    # path probability: members that visited each cell at any time before arrival
    visited = np.zeros((ny, nx), dtype=np.int32)
    for m in range(len(tr)):
        ok = np.isfinite(tr[m, :, 0]) & (t <= arr[m] + 1e-9)
        if not ok.any():
            continue
        j = np.clip(np.rint((tr[m, ok, 0] - la0) / spacing).astype(int), 0, ny - 1)
        i = np.clip(np.rint((tr[m, ok, 1] - lo0) / spacing).astype(int), 0, nx - 1)
        visited.ravel()[np.unique(j * nx + i)] += 1
    pc = np.flatnonzero(visited)
    return ages, pc.tolist(), visited.ravel()[pc].tolist()


def ensemble_products(trajectories: np.ndarray, t_span: Sequence[float], particles_df: pd.DataFrame,
                      spacing: float = 0.1, deterministic: Optional[Dict] = None,
                      max_tracks: int = 300, below_bl: Optional[np.ndarray] = None) -> List[dict]:
    """One dict per receptor (particles_df source_name, in order of first
    appearance) and arrival hour (latest first): the arrival groups are never
    mixed. trajectories: (n, nt, 3) lat, lon, height in t_span order, NaN
    outside the domain; each member arrives at its emission_time.
    deterministic maps (receptor name, arrival hour), or a receptor name, to
    the turbulence-free back trajectory (nt, 3), drawn as the mean-wind path.
    below_bl (n, nt) marks members below the boundary-layer top, for the footprint."""
    t = np.asarray(t_span, dtype=float)
    names = list(dict.fromkeys(particles_df["source_name"]))
    out = []
    lat_all, lon_all = trajectories[..., 0], trajectories[..., 1]
    deterministic = deterministic or {}
    for name in names:
        idx_all = np.flatnonzero(particles_df["source_name"].to_numpy() == name)
        arr_all = particles_df["emission_time"].to_numpy(dtype=float)[idx_all]
        la0, lo0, ny, nx = _grid(lat_all[idx_all].ravel(), lon_all[idx_all].ravel(), spacing)
        hours = np.rint(arr_all).astype(int)
        for h in sorted(set(hours.tolist()), reverse=True):
            idx = idx_all[hours == h]
            arr = arr_all[hours == h]
            tr = trajectories[idx]
            n = len(idx)
            ages, path_cells, path_counts = _ages_and_path(tr, arr, t, la0, lo0, ny, nx, spacing)
            foot = None
            if below_bl is not None:
                fc, fh, ftot = _footprint(tr, arr, t, below_bl[idx], la0, lo0, ny, nx, spacing)
                foot = dict(cells=fc, hours=fh, total=ftot)
            # member tracks, arrival first: [lat, lon] per output time back from arrival, None outside the domain
            pick = np.arange(n) if n <= max_tracks else np.sort(np.random.default_rng(0).choice(n, max_tracks, replace=False))
            tracks = []
            for m in pick:
                back = np.flatnonzero(t <= arr[m] + 1e-9)[::-1]
                tracks.append([[round(float(tr[m, k, 0]), 3), round(float(tr[m, k, 1]), 3)]
                               if np.isfinite(tr[m, k, 0]) else None for k in back])
            rec = particles_df.iloc[idx[0]]
            det = None
            d = deterministic.get((name, h), deterministic.get(name))
            if d is not None:
                det = [[float(x[0]), float(x[1]), float(x[2])] if np.isfinite(x[0]) else None for x in d]
            out.append(dict(name=str(name), arrival=int(h), lat=float(rec["lat"]), lon=float(rec["lon"]),
                            height=float(rec["height"]), members=n,
                            arrival_first=float(arr.min()), arrival_last=float(arr.max()),
                            lat0=la0, lon0=lo0, ny=ny, nx=nx, spacing=float(spacing),
                            ages=ages, path_cells=path_cells, path_counts=path_counts,
                            deterministic=det, t_span=t.tolist(), tracks=tracks, footprint=foot))
    return out


def summary_lines(products: List[dict], hours: Sequence[int] = (6, 12, 24)) -> List[str]:
    """Short text for the run summary: where most members were N h before
    arrival, for each of hours that the run reaches and for the furthest hour back."""
    lines = []
    for p in products:
        parts = []
        last = len(p["ages"]) - 1
        for h in sorted({x for x in hours if x < last} | {last}):
            if h >= len(p["ages"]):
                continue
            a = p["ages"][h]
            if not a["counts"]:
                parts.append(f"{h} h before: all {a['members']} members outside the domain")
                continue
            best = int(np.argmax(a["counts"]))
            c = a["cells"][best]
            la = p["lat0"] + (c // p["nx"]) * p["spacing"]
            lo = p["lon0"] + (c % p["nx"]) * p["spacing"]
            share = 100.0 * a["counts"][best] / a["members"]
            out = 100.0 * a["outside"] / a["members"]
            parts.append(f"{h} h before: median {a['lat']:.2f}, {a['lon']:.2f} at {a['z50']:.0f} m; most likely cell "
                         f"{la:.2f}, {lo:.2f} ({share:.0f} %)" + (f"; {out:.0f} % outside the domain" if out >= 1 else ""))
        lines.append(f"{p['name']}, arriving at hour {p.get('arrival', round(p['arrival_last']))} "
                     f"({p['members']} back trajectories): " + "; ".join(parts)
                     + (f"; {p['footprint']['total']:.1f} h below the boundary layer on average"
                        if p.get("footprint") else ""))
    return lines


def write_json(products: List[dict], path: str, start_time: str = "") -> str:
    """The products as JSON, {"start": first WRF time, "products": [...]}, NaN written as null."""
    with open(path, "w", encoding="utf-8") as f:
        json.dump(_finite(dict(start=start_time, products=products)), f, separators=(",", ":"), allow_nan=False,
                  default=lambda v: None)
    return path


def _finite(v):
    if isinstance(v, float):
        return v if math.isfinite(v) else None
    if isinstance(v, dict):
        return {k: _finite(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_finite(x) for x in v]
    return v
