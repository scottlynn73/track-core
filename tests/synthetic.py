# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""Synthetic WRF-like meteorology for tests: a regular lat/lon grid, flat
terrain, uniform wind and boundary layer, so results can be checked exactly."""

from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from track_core.particle_flow_calculator import ParticleFlowCalculator  # noqa: E402
from track_core.trajectory_utils import boundary_layer_fields  # noqa: E402

# Level interfaces (m above ground) of the synthetic model.
LEVELS = np.array([0, 40, 100, 200, 350, 550, 800, 1100, 1500, 2000, 2700, 3500, 4500, 6000, 8000, 10000.0])


def met(nt=13, ny=61, nx=61, lat0=24.0, lon0=50.0, d=0.1, u=5.0, v=0.0, pblh=1000.0, ust=0.3, hfx=0.0,
        precip_mm_h=0.0, cloud=(-1.0, -1.0), z0=0.1, lu=None, ust_field=None,
        swdown=0.0, rh2=0.5, snowc=0.0, t2=290.0):
    """WRF array dict like particle_flow_calculator.load_wrf_arrays, with the
    dispersion meteorology already attached (arrays['disp_met'])."""
    lat1 = lat0 + d * np.arange(ny)
    lon1 = lon0 + d * np.arange(nx)
    lon2d, lat2d = np.meshgrid(lon1, lat1)
    nz = len(LEVELS) - 1
    z3d = np.broadcast_to(LEVELS[None, :, None, None], (nt, nz + 1, ny, nx)).astype(np.float32).copy()
    uu = np.full((nt, nz, ny, nx + 1), u, dtype=np.float32)
    vv = np.full((nt, nz, ny + 1, nx), v, dtype=np.float32)
    ww = np.zeros((nt, nz + 1, ny, nx), dtype=np.float32)
    zm = 0.5 * (LEVELS[:-1] + LEVELS[1:])
    theta = np.broadcast_to((300.0 + 0.003 * zm)[None, :, None, None], (nt, nz, ny, nx)).astype(np.float32).copy()
    pbl = np.full((nt, ny, nx), float(pblh))
    us = np.full((nt, ny, nx), float(ust)) if ust_field is None else np.asarray(ust_field, dtype=float)
    ust_, wstar, linv = boundary_layer_fields(pbl, us, np.full((nt, ny, nx), float(hfx)),
                                              np.full((nt, ny, nx), 290.0), np.full((nt, ny, nx), 101325.0))
    dx = d * np.pi / 180.0 * 6371000.0  # metres per grid step (north-south)
    arrays = {
        "lat2d": lat2d, "lon2d": lon2d, "HGT": np.zeros((ny, nx)),
        "z3d": z3d, "u": uu, "v": vv, "w": ww, "theta": theta,
        "pblh": pbl, "ust": ust_, "wstar": wstar, "linv": linv,
        "cosa": np.ones((1, ny, nx)), "sina": np.zeros((1, ny, nx)), "mapfac": np.ones((1, ny, nx)),
        "dx": dx, "files": [], "file_slices": [], "times": [f"2026-01-01_{h:02d}:00:00" for h in range(nt)],
        "start_time": "2026-01-01_00:00:00",
    }
    precip = np.full((nt, ny, nx), precip_mm_h / 1000.0 / 3600.0)
    arrays["disp_met"] = {
        "precip": precip,
        "cbase": np.full((nt, ny, nx), float(cloud[0])),
        "ctop": np.full((nt, ny, nx), float(cloud[1])),
        "t2": np.full((nt, ny, nx), float(t2)),
        "swdown": np.full((nt, ny, nx), float(swdown)),
        "rh2": np.full((nt, ny, nx), float(rh2)),
        "snowc": np.full((nt, ny, nx), float(snowc)),
        "z0": np.full((nt, ny, nx), float(z0)),
        "lu": lu if lu is not None else np.full((ny, nx), 16, dtype=np.int32),
        "mminlu": "MODIFIED_IGBP_MODIS_NOAH",
    }
    for k, a in list(arrays.items()):
        if isinstance(a, np.ndarray):
            arrays[k] = np.ascontiguousarray(a)
    return arrays


def calculator(arrays, hours=None, turb=0.0, dt_minutes=10):
    """A ParticleFlowCalculator on synthetic arrays (no WRF file)."""
    nt = arrays["u"].shape[0]
    hours = nt if hours is None else hours
    calc = ParticleFlowCalculator.__new__(ParticleFlowCalculator)
    calc.wrf_file = "synthetic"
    calc.t_span = np.arange(hours, dtype=float)
    calc.noise_scale = float(turb)
    calc.dt_minutes = dt_minutes
    calc.met = arrays
    calc.lat2d = arrays["lat2d"]
    calc.lon2d = arrays["lon2d"]
    return calc
