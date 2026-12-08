# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""Shared set-up for the WRF regression tests (tests/test_wrf.py) and for
making their reference results (tests/make_reference.py). Works with the
current code and with the version the references were made from."""

from __future__ import annotations

import os

import numba
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
# The WRF test files (not in the repository): TRACK_CORE_TEST_WRF_DIR, else data/inputs/wrf in the repository that holds this package.
# Tests that need them are skipped when they are absent.
WRF_DIR = os.environ.get("TRACK_CORE_TEST_WRF_DIR", os.path.join(ROOT, "data", "inputs", "wrf"))
WRF_FILE = os.path.join(WRF_DIR, "wrfout_d01_2026-02-19_00_00_00.nc")
WRF_PAIR = [os.path.join(WRF_DIR, "wrfout_d01_2026-03-26_00_00_00.nc"),
            os.path.join(WRF_DIR, "wrfout_d01_2026-03-27_00_00_00.nc")]
# The reference: made with the final physics configuration
# (the switches in trajectory_utils.py), made by make_reference.py on 19 Oct 2026
REFERENCE = os.path.join(HERE, "data", "reference_track.npz")
HOURS = 24
SEED = 20260930


@numba.njit(parallel=True)
def _seed_parallel(s):
    for _ in numba.prange(1):
        np.random.seed(s)


@numba.njit
def _seed_serial(s):
    np.random.seed(s)


def seed():
    """Repeatable turbulence: one thread, seeded."""
    numba.set_num_threads(1)
    _seed_parallel(SEED)
    _seed_serial(SEED)


def schedule():
    from track_core.particle_emission import EmissionSchedule, EmissionSource
    s = EmissionSchedule()
    s.add_source(EmissionSource(lat=29.5, lon=48.0, height=10.0, name="Kuwait", emission_rate=20,
                                emission_times=[float(t) for t in range(6)]))
    s.add_source(EmissionSource(lat=27.0, lon=50.5, height=150.0, name="Gulf", emission_rate=20,
                                emission_times=[float(t) for t in range(6)]))
    return s


GRID = dict(center_lat=28.5, center_lon=49.5, spacing=0.1, span_lat=8.0, span_lon=8.0,
            level_tops=[100.0, 1000.0], average_hours=1.0)


def pollutant_specs():
    """(name, kwargs) of the reference pollutants (one per run)."""
    return [
        ("gas", dict(name="G", units="kg", emission_rate=2.0, dry_method=1, dry_velocity=0.005, henry=1e2)),
        ("pm", dict(name="PM", units="kg", emission_rate=1.0, bins=[(2.5, 30.0), (10.0, 70.0)], density=2.5,
                    dry_method=3, in_cloud=8e-5, below_cloud=8e-5)),
    ]
