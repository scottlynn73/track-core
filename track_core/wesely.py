# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""Wesely (1989) surface resistance Rc for gases, as used by HYSPLIT's
resistance method for gaseous dry deposition (vd = 1 / (Ra + Rb + Rc)).

The tables are those of WRF-Chem (chem/module_dep_simple.F), which hold
Wesely's eleven surface types mapped to the 25 USGS land-use categories;
MODIS (MODIFIED_IGBP_MODIS_NOAH) categories are mapped to USGS as WRF-Chem
does. Rows are Wesely's seasons:
  1 midsummer with lush vegetation, 2 autumn with unharvested cropland,
  3 late autumn after frost, no snow, 4 winter with snow, subfreezing,
  5 transitional spring with partially green short annuals.

Reference: M. L. Wesely, Atmospheric Environment 23 (1989) 1293-1304.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

# Indexed [season - 1, USGS category - 1] (s/m; 1e10 = no uptake).
RI = np.array([
    [1e10, 60, 60, 60, 60, 70, 120, 120, 120, 120, 70, 130, 70, 130, 100, 1e10, 80, 100, 1e10, 80, 100, 100, 1e10, 1e10, 1e10],
    [1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 120, 1e10, 1e10, 70, 250, 500, 1e10, 1e10, 500, 1e10, 1e10, 500, 500, 1e10, 1e10, 1e10],
    [1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 120, 1e10, 1e10, 70, 250, 500, 1e10, 1e10, 500, 1e10, 1e10, 500, 500, 1e10, 1e10, 1e10],
    [1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 70, 400, 800, 1e10, 1e10, 800, 1e10, 1e10, 800, 800, 1e10, 1e10, 1e10],
    [1e10, 120, 120, 120, 120, 140, 240, 240, 240, 120, 140, 250, 70, 250, 190, 1e10, 160, 190, 1e10, 160, 190, 190, 1e10, 1e10, 1e10],
])
RLU = np.array([
    [1e10, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 1e10, 2500, 2000, 1e10, 2500, 2000, 2000, 1e10, 1e10, 1e10],
    [1e10, 9000, 9000, 9000, 9000, 9000, 9000, 9000, 9000, 2000, 9000, 9000, 2000, 4000, 8000, 1e10, 9000, 8000, 1e10, 9000, 8000, 8000, 1e10, 1e10, 1e10],
    [1e10, 9000, 9000, 9000, 9000, 9000, 9000, 9000, 9000, 2000, 9000, 9000, 2000, 4000, 8000, 1e10, 9000, 8000, 1e10, 9000, 8000, 8000, 1e10, 1e10, 1e10],
    [1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 1e10, 2000, 6000, 9000, 1e10, 9000, 9000, 1e10, 9000, 9000, 9000, 1e10, 1e10, 1e10],
    [1e10, 4000, 4000, 4000, 4000, 4000, 4000, 4000, 4000, 2000, 4000, 2000, 2000, 2000, 3000, 1e10, 4000, 3000, 1e10, 4000, 3000, 3000, 1e10, 1e10, 1e10],
])
RAC = np.array([
    [100, 200, 200, 200, 200, 2000, 100, 100, 100, 100, 2000, 2000, 2000, 2000, 2000, 0, 300, 2000, 0, 300, 2000, 2000, 0, 0, 0],
    [100, 150, 150, 150, 150, 1500, 100, 100, 100, 100, 1500, 2000, 2000, 2000, 1700, 0, 200, 1700, 0, 200, 1700, 1700, 0, 0, 0],
    [100, 10, 10, 10, 10, 1000, 100, 100, 100, 100, 1000, 2000, 2000, 2000, 1500, 0, 100, 1500, 0, 100, 1500, 1500, 0, 0, 0],
    [100, 10, 10, 10, 10, 1000, 10, 10, 10, 10, 1000, 2000, 2000, 2000, 1500, 0, 50, 1500, 0, 50, 1500, 1500, 0, 0, 0],
    [100, 50, 50, 50, 50, 1200, 80, 80, 80, 100, 1200, 2000, 2000, 2000, 1500, 0, 200, 1500, 0, 200, 1500, 1500, 0, 0, 0],
])
RGSS = np.array([
    [400, 150, 150, 150, 150, 500, 350, 350, 350, 350, 500, 500, 500, 500, 100, 1, 1, 100, 1000, 1, 100, 100, 1000, 100, 1000],
    [400, 200, 200, 200, 200, 500, 350, 350, 350, 350, 500, 500, 500, 500, 100, 1, 1, 100, 1000, 1, 100, 100, 1000, 100, 1000],
    [400, 150, 150, 150, 150, 500, 350, 350, 350, 350, 500, 500, 500, 500, 200, 1, 1, 200, 1000, 1, 200, 200, 1000, 100, 1000],
    [100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 500, 100, 100, 1, 100, 100, 1000, 100, 100, 100, 1000, 100, 1000],
    [500, 150, 150, 150, 150, 500, 350, 350, 350, 350, 500, 500, 500, 500, 200, 1, 1, 200, 1000, 1, 200, 200, 1000, 100, 1000],
])
RGSO = np.array([
    [300, 150, 150, 150, 150, 200, 200, 200, 200, 200, 200, 200, 200, 200, 300, 2000, 1000, 300, 400, 1000, 300, 300, 400, 3500, 400],
    [300, 150, 150, 150, 150, 200, 200, 200, 200, 200, 200, 200, 200, 200, 300, 2000, 800, 300, 400, 800, 300, 300, 400, 3500, 400],
    [300, 150, 150, 150, 150, 200, 200, 200, 200, 200, 200, 200, 200, 200, 300, 2000, 1000, 300, 400, 1000, 300, 300, 400, 3500, 400],
    [600, 3500, 3500, 3500, 3500, 3500, 3500, 3500, 3500, 3500, 3500, 3500, 200, 3500, 3500, 2000, 3500, 3500, 400, 3500, 3500, 3500, 400, 3500, 400],
    [300, 150, 150, 150, 150, 200, 200, 200, 200, 200, 200, 200, 200, 200, 300, 2000, 1000, 300, 400, 1000, 300, 300, 400, 3500, 400],
])
RCLS = np.array([
    [1e10, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 2000, 1e10, 2500, 2000, 1e10, 2500, 2000, 2000, 1e10, 1e10, 1e10],
    [1e10, 9000, 9000, 9000, 9000, 9000, 9000, 9000, 9000, 2000, 9000, 9000, 2000, 2000, 4000, 1e10, 9000, 4000, 1e10, 9000, 4000, 4000, 1e10, 1e10, 1e10],
    [1e10, 1e10, 1e10, 1e10, 1e10, 9000, 9000, 9000, 9000, 2000, 9000, 9000, 2000, 3000, 6000, 1e10, 9000, 6000, 1e10, 9000, 6000, 6000, 1e10, 1e10, 1e10],
    [1e10, 1e10, 1e10, 1e10, 1e10, 9000, 1e10, 1e10, 1e10, 1e10, 9000, 9000, 2000, 200, 400, 1e10, 9000, 400, 1e10, 9000, 400, 400, 1e10, 1e10, 1e10],
    [1e10, 4000, 4000, 4000, 4000, 4000, 4000, 4000, 4000, 2000, 4000, 2000, 2000, 2000, 3000, 1e10, 4000, 3000, 1e10, 4000, 3000, 3000, 1e10, 1e10, 1e10],
])
RCLO = np.array([
    [1e10, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1e10, 1000, 1000, 1e10, 1000, 1000, 1000, 1e10, 1e10, 1e10],
    [1e10, 400, 400, 400, 400, 400, 400, 400, 400, 1000, 400, 400, 1000, 1000, 600, 1e10, 400, 600, 1e10, 400, 600, 600, 1e10, 1e10, 1e10],
    [1e10, 1000, 1000, 1000, 1000, 400, 400, 400, 400, 1000, 400, 400, 1000, 1000, 600, 1e10, 800, 600, 1e10, 800, 600, 600, 1e10, 1e10, 1e10],
    [1e10, 1000, 1000, 1000, 1000, 400, 1000, 1000, 1000, 1000, 400, 400, 1000, 1500, 600, 1e10, 800, 600, 1e10, 800, 600, 600, 1e10, 1e10, 1e10],
    [1e10, 1000, 1000, 1000, 1000, 500, 500, 500, 500, 1000, 500, 1500, 1000, 1500, 700, 1e10, 600, 700, 1e10, 600, 700, 700, 1e10, 1e10, 1e10],
])

# MODIS (IGBP, MODIFIED_IGBP_MODIS_NOAH) categories 1-20 as USGS categories.
MODIS_TO_USGS = np.array([14, 13, 12, 11, 15, 8, 9, 10, 10, 7, 17, 4, 1, 5, 24, 19, 16, 21, 22, 23])
USGS_WATER = 16
USGS_NO_DATA = 25
TROPICS_LAT = 23.5      # nearer the equator than this it is always midsummer
SNOW_COVER_MIN = 0.5    # WRF SNOWC above this is winter with snow (season 4)
RH_WET = 0.95           # 2 m relative humidity at which surfaces are wet (dew)


def usgs_category(lu: np.ndarray, mminlu: str) -> np.ndarray:
    """WRF LU_INDEX as USGS categories 1-25 (25 = no data)."""
    lu = np.asarray(lu, dtype=np.int64)
    if "USGS" in mminlu.upper():
        cat = lu.copy()
    else:
        cat = np.full(lu.shape, USGS_NO_DATA, dtype=np.int64)
        ok = (lu >= 1) & (lu <= MODIS_TO_USGS.size)
        cat[ok] = MODIS_TO_USGS[lu[ok] - 1]
        cat[lu == 21] = USGS_WATER  # MODIS lakes
    cat[(cat < 1) | (cat > 25)] = USGS_NO_DATA
    return cat


def season_of(month: int, lat2d: np.ndarray, snow_cover=None) -> np.ndarray:
    """Wesely season per cell for a calendar month: Jun-Aug 1, Sep-Nov 2,
    Dec-Feb 3, Mar-May 5 in the northern hemisphere (six months on in the
    southern), 1 all year in the tropics, and 4 where the ground is snow
    covered."""
    by_month = {12: 3, 1: 3, 2: 3, 3: 5, 4: 5, 5: 5, 6: 1, 7: 1, 8: 1, 9: 2, 10: 2, 11: 2}
    north = by_month[int(month)]
    south = by_month[(int(month) + 5) % 12 + 1]
    season = np.where(lat2d >= 0.0, north, south)
    season = np.where(np.abs(lat2d) < TROPICS_LAT, 1, season)
    if snow_cover is not None:
        season = np.where(np.asarray(snow_cover) > SNOW_COVER_MIN, 4, season)
    return season.astype(np.int64)


def surface_resistance(cat, season, rad, t_k, hstar, f0, dratio, wet=False, rain=False) -> np.ndarray:
    """Rc (s/m) of a gas (WRF-Chem rc(), Wesely 1989 eqs. 2-9) for USGS
    category cat and season (arrays of the same shape), downward short-wave
    radiation rad (W/m2), surface temperature t_k (K), effective Henry's
    constant hstar (M/atm), reactivity f0 (0-1) and diffusivity ratio
    dratio = D(H2O) / D(gas); wet (dew) and rain mark wet surfaces."""
    i = np.asarray(cat) - 1
    s = np.asarray(season) - 1
    rad = np.asarray(rad, dtype=np.float64)
    tc = np.asarray(t_k, dtype=np.float64) - 273.15
    ri, rlu, rac = RI[s, i], RLU[s, i], RAC[s, i]
    rgss, rgso, rcls, rclo = RGSS[s, i], RGSO[s, i], RCLS[s, i], RCLO[s, i]
    z = 200.0 / (rad + 0.1)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        rs = np.where((tc > 0.0) & (tc < 40.0), ri * (1.0 + z * z) * (400.0 / (tc * (40.0 - tc))), 9999.0)
        rs = np.where(ri >= 1e10, 1e10, rs)  # no stomata
        rdc = 100.0 * (1.0 + 1000.0 / (rad + 10.0))
        resice = 1000.0 * np.exp(np.minimum(-(tc + 4.0), 500.0))
        rmx = 1.0 / (hstar / 3000.0 + 100.0 * f0)
        rsmx = rs * dratio + rmx
        rclx = 1.0 / (1e-5 * hstar / rcls + f0 / rclo) + resice
        rgsx = 1.0 / (1e-5 * hstar / rgss + f0 / rgso) + resice
        rlux = rlu / (1e-5 * hstar + f0) + resice
        rluo1 = 1.0 / (1.0 / 3000.0 + 3.0 / rlu)
        rluo2 = 1.0 / (1.0 / 1000.0 + 3.0 / rlu)
        rlux = np.where(wet, 1.0 / (1.0 / (3.0 * rlu) + 1e-7 * hstar + f0 / rluo1), rlux)
        rlux = np.where(rain, 1.0 / (1.0 / (3.0 * rlu) + 1e-7 * hstar + f0 / rluo2), rlux)
        rc = 1.0 / (1.0 / rsmx + 1.0 / rlux + 1.0 / (rdc + rclx) + 1.0 / (rac + rgsx))
    return np.maximum(rc, 1.0)


def resistance_fields(met: dict, lat2d: np.ndarray, months: Sequence[int], gases) -> np.ndarray:
    """Rc (s/m) per (gas, time, y, x) for gases [(hstar, f0, dratio)] from the
    dispersion meteorology (land use, short-wave radiation, 2 m temperature
    and humidity, snow cover, rain)."""
    if met.get("lu") is None:
        raise ValueError("The WRF file has no land use (LU_INDEX): resistance dry deposition of gases needs it.")
    cat = usgs_category(met["lu"], met.get("mminlu", ""))
    nt = met["t2"].shape[0]
    ny, nx = cat.shape
    out = np.empty((len(gases), nt, ny, nx))
    swdown = met.get("swdown")
    rh2 = met.get("rh2")
    snowc = met.get("snowc")
    for t in range(nt):
        season = season_of(months[t], lat2d, None if snowc is None else snowc[t])
        rad = 0.0 if swdown is None else swdown[t]
        wet = False if rh2 is None else rh2[t] >= RH_WET
        rain = met["precip"][t] > 0.0
        for g, (hstar, f0, dratio) in enumerate(gases):
            out[g, t] = surface_resistance(cat, season, rad, met["t2"][t], hstar, f0, dratio, wet, rain)
    return out
