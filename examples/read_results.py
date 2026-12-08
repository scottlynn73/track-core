# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""Read a finished run from its result.json: where and when the ground-level concentration peaked.

    python examples/read_results.py OUT_DIR/result.json
"""

import json
import sys

import numpy as np
import xarray as xr

# mass unit -> factor to µg/m³
TO_UG = {"g": 1e6, "kg": 1e9, "t": 1e12}


def main(result_json: str) -> None:
    result = json.load(open(result_json))
    disp = result.get("dispersion")
    if not disp:
        sys.exit("This run has no dispersion grids (a trajectory run).")
    f = TO_UG.get(disp["units"], 1.0)
    with xr.open_dataset(result["files"]["netcdf"]) as ds:
        for name in disp["pollutants"]:
            var = "concentration" if len(disp["pollutants"]) == 1 else f"{name}_concentration"
            ground = ds[var].isel(level=0) * f                      # lowest layer, µg/m³
            t, j, i = np.unravel_index(int(np.nanargmax(ground.data)), ground.shape)
            print(f"{name}: released {disp['emitted'][name]:g} {disp['units']}; highest ground-level average "
                  f"{float(ground[t, j, i]):.3g} µg/m³ at {float(ds.lat[j]):.3f} N {float(ds.lon[i]):.3f} E, "
                  f"period ending {str(ds.time.values[t])[:16]}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
