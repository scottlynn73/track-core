# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""Read the grid statistics of a Dispersion run, or the origin products of a backward run, from result.json.

    python examples/read_statistics_and_origin.py OUT_DIR/result.json

Dispersion run (*_statistics.nc): for each pollutant, the cell with the highest rolling average in the lowest
layer, the most exceedances of the aq limit, and the most deposition over the run.
Backward run (*_origin.json): for each receptor and arrival hour, the most likely origin cell 6, 12 and 24 hours
before arrival, and the share of the ensemble that came from outside the WRF domain.
"""

import json
import sys

import numpy as np
import xarray as xr


def statistics(path: str, pollutants: list) -> None:
    with xr.open_dataset(path) as ds:
        print(f"Window {ds.attrs['window_hours']:g} h"
              + ("" if ds.attrs["window_complete"] else " (longer than the run: no complete window)"))
        for name in pollutants:
            pre = "" if len(pollutants) == 1 else f"{name}_"
            roll = ds[pre + "max_rolling"].isel(level=0)
            j, i = np.unravel_index(int(np.nanargmax(roll.values)), roll.shape)
            print(f"{name}: highest rolling average {float(roll[j, i]):.3g} {roll.attrs['units']} "
                  f"at {float(ds.lat[j]):.2f} N {float(ds.lon[i]):.2f} E")
            if pre + "exceedances" in ds:
                ex = ds[pre + "exceedances"].isel(level=0)
                print(f"   up to {int(ex.max())} averages above {ds.attrs['limit']:g}, "
                      f"in {int((ex > 0).sum())} cells")
            dep = ds[pre + "dry_deposition_total"] + ds[pre + "wet_deposition_total"]
            print(f"   most deposition {float(dep.max()):.3g} {dep.attrs.get('units', ds[pre + 'dry_deposition_total'].attrs['units'])}")


def origin(path: str) -> None:
    with open(path) as f:
        data = json.load(f)
    print(f"Run starts {data['start']}")
    for p in data["products"]:
        print(f"{p['name']}, arriving at hour {p['arrival']} ({p['members']} members):")
        for age in (6, 12, 24):
            if age >= len(p["ages"]):
                continue
            a = p["ages"][age]
            if not a["counts"]:
                print(f"   {age:2d} h before: every member outside the domain")
                continue
            best = int(np.argmax(a["counts"]))
            c = a["cells"][best]
            lat = p["lat0"] + (c // p["nx"]) * p["spacing"]
            lon = p["lon0"] + (c % p["nx"]) * p["spacing"]
            print(f"   {age:2d} h before: most likely cell {lat:.2f} N {lon:.2f} E "
                  f"({100 * a['counts'][best] / a['members']:.0f} % of members), "
                  f"median height {a['z50']:.0f} m, {100 * a['outside'] / a['members']:.0f} % outside the domain")


def main(result_json: str) -> None:
    with open(result_json) as f:
        result = json.load(f)
    files = result["files"]
    if "statistics" in files:
        statistics(files["statistics"], result["dispersion"]["pollutants"])
    elif "origin" in files:
        origin(files["origin"])
    else:
        sys.exit("This run has neither grid statistics (a Dispersion run) nor origin products "
                 "(a backward run with turbulence).")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
