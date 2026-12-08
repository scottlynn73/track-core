# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""A parameter sweep: one stack at several heights, and the highest hourly average at each receptor.

    python examples/sweep_stack_height.py WRF_FILE [OUT_DIR]

Each run gets its own output folder. The specs are built in code from examples/point_source.json.
"""

import json
import sys
from pathlib import Path

import pandas as pd

from track_core import api

HEIGHTS_M = [20, 60, 120]


def main(wrf_file: str, out_dir: str = "sweep_out") -> pd.DataFrame:
    base = json.loads((Path(__file__).parent / "point_source.json").read_text())
    base["wrf_files"] = [wrf_file]
    rows = []
    for h in HEIGHTS_M:
        spec = json.loads(json.dumps(base))           # a fresh copy per run
        spec["name"] = f"stack_{h}m"
        spec["sources"][0]["height_m"] = h
        result = api.run(spec, str(Path(out_dir) / spec["name"]))
        table = result.receptor_table                 # one row per receptor and pollutant
        col = next(c for c in table.columns if c.startswith("max period average"))
        for _, r in table.iterrows():
            rows.append({"height_m": h, "receptor": r["receptor"], "pollutant": r["pollutant"], col: r[col]})
        print(f"{h} m: done, {result.dispersion.emitted_mass:g} {result.dispersion.units} released", file=sys.stderr)
    df = pd.DataFrame(rows).pivot_table(index="receptor", columns="height_m", values=col)
    print(f"Highest hourly average by stack height ({col.split('(')[-1].rstrip(')')}):")
    print(df.to_string())
    return df


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(*sys.argv[1:3])
