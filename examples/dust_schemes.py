# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""The same dust run under each dust scheme, and two threshold factors for the HYSPLIT schemes.

    python examples/dust_schemes.py WRF_FILE [OUT_DIR]

Starts from examples/specs/07_dust_whole_domain.json, shortened to 12 hours. Prints the dust each variant
emitted and its highest 3-hour average at the first receptor. The wrf scheme takes the WRF run's own dust
emission (TOT_EDUST); filtered and hysplit compute it from the friction velocity, and their threshold_factor
(HYSPLIT's P10F) raises or lowers the wind needed to lift dust.
"""

import json
import sys
from pathlib import Path

from track_core import api

VARIANTS = [
    {"scheme": "wrf"},
    {"scheme": "filtered", "threshold_factor": 1.0},
    {"scheme": "filtered", "threshold_factor": 1.5},
    {"scheme": "hysplit", "threshold_factor": 1.0},
    {"scheme": "hysplit", "threshold_factor": 1.5},
]


def main(wrf_file: str, out_dir: str = "dust_out") -> None:
    base = json.loads((Path(__file__).parent / "specs" / "07_dust_whole_domain.json").read_text())
    base["wrf_files"] = [wrf_file]
    base["hours"] = 12
    base["dust"].update(end_hour=8, particles_per_hour=1000)
    for v in VARIANTS:
        spec = json.loads(json.dumps(base))
        spec["dust"].update(v)
        spec["name"] = "dust_" + "_".join(str(x) for x in v.values()).replace(".", "p")
        r = api.run(spec, str(Path(out_dir) / spec["name"]))
        table = r.receptor_table
        col = next(c for c in table.columns if c.startswith("max period average"))
        peak = table.iloc[0][col]
        print(f"{v['scheme']:8s} threshold x{v.get('threshold_factor', 1.0):<4g} "
              f"emitted {r.dispersion.emitted_mass:10.4g} {r.dispersion.units}; "
              f"{table.iloc[0]['receptor']}: highest 3-hour average {peak:.3g} µg/m³")
        for note in r.notes:
            print(f"         {note}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(*sys.argv[1:3])
