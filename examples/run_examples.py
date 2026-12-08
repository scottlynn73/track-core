# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""Check and run the example specs in examples/specs/ on your own WRF files.

    python examples/run_examples.py WRF_DIR [OUT_DIR] [NAME_FILTER]

The specs name their WRF files without a folder (wrfout_d01_2026-02-19_00_00_00.nc and so on); this script
looks for files of those names in WRF_DIR. To use other WRF files, edit wrf_files, hours and the coordinates
in a copy of a spec. Each spec runs into its own folder under OUT_DIR (default examples_out/), and the script
prints each run's summary and the files it wrote.
"""

import json
import os
import sys
import time
from pathlib import Path

from track_core import api

SPECS = Path(__file__).parent / "specs"


def main(wrf_dir: str, out_dir: str = "examples_out", name_filter: str = "") -> int:
    failed = 0
    for path in sorted(SPECS.glob("*.json")):
        if name_filter not in path.name:
            continue
        spec = json.loads(path.read_text())
        spec["wrf_files"] = [os.path.join(wrf_dir, os.path.basename(f)) for f in spec["wrf_files"]]
        print(f"== {path.name}", flush=True)
        t0 = time.time()
        try:
            api.validate(api.RunSpec.from_dict(spec))
            result = api.run(spec, os.path.join(out_dir, path.stem))
        except Exception as e:  # report and go on to the next spec
            failed += 1
            print(f"   FAILED: {type(e).__name__}: {e}")
            continue
        print(f"   {len(result.particles)} particles, {time.time() - t0:.0f} s")
        for line in result.summary.splitlines():
            print(f"   {line}")
        for kind, f in result.files.items():
            print(f"   {kind:17s} {f}")
    return 1 if failed else 0


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:4]))
