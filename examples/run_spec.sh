#!/usr/bin/env bash
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

# Run a spec from the shell: check it, run it, print the summary.
#   examples/run_spec.sh SPEC.json OUT_DIR [WRF_FILE]
# WRF_FILE, if given, replaces the spec's wrf_files (handy with examples/point_source.json).
set -euo pipefail
spec=$1 out=$2
if [ $# -ge 3 ]; then
  tmp=$(mktemp)
  python -c 'import json,sys; s=json.load(open(sys.argv[1])); s["wrf_files"]=[sys.argv[2]]; json.dump(s,open(sys.argv[3],"w"))' "$spec" "$3" "$tmp"
  spec=$tmp
fi
track-core check "$spec"                       # exit code 2 and a message if the spec is wrong
mkdir -p "$out"
track-core run "$spec" --out "$out" --quiet > "$out/result.stdout.json" 2> "$out/run.log"
python -c 'import json,sys; r=json.load(open(sys.argv[1])); print(r["summary"]); print("netCDF:", r["files"].get("netcdf"))' "$out/result.json"
