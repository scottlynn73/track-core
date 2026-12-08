# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""The open-source boundary: the engine depends only on itself, the standard library and its declared
dependencies, so it can be published on its own. Every engine source file carries the AGPL-3.0 header."""

from __future__ import annotations

import ast
import sys
from pathlib import Path

PKG = Path(__file__).resolve().parents[1]
SOURCES = sorted(PKG.rglob("*.py"))

# Third-party packages the engine may import: its pyproject dependencies (by import name).
ALLOWED = {"track_core", "numpy", "pandas", "numba", "netCDF4", "scipy", "xarray"}
# Tests may also use the test runner.
ALLOWED_IN_TESTS = ALLOWED | {"pytest"}


def _top_imports(path: Path) -> set[str]:
    tree = ast.parse(path.read_text(), filename=str(path))
    names: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            names.update(a.name.split(".")[0] for a in node.names)
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            names.add(node.module.split(".")[0])
    return names


def test_engine_imports_stay_inside_the_open_boundary():
    bad = []
    for f in SOURCES:
        allowed = ALLOWED_IN_TESTS if "tests" in f.relative_to(PKG).parts else ALLOWED
        local = {p.stem for p in f.parent.glob("*.py")}   # sibling modules in the same folder
        for name in _top_imports(f):
            if name in sys.stdlib_module_names or name in allowed or name in local:
                continue
            bad.append(f"{f.relative_to(PKG)}: {name}")
    assert not bad, "engine imports outside its declared dependencies:\n" + "\n".join(bad)


def test_every_engine_source_file_carries_the_mpl_header():
    missing = [str(f.relative_to(PKG)) for f in SOURCES
               if "SPDX-License-Identifier: AGPL-3.0-only" not in "".join(f.read_text().splitlines(True)[:3])]
    assert not missing, "missing AGPL-3.0 header:\n" + "\n".join(missing)


def test_the_licence_ships_with_the_package():
    assert (PKG / "LICENSE").read_text().lstrip().startswith("GNU AFFERO GENERAL PUBLIC LICENSE")
