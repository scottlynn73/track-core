# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""The example specs: between them they use every field of the run spec, each one reads as a RunSpec, and on
the WRF test files each one passes the checks a run makes."""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest
import wrf_cases as W

from track_core import api

SPECS = sorted((Path(__file__).resolve().parents[1] / "examples" / "specs").glob("*.json"))


def _schema_fields(node: dict, defs: dict, prefix: str = ""):
    if "$ref" in node:
        node = defs[node["$ref"].split("/")[-1]]
    for key in ("anyOf", "oneOf"):
        if key in node:
            for option in node[key]:
                if option.get("type") != "null":
                    yield from _schema_fields(option, defs, prefix)
            return
    if node.get("type") == "object" and "properties" in node:
        for name, sub in node["properties"].items():
            yield prefix + name
            yield from _schema_fields(sub, defs, prefix + name + ".")
    elif node.get("type") == "array" and isinstance(node.get("items"), dict):
        yield from _schema_fields(node["items"], defs, prefix + "[].")


def _used_fields(value, prefix: str = ""):
    if isinstance(value, dict):
        for name, sub in value.items():
            yield prefix + name
            yield from _used_fields(sub, prefix + name + ".")
    elif isinstance(value, list):
        for item in value:
            if isinstance(item, dict):
                yield from _used_fields(item, prefix + "[].")


def _load(path: Path) -> dict:
    return json.loads(path.read_text())


def test_there_are_example_specs():
    assert len(SPECS) >= 18


def test_the_examples_use_every_field_of_the_spec():
    defs = api.SCHEMA.get("$defs", {})
    need = set(_schema_fields(api.SCHEMA, defs))
    have = set()
    for path in SPECS:
        have |= set(_used_fields(_load(path)))
    assert not need - have, f"fields no example uses: {sorted(need - have)}"


@pytest.mark.parametrize("path", SPECS, ids=lambda p: p.name)
def test_each_example_reads_as_a_run_spec(path):
    spec = api.RunSpec.from_dict(_load(path))
    assert spec.name


@pytest.mark.parametrize("path", SPECS, ids=lambda p: p.name)
def test_each_example_passes_the_checks_on_the_test_files(path):
    data = _load(path)
    files = [os.path.join(W.WRF_DIR, os.path.basename(f)) for f in data["wrf_files"]]
    if not all(os.path.exists(f) for f in files):
        pytest.skip("WRF test files not available")
    data["wrf_files"] = files
    api.validate(api.RunSpec.from_dict(data))
