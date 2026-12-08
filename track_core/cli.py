# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""The engine on the command line (track-core, or python -m track_core).

    track-core run SPEC.json [--out DIR] [--quiet]            run a spec; writes the outputs and result.json
                                                                (stdout: the result JSON only; the rest on stderr)
    track-core check SPEC.json                                the checks a run makes before it computes
    track-core domain WRF_FILE [WRF_FILE ...]                 what the WRF files cover (JSON)
    track-core schema                                         the spec's JSON Schema
    track-core example                                        a spec to start from

Exit codes: 0 done, 1 the run failed, 2 the spec or the command is wrong. Errors go to stderr as one line,
"error: <message>"; with --json-errors they go as {"error": "<message>"} instead, for programs.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import os
import sys
import time

from . import api


def _load(path: str) -> api.RunSpec:
    if path == "-":
        text = sys.stdin.read()
    else:
        with open(path, encoding="utf-8") as f:
            text = f.read()
    try:
        data = json.loads(text)
    except json.JSONDecodeError as e:
        raise ValueError(f"{path}: not JSON ({e})") from None
    return api.RunSpec.from_dict(data)


def _progress(quiet: bool):
    if quiet:
        return None
    last = {"t": 0.0, "stage": None}

    def say(info: dict) -> None:
        now = time.time()
        stage = info.get("stage")
        if stage == last["stage"] and now - last["t"] < 2.0:
            return
        last.update(t=now, stage=stage)
        pct = 100.0 * float(info.get("overall") or 0.0)
        detail = info.get("detail") or ""
        print(f"[{pct:5.1f}%] {stage}{': ' + detail if detail else ''}", file=sys.stderr, flush=True)
    return say


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="track-core", description="Run track-core from a JSON run spec.")
    p.add_argument("--json-errors", action="store_true", help="report errors as JSON on stderr")
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="run a spec")
    r.add_argument("spec", help="the spec file (- for stdin)")
    r.add_argument("--out", default=None, help="output folder (default: ./<name>_out)")
    r.add_argument("--quiet", action="store_true", help="no progress on stderr")
    c = sub.add_parser("check", help="check a spec against its WRF files without running it")
    c.add_argument("spec")
    d = sub.add_parser("domain", help="what a set of WRF files covers")
    d.add_argument("wrf_files", nargs="+")
    sub.add_parser("schema", help="the spec's JSON Schema")
    sub.add_parser("example", help="a spec to start from")
    args = p.parse_args(argv)

    def fail(msg: str, code: int) -> int:
        if args.json_errors:
            print(json.dumps({"error": msg}), file=sys.stderr)
        else:
            print(f"error: {msg}", file=sys.stderr)
        return code

    try:
        if args.cmd == "schema":
            print(json.dumps(api.SCHEMA, indent=2))
        elif args.cmd == "example":
            print(json.dumps(api.example(), indent=2))
        elif args.cmd == "domain":
            print(json.dumps(api.domain(args.wrf_files), indent=2))
        elif args.cmd == "check":
            dom = api.validate(_load(args.spec))
            print(json.dumps({"ok": True, "hours_available": dom["hours"], "start_time": dom["times"][0]}))
        elif args.cmd == "run":
            spec = _load(args.spec)
            out = args.out or f"{spec.name}_out"
            os.makedirs(out, exist_ok=True)
            # stdout carries only the result JSON: what the engine prints (also from its worker processes)
            # goes to stderr while it runs
            sys.stdout.flush()
            saved = os.dup(1)
            os.dup2(2, 1)
            try:
                with contextlib.redirect_stdout(sys.stderr):
                    res = api.run(spec, out, progress=_progress(args.quiet))
            finally:
                sys.stdout.flush()
                os.dup2(saved, 1)
                os.close(saved)
            summary = res.to_dict()
            with open(os.path.join(out, "result.json"), "w", encoding="utf-8") as f:
                json.dump(summary, f, indent=2)
            print(json.dumps(summary, indent=2))
    except (ValueError, FileNotFoundError) as e:
        return fail(str(e), 2)
    except Exception as e:  # the run itself failed
        return fail(f"{type(e).__name__}: {e}", 1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
