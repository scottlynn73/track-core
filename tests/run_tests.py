# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""Run the tests without pytest: python tests/run_tests.py [name-filter]

Each test_* function in tests/test_*.py is run; failures are reported with
their traceback and the exit code is non-zero if any fail.
"""

import importlib
import os
import sys
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..")))


def main(argv):
    pattern = argv[1] if len(argv) > 1 else ""
    failed = passed = 0
    for fname in sorted(os.listdir(HERE)):
        if not (fname.startswith("test_") and fname.endswith(".py")):
            continue
        mod = importlib.import_module(fname[:-3])
        for name in sorted(dir(mod)):
            fn = getattr(mod, name)
            if not (name.startswith("test_") and callable(fn)) or pattern not in name:
                continue
            t0 = time.time()
            try:
                fn()
            except Exception:
                failed += 1
                print(f"FAIL {fname}::{name} ({time.time() - t0:.1f} s)")
                traceback.print_exc()
            else:
                passed += 1
                print(f"ok   {fname}::{name} ({time.time() - t0:.1f} s)")
            sys.stdout.flush()
    print(f"\n{passed} passed, {failed} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
