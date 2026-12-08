# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""Make the WRF regression references. To remake them, run this script
from the package folder:

    PYTHONPATH=. python tests/make_reference.py

Trajectory mode (turbulence on) and dispersion mode for a gas and a
two-size particle pollutant, all seeded and on one thread.
"""

import os
import sys

import numpy as np

sys.path.insert(1, os.path.dirname(os.path.abspath(__file__)))
import wrf_cases as W  # noqa: E402
from track_core import dispersion as D  # noqa: E402
from track_core.dispersion_run import run_dispersion  # noqa: E402
from track_core.particle_flow_calculator import ParticleFlowCalculator  # noqa: E402


def main():
    """The same runs, in the same order, as test_trajectory_and_dispersion_match_reference."""
    calc = ParticleFlowCalculator(W.WRF_FILE, np.arange(W.HOURS, dtype=float), 1.0, 30)
    out = {}
    W.seed()
    traj, _ = calc.calculate_all_particles(W.schedule())
    out["traj"] = traj
    for tag, kw in W.pollutant_specs():
        setup = D.DispersionSetup([D.Pollutant(**kw)], apportion=False)
        W.seed()
        run = run_dispersion(calc, setup, dict(W.GRID), schedule=W.schedule(), emission_frequency=1.0)
        r = run.result
        out[f"{tag}_traj"] = run.trajectories
        out[f"{tag}_mass"] = run.mass_fraction
        out[f"{tag}_conc"] = r.concentration[0]
        out[f"{tag}_dry"] = r.dry_deposition[0]
        out[f"{tag}_wet"] = r.wet_deposition[0]
    os.makedirs(os.path.dirname(W.REFERENCE), exist_ok=True)
    np.savez_compressed(W.REFERENCE, **out)
    print("wrote", W.REFERENCE, {k: v.shape for k, v in out.items()})


if __name__ == "__main__":
    main()
