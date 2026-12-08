# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""track-core: Lagrangian particle trajectories, dispersion, deposition and emissions driven by WRF output.

The public interface is track_core.api (RunSpec, validate, run, domain, SCHEMA) and its command line,
track-core (python -m track_core). Other modules are the engine's internals and may change."""
