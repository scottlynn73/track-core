# track-core

> **Copyright (c) 2026 Dr Scott Hamilton. All rights reserved, except as granted by the licence.**
>
> track-core is open source under the GNU Affero General Public License, version 3 only (AGPL-3.0-only; see
> [LICENSE](LICENSE)). Dr Scott Hamilton is its author and sole copyright holder. The licence lets you use,
> study, modify and share the engine; it does not transfer the copyright or place the work in the public
> domain. In short:
>
> - **Share alike.** If you distribute track-core, or a program built on it, or let users reach a modified
>   version over a network, you must release the complete corresponding source under AGPL-3.0-only.
> - **Credit.** Keep the [NOTICE](NOTICE) file, the copyright notices and the attribution to Dr Scott Hamilton
>   in every copy. Mark modified versions as changed, and do not present them as the original.
> - **Names.** The licence grants no right to use the name "track-core" or the author's name for a product or
>   service, or to suggest endorsement.
> - **Other terms.** Use without the AGPL's obligations, for example inside a closed-source product, needs a
>   separate written licence from the copyright holder.
> - **Contributions** are accepted only under a signed contributor agreement.
>
> [NOTICE](NOTICE) holds the binding wording of these terms (additional terms under section 7 of the
> AGPL-3.0). This summary does not replace the licence.

track-core: Lagrangian particle trajectories and dispersion driven by WRF output, with dry and wet
deposition, resuspension, first-order conversion, buoyant plume rise, dust emission and back-trajectory
origin probabilities. Licensed under the GNU Affero General Public License, version 3 only (AGPL-3.0; see `LICENSE`).

Any program can drive the engine through its public interface:

- **Python:** `track_core.api`;
- **command line:** `track-core` (or `python -m track_core`), which reads a JSON run spec.

The rest of the package holds the engine's internals, which may change between versions.

Comparisons with NOAA HYSPLIT on the same WRF meteorology: [docs/provenance/](docs/provenance/README.md).

- **Integrating it into another workflow** (command line from any language, Python, reading the outputs,
  running it as a service or in a queue, the WRF variables it needs): [docs/INTEGRATION.md](docs/INTEGRATION.md)
- **Examples:** [examples/](examples/README.md): eighteen run specs that between them use every field of the spec, incident scenarios (fires, explosions, volcanic ash, wildfires, nuclear releases), scripts to run them and read the results, and a field index.

The engine computes and writes numbers only: arrays in Python, and netCDF, CSV, JSON and NumPy files. It
draws nothing. Maps, animations and other views are left to the program that uses it.

## Install

```bash
pip install "git+ssh://git@github.com/scottlynn73/track-core.git"
```

or, from a checkout of this repository:

```bash
pip install .
```

Python 3.12. The dependencies are numpy, pandas, numba, netCDF4, scipy and xarray.

## The run spec

A run is described by a JSON object, the run spec. `track-core example` prints one, and `track-core
schema` prints its JSON Schema (draft 2020-12), which other programs can use to build or check specs.

```json
{
  "spec_version": 1,
  "name": "stack",
  "wrf_files": ["/data/wrf/wrfout_d01_2026-02-19_00_00_00.nc"],
  "hours": 12,
  "release": {"start_hour": 0, "end_hour": 5, "particles": 200, "interval_minutes": 15},
  "sources": [{"name": "Stack A", "lat": 24.45, "lon": 54.38, "height_m": 60, "heat_mw": 5,
               "rates": {"SO2": 2.0}}],
  "dispersion": {
    "units": "kg",
    "pollutants": [{"name": "SO2", "rate": 1.0, "dry_deposition": "resistance", "henry": 1.24,
                    "molecular_weight": 64, "dry_henry": 1e5}],
    "grid": {"spacing_deg": 0.02, "span_lat_deg": 2, "span_lon_deg": 2, "layer_tops_m": [100]},
    "receptors": [{"name": "Town", "lat": 24.47, "lon": 54.6}],
    "aq": {"window_hours": 1, "limit": 350}
  }
}
```

| Field | Meaning |
|---|---|
| `spec_version` | 1. The engine refuses a version it does not read. |
| `name` | Prefix of the output files (default `run`). |
| `wrf_files` | One WRF output file, or consecutive files. Relative paths are taken from the current folder. |
| `hours` | Hours of output from the first WRF time (at least 2, at most the hours in the files). |
| `direction` | `forward` (default) or `backward`. Backward runs compute trajectories only: the sources are receptors and the release hours are arrival hours. With turbulence they also give origin probabilities. |
| `time_step_minutes` | Maximum integration step: 60, 30, 20, 15, 10 (default) or 5. |
| `turbulence` | Scales the random turbulent motion (default 1; 0 gives deterministic trajectories). |
| `release` | When the sources release, unless a source says otherwise: `start_hour`, `end_hour` (null: the last hour), `every_hours`, `particles` per source per release, and `interval_minutes`, which spreads each release over sub-hourly times in forward runs (60: all on the hour). |
| `sources` | The sources (below). |
| `dispersion` | Makes it a Dispersion run (below). Without it the run computes trajectories only. |
| `dust` | Dust emission (below). A Dispersion run may have dust alone, sources alone, or both. |

**A source** has a `name` and:

- a point (`lat`, `lon`) at `height_m` (default 10 m above ground);
- or a vertical line from `height_m` to `top_m`;
- or an area, `box` `[lat_min, lat_max, lon_min, lon_max]`, with each release's particles placed at random
  in it.

It may also give:

- `rates`: mass per hour by pollutant name; pollutants it leaves out take the pollutant's own `rate`;
- `release`: its own release block;
- `releases`: its release times outright, as `[[hour, particles], ...]` (hours may be fractional);
- `group`: sources with the same group share one set of per-source results;
- `heat_mw`: heat release for buoyant plume rise.

**The dispersion block** holds:

- `units`: g, kg (default), t or Bq;
- `pollutants`: up to 4;
- `conversions`: `[{"from", "to", "rate_pct_per_hour", "mass_factor"}]`, first order;
- `by_source`: results per source group (default true);
- `resuspension_factor_per_m`;
- `grid`;
- `receptors`: `[{"name", "lat", "lon"}]`, which get time series and statistics;
- `aq`: the statistics' `window_hours`, `limit` and `percentile`.

**A pollutant** has a `name`, a `rate` (mass per hour per source) and these optional fields:

- `bins`: `[[diameter µm, mass %], ...]` for particles; without bins it is a gas;
- `density` (g/cm³) and `shape`;
- `dry_deposition`: `none`, `explicit` (with `dry_velocity`, m/s), `settling` or `resistance`. The resistance
  method is for gases, with `molecular_weight`, `reactivity`, `diffusivity_ratio` and `dry_henry`;
- wet removal: `henry` for gases (M/atm), `in_cloud` and `below_cloud` for particles;
- `half_life_days`.

**The grid** covers `span_lat_deg` × `span_lon_deg` at `spacing_deg`, centred on `centre` `[lat, lon]`
(null: the middle of the releases). Its layers have tops `layer_tops_m` (m above ground, ascending). It is
averaged over `averaging_hours` from `sample_start_hour` to `sample_stop_hour` (null: the end of the run).

**Dust** comes from the desert cells in `box` (null: the whole WRF domain), released from the ground to
10 m every hour from `start_hour` to `end_hour`, with `particles_per_hour` particles. It has a `scheme`:

- `wrf` (default): the WRF run's own dust emission;
- `filtered`: HYSPLIT's formula over filtered desert cells;
- `hysplit`: HYSPLIT's simplified scheme.

`scale` multiplies the mass, and `threshold_factor` is HYSPLIT's P10F. Pollutant 1 carries the dust, so it
needs particle sizes and a mass unit.

Unknown fields are refused with a message naming them, so a misspelt field never passes silently.

## Command line

```bash
track-core example > spec.json
```

```bash
track-core check spec.json
```

```bash
track-core run spec.json --out results/
```

```bash
track-core domain /data/wrf/wrfout_d01_2026-02-19_00_00_00.nc
```

- `check` makes the checks a run makes before it computes, in about a second:
  - the spec itself;
  - the WRF files exist and are long enough;
  - the sources and receptors lie inside the domain;
  - the dust box overlaps it.
- `run` writes the outputs into the folder and prints `result.json`:
  - the files written, by kind;
  - the summary;
  - for Dispersion runs, the released mass and the grid's layout.

  Progress goes to stderr; `--quiet` turns it off. A spec of `-`
  is read from stdin.
- `domain` prints what a set of WRF files covers: the times, the number of hours, the limits and the
  outline.

Exit codes: 0 done, 2 the spec or the command is wrong, 1 the run failed. With `--json-errors` an error goes
to stderr as `{"error": "..."}`.

## Python

```python
from track_core import api

spec = api.RunSpec.from_dict(spec_dict)      # or api.RunSpec.from_json(text)
dom = api.validate(spec)                     # raises ValueError with a readable message
result = api.run(spec, "results/", progress=print)

result.trajectories        # (particles, hours, 3): lat, lon, height m above ground; NaN where absent
result.t_span              # the hours of the second axis, from the first WRF time (result.start_time)
result.particles           # one row per particle: source_name, emission_time, ...
result.dispersion          # DispersionResult: concentration (mass/m³, period averages), deposition,
                           # lats, lons, level_tops, period_edges, emitted, groups
result.origin              # backward runs: the origin products
result.receptor_series     # receptors' time series (DataFrame); receptor_table: their statistics
result.files, result.summary, result.to_dict()
```

`api.run` also takes the spec as a plain dict. `progress` is called with dicts holding `stage`, `overall`
(0 to 1) and `detail`.

## Outputs

| Kind (`result.files`) | File |
|---|---|
| `trajectories` | `<name>_<id>_trajectories.npz`: positions, times and the particle table |
| `spec` | `<name>_<id>_settings.json`: the spec as run |
| `netcdf`, `csv` | Dispersion grids: concentration and deposition by pollutant, source group, period and layer |
| `statistics` | `<name>_<id>_statistics.nc`: each grid cell's air-quality statistics and total deposition |
| `receptors`, `receptor_summary` | Receptor time series and statistics (CSV) |
| `origin` | `<name>_<id>_origin.json`: backward runs with turbulence, the origin products |

## Versioning

The spec carries `spec_version`, and `api.SPEC_VERSION` is the version the engine reads. Within a version,
fields may be added, but a field's meaning does not change.

## Licence

GNU Affero General Public License, version 3 only (`LICENSE`). In short, for anyone who receives the engine:

- a product that includes the engine (imports `track_core`) and is distributed, for example installed on a
  client's server, must be released as a whole under the AGPL, with its source;
- a modified engine offered to users over a network must offer those users its source, and so must a hosted
  product that includes it;
- the engine comes with no warranty.

The licence text governs; this summary does not replace it.

## Tests

```bash
python tests/run_tests.py
```

or `pytest tests`. Tests that need WRF files look for them in the folder named by `TRACK_CORE_TEST_WRF_DIR`
(`wrfout_d01_2026-02-19_00_00_00.nc`, `wrfout_d01_2026-03-26_00_00_00.nc` and
`wrfout_d01_2026-03-27_00_00_00.nc` on the Gulf test domain) and are skipped without them.

`tests/test_public_api.py` checks the spec and the schema against each other. On the WRF test files it also checks
that runs through the API give the same trajectories, mass and grids as the engine's own runs.
