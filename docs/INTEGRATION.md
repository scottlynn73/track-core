# Integrating track-core into another workflow

This guide shows how to drive the engine from another program: a script, a model chain, a job queue or a
web service. The run spec, its fields and the Python result are described in the [README](../README.md).
Working examples are in [`examples/`](../examples). Its [guide](../examples/README.md) explains every field of the run spec with an example of each in use.

## 1. What you need

- **Python 3.12** and the engine:

  ```bash
  pip install "git+ssh://git@github.com/scottlynn73/track-core.git"
  ```

  or, from a checkout of this repository:

  ```bash
  pip install .
  ```

  This installs the `track-core` command and the `track_core` Python package.
- **WRF output files** (`wrfout_d0N_YYYY-MM-DD_HH:MM:SS`, hourly output). Consecutive files can be given
  together to make a longer run. The engine reads:
  - for trajectories: `Times`, `XLAT`, `XLONG`, `U`, `V`, `W`, `PH`, `PHB`, `HGT`, `T`, `PSFC`, `PBLH`, `HFX`,
    `UST`, `U10`, `V10`, `T2`, `COSALPHA`, `SINALPHA`, `MAPFAC_M` and the `DX` attribute;
  - for dispersion, as well: `RAINC` and `RAINNC` (wet removal), `LU_INDEX` and `MMINLU` (land use, for gas
    dry deposition and desert cells), `Q2`, `SWDOWN`, `XTIME`;
  - for dust: `TOT_EDUST` (the `wrf` scheme, from a WRF run with dust emission), and `ISLTYP`, `SMOIS`,
    `VEGFRA`, `SNOWC` (the `filtered` scheme).
- **Memory and cores.** The trajectory kernel is compiled with numba and runs on all cores. The first run in
  a new environment spends about a minute compiling and caches the result (set `NUMBA_CACHE_DIR` to a
  writable folder in containers). One run at a time per machine uses it fully. A concentration grid holds
  cells × periods × layers × source groups values, so keep large grids to few layers and `by_source` off.

## 2. Pick an integration style

| Style | Use it when | How |
|---|---|---|
| **Command line** | Your workflow is in another language (R, Node, Fortran drivers, shell), or each run should be its own process. | Write a spec file, run `track-core run`, read `result.json` and the output files. |
| **Python** | Your workflow is Python and you want the results as arrays without reading files back. | `from track_core import api`, then `api.run(spec, out_dir)`. |

Either way the flow is the same:

1. **Find out what the WRF files cover:** `track-core domain FILES...` or `api.domain(files)`. This gives
   the start time, the number of hours and the domain outline, so you can check sources before building specs.
2. **Build a spec** as a JSON object. Validate it against the schema (`track-core schema`) if your
   language has a JSON Schema library.
3. **Check it:** `track-core check spec.json` or `api.validate(spec)`. This takes about a second and catches
   bad fields, missing files, runs longer than the files, and sources outside the domain.
4. **Run it** into its own output folder.
5. **Read the results:** `result.json`, then the netCDF grids, receptor CSVs or trajectory file.

## 3. Command line

```bash
track-core check spec.json && track-core run spec.json --out runs/case1 --quiet > runs/case1.json
```

- stdout holds only the result JSON (also written to `<out>/result.json`). Progress and the engine's own
  messages go to stderr.
- Exit codes: `0` done; `2` the spec or the command is wrong (fix the input); `1` the run failed.
- With `--json-errors`, an error goes to stderr as `{"error": "..."}`, which is easier for programs to parse.
- A spec of `-` is read from stdin.

`result.json` looks like this (Dispersion run; paths shortened):

```json
{
  "spec_version": 1,
  "name": "stack",
  "start_time": "2026-02-19_00:00:00",
  "files": {"trajectories": ".../stack_3fc82030_trajectories.npz",
            "spec": ".../stack_3fc82030_settings.json",
            "netcdf": ".../stack_3fc82030_dispersion.nc",
            "csv": ".../stack_3fc82030_dispersion.csv",
            "receptors": ".../stack_3fc82030_receptors.csv",
            "receptor_summary": ".../stack_3fc82030_receptors_summary.csv"},
  "summary": "- SO2: 12 kg released; highest 1-hour average ...",
  "particles": 1200,
  "dispersion": {"units": "kg", "pollutants": ["SO2"], "groups": ["Stack A"], "emitted": {"SO2": 12.0},
                 "grid": {"lat_min": 23.45, "lat_max": 25.45, "ny": 101, "lon_min": 53.38, "lon_max": 55.38,
                          "nx": 101, "layer_tops_m": [100.0], "period_edges_hours": [0.0, 1.0, "..."]}}
}
```

Calling it from another language is a process call. For example, in R:

```r
status <- system2("track-core", c("run", "spec.json", "--out", "runs/case1", "--quiet"),
                  stdout = "runs/case1.json", stderr = "runs/case1.log")
result <- jsonlite::fromJSON("runs/case1.json")
conc <- ncdf4::nc_open(result$files$netcdf)
```

## 4. Python

```python
import json
from track_core import api

spec = api.RunSpec.from_dict(json.load(open("spec.json")))
api.validate(spec)
result = api.run(spec, "runs/case1", progress=lambda p: print(p["stage"], round(100 * p["overall"])))

conc = result.dispersion.concentration        # (pollutant, period, layer, lat, lon), mass per m³
print(result.dispersion.lats, result.dispersion.lons, result.dispersion.period_edges)
print(result.receptor_table)                  # pandas DataFrame
```

Specs are plain dicts, so a workflow can build them in code. Parameter sweeps are a loop:
[`examples/sweep_stack_height.py`](../examples/sweep_stack_height.py) runs one source at several stack heights
and tabulates the highest ground-level concentration at each receptor.

`api.run` runs in the calling process and holds the machine's cores until it finishes. To run several in
parallel, use separate processes (the command line, or a process pool), and give each its own output folder.

## 5. Reading the outputs

| File | Contents | Read with |
|---|---|---|
| `*_dispersion.nc` | Per pollutant: `concentration` (time, level, lat, lon; mass/m³, layer and period average), `dry_deposition` and `wet_deposition` (time, lat, lon; mass/m² in each period). With several pollutants the names get the pollutant as a prefix (`SO2_concentration`). With results by source, `*_by_source` variables add a `source` dimension. `time` is the end of each period and `time_start` its start; `level` is each layer's top (m above ground). Released mass is in the `emitted_<pollutant>` attributes. | xarray, netCDF4, R ncdf4, CDO, NCO, QGIS |
| `*_statistics.nc` | Each grid cell's statistics over the run, per pollutant, in µg/m³ (mg/m² for deposition; Bq for Bq runs): `max_period` (highest period average), `mean`, `max_rolling` (highest rolling average over the `aq` window), with an `aq` limit `exceedances` (rolling averages above it) and with an `aq` percentile `percentile`, all (level, lat, lon); and `dry_deposition_total`, `wet_deposition_total` (lat, lon). Attributes give `window_hours`, `limit`, `percentile` and `window_complete` (0 when the run is shorter than the window). Several pollutants prefix the names as in `*_dispersion.nc`. | as `*_dispersion.nc` |
| `*_dispersion.csv` | The same grids as long rows: period start and end (hours), lat, lon, one column per layer and deposition type. Only non-zero cells. | any CSV reader |
| `*_receptors.csv` | Each receptor's time series per pollutant: concentration (µg/m³ for g, kg, t) and deposition (mg/m²). | any CSV reader |
| `*_receptors_summary.csv` | Each receptor's highest period average, mean, highest rolling average over the `aq` window, and the number of averages above the `aq` limit. | any CSV reader |
| `*_trajectories.npz` | `trajectories` (particle, hour, [lat, lon, height m above ground]; NaN where a particle is not released yet or has left), `t_span` (hours from the start), `emission_times`, `source_names`, `particle_ids`. | numpy (`allow_pickle=True` for the names) |
| `*_origin.json` | Backward runs with turbulence: `{"start": first WRF time, "products": [...]}`, one product per receptor and arrival hour (below). | any JSON reader |
| `*_settings.json` | The spec as run, for the record. | |

Each origin product describes one receptor's ensemble arriving at one hour. Its grid starts at `lat0`, `lon0`
with `ny` × `nx` cells of `spacing` degrees, and a cell index `c` is row `c // nx`, column `c % nx`.

- `name`, `arrival` (hour), `lat`, `lon`, `height`, `members`;
- `ages`: for each hour before arrival (`age`), the members still in the run, those `outside` the domain, the
  `cells` holding members and their `counts` (origin probability = count / members), and the members' median
  position (`lat`, `lon`) and 10th, 50th and 90th percentile heights (`z10`, `z50`, `z90`);
- `path_cells`, `path_counts`: the members that passed through each cell at any time before arrival;
- `footprint`: `cells`, `hours` (mean hours per member below the boundary-layer top) and `total`;
- `deterministic`: the mean-wind back trajectory, `[lat, lon, height]` per output hour (null outside);
- `tracks`: up to 300 members' `[lat, lon]` from arrival backward (null outside the domain);
- `t_span`: the output hours.

```python
import xarray as xr
ds = xr.open_dataset(result.files["netcdf"])
ground = ds["concentration"].isel(level=0) * 1e9          # kg/m³ -> µg/m³
peak = ground.max("time")
peak.plot()                                               # quick look with matplotlib, if installed
```

Concentrations are in the spec's mass unit per m³ (kg/m³ for `"units": "kg"`). Multiply by 1e9 for µg/m³
(1e6 for g, 1e12 for t).

## 6. Running it as a service or in a queue

The engine has no server of its own. To offer runs to users, wrap it:

- **One job, one process.** Start `track-core run` (or a Python worker calling `api.run`) per job, with
  the spec and an output folder of its own. A failed or cancelled job then cannot leave the next one in a
  bad state, and stopping a job is killing its process.
- **One run computes at a time per machine.** The kernel uses every core, so queue jobs rather than running
  them side by side, or give each worker machine one job at a time.
- **Warm the numba cache** when a container starts (run a small spec once) so the first user does not wait
  for compilation, and keep `NUMBA_CACHE_DIR` on a writable volume.
- **Check before queuing.** `track-core check` in the request handler turns most mistakes into an
  immediate error message instead of a failed job.
- **Progress:** `api.run(..., progress=callback)` calls back with the stage and `overall` (0 to 1); the
  command line prints the same on stderr.

A minimal container:

```dockerfile
FROM python:3.12-slim
RUN pip install --no-cache-dir "git+https://github.com/scottlynn73/track-core.git"
ENV NUMBA_CACHE_DIR=/tmp/numba
WORKDIR /work
ENTRYPOINT ["track-core"]
```

```bash
docker run --rm -v /data/wrf:/data/wrf -v "$PWD":/work track-core run spec.json --out out --quiet
```

## 7. Licence obligations for integrators

The engine is licensed under the GNU AGPL v3 only (see [`LICENSE`](../LICENSE) and the README's licence
section). A product that includes the engine and is distributed (for example installed on a client's server)
or offered to users over a network must be released, as a whole, under the AGPL with its source. For other
terms, contact the copyright holder.
