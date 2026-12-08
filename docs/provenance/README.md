# Provenance

Evidence behind the engine's physics: results of comparing track-core with NOAA HYSPLIT and with tracer
measurements. Only results are kept here. The harness that produced them is not part of this repository.

| Folder | What |
| --- | --- |
| [hysplit-equivalence/](hysplit-equivalence/) | track-core against HYSPLIT on the same WRF meteorology: forward and back trajectories, and eleven dispersion cases that each isolate one process |
| [tracer-validation/](tracer-validation/README.md) | the validation report and the tracer-campaign report: track-core and HYSPLIT against CAPTEX, ETEX-1 and ten other tracer experiments. Licensed GPL-3.0 (its own `LICENSE`) |

## HYSPLIT equivalence

[RESULTS.md](hysplit-equivalence/RESULTS.md) holds the tables and figures; [summary.json](hysplit-equivalence/summary.json)
holds every statistic behind them; `fig/` holds the maps and scatter plots.

### Models

- HYSPLIT v5.2.2 (`hyts_std` for trajectories, `hycs_std` for dispersion), built from NOAA's source, with
  `arw2arl` converting the WRF files to ARL format. A check with HYSPLIT v5.4.2 gave trajectories within
  0.1 to 0.6 % RHTD of v5.2.2 and unchanged vertical mixing.
- track-core reading the same WRF files natively, with no ARL step.

Both models get one shared specification per case: the same source, release window, pollutant
properties, run length and concentration grid.

### Meteorology

Five WRF sets:

| Name | Region and period | Grid | Hours |
| --- | --- | --- | --- |
| feb19 | Middle East, 19 Feb 2026, dusty | 27 km | 23 |
| mar26 | Middle East, 26 to 27 Mar 2026, two files, widespread rain | 27 km | 47 |
| greenland9 | East Greenland, 5 Jun 2026, complex terrain | 9 km | 23 |
| greenland3 | East Greenland, 5 Jun 2026, nested domain | 3 km | 6 |
| uk | UK, 16 to 17 Jul 2026, 48 h forecast | 9 km | 47 |

### Settings

- Trajectories: a 3 by 3 grid of start points across the middle half of each domain, at 10, 100, 500,
  1500 and 3000 m, run forward over the whole met period with no turbulence. Back trajectories arrive at the
  same points at 23:00 on the first day and run back to 00:00.
- Dispersion: 20000 particles per run and 4 runs per model per case, each run with different random
  numbers. The eleven cases cover passive gas transport (four met sets, including a surface release over
  48 h and a release spanning two met files), 20 µm gravitational settling, dry deposition at a fixed
  0.01 m/s, resistance dry deposition of SO2, wet removal, radioactive decay (6 h half-life), SO2 to SO4
  conversion (10 %/h) and HYSPLIT's simplified dust emission.
- HYSPLIT settings that matter for a fair comparison: `arw2arl` must carry WRF's `MUB` and `MU` as `MUBA`
  and `MUPE`, or HYSPLIT falls back to sigma levels for hybrid-coordinate WRF; `KRAND=4` is needed for the
  random seed to hold above 5000 particles; the land-use, roughness and terrain files all come from the same
  0.5° set.

### Metrics

- Trajectories: AHTD (mean horizontal distance between the two models' trajectories, km) and RHTD (end
  separation as a percentage of the HYSPLIT path length). The reference is HYSPLIT against itself started
  one WRF grid cell away (median of the 8 neighbouring offsets), so a track-core trajectory inside that
  spread is as close as the meteorology's own resolution allows.
- Dispersion: the statistics of HYSPLIT's evaluation program `statmain`: correlation R, fractional bias FB,
  figure of merit in space FMS, the Kolmogorov-Smirnov parameter KS, and the combined rank
  R² + (1 − |FB|/2) + FMS/100 + (1 − KS/100), from 0 to 4. The reference is every pair of HYSPLIT runs
  against each other (HYSPLIT's run-to-run spread); track-core is scored against every HYSPLIT run.
  The total ratio compares the mass on the grid.

### Findings

- Trajectories agree closely. Forward and back trajectories are typically 2 to 10 % apart by RHTD (median
  4.6 % going back), and most fall within HYSPLIT's own one-cell sensitivity (78 % going back). The 3 km
  Greenland nest near the surface is the weakest set.
- For the passive gas cases the mass on the grid is 0.97 to 1.37 times HYSPLIT's, and time-integrated
  fields correlate at 0.96 to 0.99. Plume shape differs more than HYSPLIT differs from itself: rank 2.9 to
  3.6 against HYSPLIT's run-to-run 3.4 to 3.8.
- One change came out of these comparisons: horizontal turbulence above the boundary layer follows
  HYSPLIT's `KDEF=0`. HYSPLIT's 2020 stable-layer coefficients (1.7 and 5.0) were tried and rejected because
  they moved track-core further from HYSPLIT.
- Known differences still open: resistance dry deposition of SO2 deposits about half as much as HYSPLIT
  (deposition ratio 0.57); first-hour convective lofting is slower; vertical mixing above the boundary layer
  is about 4 times weaker; wet removal leaves about a quarter less in the air.
- Dust: HYSPLIT's own simplified dust emission puts out about 90 times less than its documented formula
  Q = 0.01 u*⁴ A, and sometimes nothing, so the dust case measures that shortfall more than the engine. Both
  HYSPLIT versions, and track-core's `hysplit` scheme, emit no dust from a raining cell.

The runs date from October 2026.
