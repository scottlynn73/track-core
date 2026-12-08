# track-core examples

Eighteen run specs in [`specs/`](specs) and five Python scripts. Between them the specs use every field of the
run spec at least once, with values chosen the way a modeller would choose them. `tests/test_examples.py` fails
if a field is added to the spec and no example uses it.

The specs run on the Gulf test domain (WRF output for 19 February and 26 to 27 March 2026, covering 4 to 42° N
and 33 to 75° E). With other WRF files, copy a spec and change `wrf_files`, `hours` and the coordinates.

- [Running the examples](#running-the-examples)
- [Rules that apply to every spec](#rules-that-apply-to-every-spec)
- [The examples, one by one](#the-examples-one-by-one)
- [Incident scenarios](#incident-scenarios): fires, explosions, volcanic ash, wildfires, nuclear and
  radiological releases
- [Field index](#field-index): every field, what it does, and which examples use it
- [Python scripts](#python-scripts)
- [Limits](#limits)

## Running the examples

```bash
python examples/run_examples.py /data/wrf
```

```bash
python examples/run_examples.py /data/wrf examples_out 04_
```

`run_examples.py` looks for the WRF files the specs name in the folder you give, checks each spec, runs it into
its own folder and prints the summary and the files written. The third argument runs only the specs whose file
name contains it. On a laptop all eighteen take about a minute after the first run's one-off compilation.

One spec from the command line, after pointing its `wrf_files` at your files:

```bash
track-core check examples/specs/04_stacks_gas.json && track-core run examples/specs/04_stacks_gas.json --out out/stacks
```

## Rules that apply to every spec

**Time.** Hour 0 is the first time in the first WRF file. `hours` is the number of output hours, so a 24-hour
file gives hours 0 to 23, and 23 hours of sampling. Two consecutive files give 48 hours (examples 09, 10, 15,
17). A 24-hour average needs a run of at least 25 hours.

**Heights** are metres above the ground under the source (`height_m`, `top_m`, `layer_tops_m`). Convert a
height above sea level, such as a volcanic plume top from an advisory, by subtracting the vent elevation.

**Mass.** A pollutant's `rate`, or a source's entry in `rates`, is mass per hour per source in the dispersion
block's `units`. The engine gives each release the mass of one release window: the rate times the hours
between releases. So:

- a continuous source releasing every hour emits `rate` each hour;
- a source releasing every 4 hours (its own `release.every_hours`, or the run's) carries 4 hours of mass in
  each release, so its total over the run matches its hourly rate;
- a single puff given by `releases` carries `rate × release.every_hours`, using the run-level value: for an
  explosion that releases 3 t in one go, set the rate to 3 with the run-level `every_hours` at 1 (example 11).

Rates given per second convert with × 3600: 1 Bq/s is 3600 Bq/h (example 15).

**Particles.** Each release's particles share its mass. Each pollutant and size bin needs at least one
particle per release; more particles give smoother fields. The examples use 40 to 300 per release, enough to
see the pattern. For decisions, raise them until the peak concentrations stop changing.

**Units of the outputs.** Concentrations in the netCDF grids are in `units` per m³ (kg/m³ for `"kg"`). The
receptor tables and `*_statistics.nc` use display units: µg/m³ and mg/m² for g, kg and t, and Bq/m³ and Bq/m²
for Bq.

## The examples, one by one

### 01 Single mean-wind trajectory: [`01_single_trajectory.json`](specs/01_single_trajectory.json)

The smallest useful spec: where does air leaving a point go?

| Field | Value | Why |
|---|---|---|
| `spec_version` | 1 | The version of the spec this engine reads. |
| `name` | `single_trajectory` | Prefix of every output file. |
| `wrf_files` | one file | 24 hours of WRF output. |
| `hours` | 24 | The whole file. |
| `turbulence` | 0 | No random turbulent motion: each particle follows the mean wind, like a classic HYSPLIT trajectory. |
| `release` | hours 0 to 18, every 6 h, 1 particle | Four trajectories, starting at 00, 06, 12 and 18 h. |
| `sources[].name`, `lat`, `lon` | `Coast`, 24.45, 54.38 | A point source at the default height of 10 m. |

Read `*_trajectories.npz`: four rows of positions, one per start time.

### 02 Source shapes and release timing: [`02_trajectory_sources_and_release.json`](specs/02_trajectory_sources_and_release.json)

Every source geometry and every way to time a release, in one trajectory run.

| Field | Value | Why |
|---|---|---|
| `direction` | `forward` | The default, written out. |
| `time_step_minutes` | 5 | The finest integration step (60, 30, 20, 15, 10 or 5), for near-source detail. |
| `turbulence` | 0.5 | Half the standard turbulent spread. |
| `release.start_hour`, `end_hour` | 0, 6 | Releases between hours 0 and 6. |
| `release.every_hours` | 3 | A release at 0, 3 and 6 h. |
| `release.interval_minutes` | 20 | Each release spread over three times, 20 minutes apart, so the plume is continuous between hours. It must divide `every_hours × 60`. |
| `release.particles` | 30 | Particles per source per release. |
| Source `Point at 50 m` | `height_m` 50 | A point source above the ground. |
| Source `Column 0 to 1000 m` | `height_m` 0, `top_m` 1000 | A vertical line: particles spread evenly from the ground to 1000 m. Use it for fire plumes and explosion clouds. |
| Source `Area` | `box` | An area source: each release's particles placed at random in the box, here 2 m above the ground. |
| Source `Area`, `release` | its own block | The area releases every 4 h from 2 to 10 h with 60 particles, whatever the run-level release says. |
| Source `Two puffs`, `releases` | `[[1.5, 40], [7.25, 80]]` | Release times outright, fractional hours allowed: 40 particles at 01:30 and 80 at 07:15. |

### 03 Back trajectories and origin probabilities: [`03_back_trajectories.json`](specs/03_back_trajectories.json)

Where did the air at two monitors come from?

| Field | Value | Why |
|---|---|---|
| `direction` | `backward` | The sources become receptors and the release hours become arrival hours. |
| `release` | hours 11 to 23, every 6 h, 200 particles | Arrivals at 11, 17 and 23 h, counted back from `end_hour`, each followed back to hour 0. |
| `turbulence` | 1.0 | An ensemble of 200 members per arrival. With turbulence 0 there is one path per arrival and no origin products. |
| `height_m` | 3 and 500 | A ground-level monitor and an elevated one. |

Outputs: `*_origin.json` with, for each receptor and arrival hour, the origin probability for each hour before
arrival, the path probability, the time spent below the boundary-layer top (the footprint), the mean-wind
path and up to 300 member tracks. [`read_statistics_and_origin.py`](read_statistics_and_origin.py) prints the
most likely origin 6, 12 and 24 hours back.

### 04 Stacks of a gas with plume rise: [`04_stacks_gas.json`](specs/04_stacks_gas.json)

A power station and a flare emitting SO2, with receptors and air-quality statistics.

| Field | Value | Why |
|---|---|---|
| `release.interval_minutes` | 15 | Four sub-hourly releases per hour for a continuous plume. |
| `heat_mw` | 30, 30 and 5 | Briggs buoyant plume rise from each source's heat release. |
| `group` | `Power station` on both stacks | The two stacks share one set of per-source results. |
| `rates` | `{"SO2": 400}` | Each stack's own emission, kg/h; the flare's is 50. Without `rates` a source takes the pollutant's `rate` (100). |
| `units` | `kg` | Masses in kg; concentrations in kg/m³ in the grids, µg/m³ in the tables. |
| `dry_deposition` | `resistance` | HYSPLIT's resistance method for gases, with Wesely surface resistances from the WRF land use. |
| `molecular_weight` | 64 | g/mol. |
| `reactivity` | 0 | Wesely's f0: 0 for SO2, 1 for ozone. |
| `diffusivity_ratio` | 1.9 | D(H2O) / D(SO2). 0 computes it from the molecular weight. |
| `dry_henry` | 100000 | Effective Henry's constant for dry deposition, M/atm (SO2 dissolves and dissociates). |
| `henry` | 1.24 | Henry's constant for wet removal by rain, M/atm. |
| `by_source` | true | Results kept per source group: `concentration_by_source` in the netCDF. |
| `grid.spacing_deg` | 0.02 | About 2 km cells. |
| `grid.span_lat_deg`, `span_lon_deg` | 2, 2 | The grid's extent. |
| `grid.centre` | [24.4, 54.6] | Centred here, instead of the middle of the releases. |
| `grid.layer_tops_m` | [50, 200, 1000] | Three layers: 0 to 50 m (ground level), 50 to 200 m, 200 to 1000 m. |
| `grid.averaging_hours` | 1 | Hourly averages. |
| `grid.sample_start_hour`, `sample_stop_hour` | 1, 24 | Skip the first hour while the plume builds up. |
| `receptors` | Town, Village | Time series and statistics at these points (`*_receptors.csv`). |
| `aq.window_hours` | 8 | Rolling 8-hour averages for the statistics. |
| `aq.limit` | 350 | Count the averages above 350 µg/m³. |
| `aq.percentile` | 99.7 | The 99.7th percentile of the rolling averages. |

`*_statistics.nc` holds the highest hourly and rolling averages, the exceedance count and the percentile for
every cell and layer.

### 05 Sulphate chemistry and four pollutants: [`05_sulphate_chemistry.json`](specs/05_sulphate_chemistry.json)

A smelter emitting SO2, NOx and PM10, with SO2 converting to sulphate aerosol.

| Field | Value | Why |
|---|---|---|
| `units` | `t` | Tonnes. |
| `pollutants` | four | The most a run carries. |
| SO2 `dry_deposition` | `explicit`, `dry_velocity` 0.005 | A fixed deposition velocity, m/s. |
| SO4 `rate` | 0 | Not emitted: it only forms by conversion. |
| SO4 `bins` | `[[0.3, 40], [1.0, 60]]` | Two particle sizes (µm), 40 and 60 % of the mass. |
| SO4 `density`, `shape` | 1.8, 1.0 | g/cm³; a sphere. |
| SO4 `dry_deposition` | `settling` | Gravitational settling for its sizes. |
| SO4 `in_cloud`, `below_cloud` | 320000, 0.00005 | In-cloud scavenging ratio (L/L; a value below 1 is a rate in 1/s) and below-cloud rate (1/s), as HYSPLIT's defaults. |
| PM10 `shape` | -0.8 | Negative: Ganser's drag law for irregular grains, sphericity 0.8. |
| `conversions` | SO2 to SO4, 1 % per hour, `mass_factor` 1.5 | First-order conversion; 1 kg of SO2 makes 96/64 = 1.5 kg of sulphate. |
| `by_source` | false | One set of results for all sources, which saves memory on big grids. |
| `resuspension_factor_per_m` | 1e-6 | Deposited particles lifted back into the air by the wind (1/m). The grids gain `resuspended`. |
| `grid.averaging_hours` | 3 | Three-hour averages. |
| `aq.window_hours` | 24 | Daily rolling averages, with no limit or percentile. |

### 06 Radionuclides in becquerels: [`06_radionuclides.json`](specs/06_radionuclides.json)

| Field | Value | Why |
|---|---|---|
| `units` | `Bq` | Activity: rates in Bq/h, concentrations in Bq/m³, deposition in Bq/m². |
| `half_life_days` | 11000 (Cs-137), 8.02 (I-131) | Radioactive decay during transport. |
| I-131 `henry` | 3.0 | Wet removal of the gas. |
| Source `top_m` | 40 to 120 m | A vent release spread over a layer. |

### 07 Dust over the whole domain: [`07_dust_whole_domain.json`](specs/07_dust_whole_domain.json)

A Dispersion run with dust and no sources.

| Field | Value | Why |
|---|---|---|
| `dust.scheme` | `wrf` | The WRF run's own dust emission (`TOT_EDUST`), when WRF ran with a dust scheme. |
| `dust.box` | left out | The whole WRF domain. |
| `dust.scale` | 1.0 | Multiplies the emitted mass. |
| `dust.particles_per_hour` | 2000 | Particles released over the desert cells each hour. |
| `dust.start_hour`, `end_hour` | 0, 17 | The hours with dust emission. |
| Pollutant 1 | two bins, density 2.5 | Pollutant 1 carries the dust, so it needs particle sizes and a mass unit. |
| `grid.layer_tops_m` | [100, 1000, 3000] | Dust rises well above the ground layer. |

### 08 Dust in a box, plus a quarry: [`08_dust_box_and_sources.json`](specs/08_dust_box_and_sources.json)

| Field | Value | Why |
|---|---|---|
| `dust.box` | `[28, 33, 42, 48]` | Only the desert cells in southern Iraq and Kuwait. |
| `dust.scheme` | `filtered` | HYSPLIT's formula from the friction velocity, over filtered desert cells. |
| `dust.threshold_factor` | 1.2 | HYSPLIT's P10F: raises the friction velocity needed to lift dust by 20 %. |
| `dust.scale` | 0.5 | Halves the emitted mass. The run summary also gives the scale that would match the WRF run's own dust. |
| Source `Quarry` | `box` with `top_m` 20 | A volume source: an area that releases between the ground and 20 m. |
| Source `rates` | `{"PM10": 0.05}` | t/h. Dust and the quarry share pollutant PM10 and are kept apart by source group. |

The `hysplit` scheme, HYSPLIT's simplified one, appears in [`dust_schemes.py`](dust_schemes.py), which runs
all three schemes side by side.

### 09 Two days from two files: [`09_two_days_two_files.json`](specs/09_two_days_two_files.json)

| Field | Value | Why |
|---|---|---|
| `wrf_files` | two consecutive days | One 48-hour run. |
| `time_step_minutes` | 15 | A longer step for a longer, regional run. |
| `release` | every 2 h, `interval_minutes` 30 | `interval_minutes` divides the 120-minute window. |
| `units` | `g` | Grams. |
| `dry_deposition` | `none` | A gas with no deposition. |
| `grid.layer_tops_m` | [10, 100] | A shallow breathing-height layer and the layer above it. |
| `grid.averaging_hours` | 24 | Daily averages over `sample_start_hour` 0 to `sample_stop_hour` 48. |
| `aq.percentile` | 100 | The highest value, written as a percentile. |

### 10 to 18: incident scenarios

Described in the next section.

## Incident scenarios

These examples set up the source types in the rapid incident source-term database (scenario catalogue,
species and source defaults reviewed 26 November 2026) and the nuclear site screening list. They use the
databases' central screening values. Replace them with event information as it arrives, and follow official
source terms for nuclear and radiological releases.

| Scenario (database ID) | Example | How it is set up |
|---|---|---|
| Large tank fire (ON-TANK) | [10](specs/10_tank_fire.json) | Vertical line 500 to 2500 m (the database's 500 to 3000 m effective height); no `heat_mw`, so plume rise is not added to a height that already includes it |
| Refinery process fire (ON-PROCESS), platform fire (OFF-PLATFORM), warehouse fire (ON-WARE) | 10, with the source changed | Point or area source; `heat_mw` from burn rate × heat of combustion × convective fraction, or a vertical line when the plume height is known |
| Industrial explosion (EXP-UNK, EXP-FUEL, EXP-DUST) | [11](specs/11_explosion.json) | One puff at 03:00 (`releases`), vertical line from the ground to the cloud top (1500 m), particles with fine and coarse bins |
| Volcanic ash (VOL-ASH) | [12](specs/12_volcanic_ash.json) | Vertical line from 1 to 14 km, five ash size bins in one pollutant, SO2, HCl and HF |
| Wildfire with a moving front (WF-FOREST, WF-GRASS, WF-PEAT) | [13](specs/13_wildfire_front.json) | One area source per stage of the front, each with its own release hours, joined by `group` |
| Tanker fire drifting at sea (OFF-CRUDE) | [14](specs/14_ship_fire_moving.json) | One source per hourly position along the drift track, each releasing in its own hour, joined by `group`; `heat_mw` 1228 for plume rise |
| Nuclear power plant release (NUC-NPP) | [15](specs/15_reactor_release.json) | Unit release of 1 Bq/s per nuclide over 24 h, layer from the ground to 500 m, 48-hour run |
| Enrichment or fuel-cycle facility (UF6, HF, uranium aerosol) | [16](specs/16_enrichment_plant.json) | Building-sized volume source, HF gas and UO2F2 aerosol |
| Which sites could affect a city? | [17](specs/17_regional_receptor_screen.json) | Back trajectories from the city, 48 hours, 500 members per arrival |
| Idealised screening tracers (IDEAL_AIR, IDEAL_FINE, IDEAL_COARSE, IDEAL_DECAY) | [18](specs/18_idealised_tracers.json) | Four unit-rate tracers in one run |
| Construction site before fuel loading | 01 or 02 | Trajectories only (no dispersion block) |
| Radiological facility fire (NUC-FIRE) | 15 with a point source and `heat_mw` | As the reactor release, with the facility's nuclides |

### 10 Large tank fire

Central values from the database: crude oil burns at 0.045 kg/m²/s. A 2000 m² tank surface (about 50 m across)
burns 90 kg/s, or 324 t/h.

| Species | Factor | Rate in the spec |
|---|---|---|
| PM2.5 | 0.1 kg/kg fuel burned | 32.4 t/h |
| SO2 | sulphur 1.5 % × 1.9 kg SO2/kg S | 9.2 t/h |
| Passive gas | 1 t/h unit tracer | scale for CO (60 kg/t burned: × 19.4), NOx (3 kg/t: × 0.97), VOC (8 kg/t: × 2.6) and benzene |

The `Passive gas` pollutant stands for every gas that neither deposits nor reacts. Its concentrations scale
with the emission, so one unit-rate tracer gives CO, NOx, VOC and benzene by multiplying by each one's rate.
This keeps the run within four pollutants. Particle subsets such as black and organic carbon scale from
PM2.5 in the same way.

The run spans two WRF files (48 hours) so the 24-hour rolling averages are complete. `aq.limit` 15 is an
example daily limit for PM2.5.

### 11 Explosion

An explosion releases in minutes. The spec gives one release at 03:00 with 400 particles spread between the
ground and the 1500 m cloud top. Each release carries `rate × release.every_hours` (1 h here), so `rate` is the
puff's whole mass: 100 t of material × 3 % airborne = 3 t of PM10, a quarter of it fine (the `0.8` µm bin),
and 5 t of NOx from 100 t of ammonium nitrate at 5 %. `time_step_minutes` 5 resolves the first hour.

### 12 Volcanic ash

Plume top 14 km (convert the advisory's height above sea level to height above the vent). Mass eruption rate
8 × 10⁶ kg/s with a fine-ash fraction of 0.1 gives 2.88 × 10⁶ t/h of ash in the modelled sizes, released for
six hours. The five bins follow the database's ash species (0.6, 2, 6, 20 and 150 µm); the split between them
is an assumption to replace with the eruption's size distribution. `shape` -0.7 applies the Ganser drag law to
irregular ash. Grid layers every 3 km to 15 km give concentrations at flight levels. SO2, HCl and HF rates are
placeholders for measured gas fluxes.

### 13 Wildfire front

The front moves north-east in three stages: three thin boxes, each releasing in its own six hours, all in group
`Wildfire`. Forest fuel 15 t/ha × 60 % combustion completeness × 200 ha/h burned = 1800 t/h of dry matter:
PM2.5 at 12 kg/t is 21.6 t/h and CO at 90 kg/t is 162 t/h. The last stage burns at half that rate (its own
`rates`). The plume rises to 1500 m, then 1000 m as the fire weakens.

### 14 Tanker fire, drifting

A moving source is a set of sources, one per position, each releasing in its own hour. Burning area 1000 m² ×
0.045 kg/m²/s = 45 kg/s of crude. Heat for plume rise: 45 kg/s × 42 MJ/kg × 0.65 convective = 1228 MW. Rates:
PM2.5 16.2 t/h, SO2 7.7 t/h (2.5 % sulphur), CO 9.7 t/h. All positions share group `Ship fire`, so the
results show the ship's plume as one source.

### 15 Reactor release

Each nuclide is released at 1 Bq/s (3600 Bq/h) for 24 hours. Concentrations and deposition then scale with the
official source term: multiply by the release rate in Bq/s. The four slots hold Xe-133 (noble gas, no
deposition, 5.22-day half-life), I-131 as a gas (deposition velocity 0.01 m/s, Henry 0.08 M/atm), and Cs-137 and
Sr-90 as 0.7 µm particles with HYSPLIT's radionuclide deposition (0.001 m/s dry, 8 × 10⁻⁵ /s below-cloud).

Further nuclides of the same kind scale from these over a run of a few days: Cs-134 from Cs-137, and particulate
iodine from Cs-137. Nuclides whose half-life is close to the run length (I-133, 20.8 h; Te-132, 3.2 days) need
a slot of their own, in a second run if four are taken.

### 16 Enrichment plant

UF6 reacts with moist air to HF gas and uranyl fluoride (UO2F2) aerosol. The source is the process building as a
volume (a 500 m box, ground to 30 m). A fine grid (0.01°, about 1 km) and a 10 m ground layer resolve the near
field. A cold, dense release spreads along the ground in ways a passive-dispersion model does not represent:
use a dense-gas model for the first kilometre or so.

### 17 Receptor screening

Which of the region's facilities could affect a city in the next two days? Back trajectories from the city,
arriving at 23, 35 and 47 h, 500 members each. The origin probabilities in `*_origin.json` show which areas
the air passed over, and when.

### 18 Idealised tracers

Four unit-rate tracers (1 g/h) in one run: a passive gas, a fine particle (0.8 µm), a coarse particle (10 µm)
and a gas with a 6-hour half-life. Together they bracket how deposition and decay change a plume's footprint,
before a material or source term is known.

## Field index

Every field of the run spec, with the examples that use it. Defaults apply when a field is left out.

### Run

| Field | Meaning | Allowed values (default) | Examples |
|---|---|---|---|
| `spec_version` | Version of the spec format | 1 | all |
| `name` | Prefix of the output files | text (`run`) | all |
| `wrf_files` | WRF output, one file or consecutive files | paths | all; two files in 09, 10, 15, 17 |
| `hours` | Output hours from the first WRF time | 2 to the hours in the files | all |
| `direction` | Forward or backward in time | `forward`, `backward` (`forward`) | 02, 03, 17 |
| `time_step_minutes` | Maximum integration step | 60, 30, 20, 15, 10, 5 (10) | 02, 03, 04, 09, 11, 16 |
| `turbulence` | Scale of the random turbulent motion | 0 or more (1) | 01, 02, 03, 04, 17 |

### Release (`release`, and a source's own `release`)

| Field | Meaning | Allowed values (default) | Examples |
|---|---|---|---|
| `start_hour` | First release (backward: first arrival) | 0 to `hours` - 1 (0) | most |
| `end_hour` | Last release; backward runs count arrivals back from it | up to `hours` - 1 (the last hour) | most |
| `every_hours` | Hours between releases; also sets each release's mass | 1 or more (1) | most; 3 in 02, 6 in 01 and 03, 2 in 09, 12 in 17 |
| `interval_minutes` | Spread each release over sub-hourly times (forward) | 60, 30, 20, 15, 10, 5, dividing the window (60) | 02, 04, 05, 06, 09, 10, 12, 13, 14, 15, 16 |
| `particles` | Particles per source per release | 1 or more (100) | all |

### Sources (`sources[]`)

| Field | Meaning | Allowed values (default) | Examples |
|---|---|---|---|
| `name` | Name; also the source group unless `group` is given | text, unique | all |
| `lat`, `lon` | Position, degrees | inside the WRF domain | every point or line source: 01 to 06, 09 to 12, 14, 15, 17, 18 |
| `height_m` | Release height above ground, m (bottom of a line) | (10) | most |
| `top_m` | Top of a vertical line source, m | above `height_m` | 02, 06, 08, 10, 11, 12, 13, 15, 16 |
| `box` | Area source `[lat_min, lat_max, lon_min, lon_max]` | inside the domain | 02, 08, 13, 16 |
| `rates` | This source's mass per hour by pollutant name | pollutant names | 04, 08, 13 |
| `release` | This source's own release block | as `release` | 02, 13, 14 |
| `releases` | Release times outright, `[[hour, particles], ...]` | hours inside the run | 02, 11 |
| `group` | Shared per-source results | text (the name) | 04, 13, 14 |
| `heat_mw` | Heat release for buoyant plume rise, MW (forward) | 0 or more | 04, 05, 09, 14 |

### Dispersion (`dispersion`)

| Field | Meaning | Allowed values (default) | Examples |
|---|---|---|---|
| `units` | Mass unit of rates and results | `g`, `kg`, `t`, `Bq` (`kg`) | g: 09, 18; kg: 04, 16; t: 05, 07, 08, 10 to 14; Bq: 06, 15 |
| `pollutants` | Up to four pollutants | 1 to 4 | 04 to 16, 18 |
| `conversions` | First-order conversion between pollutants | list | 05 |
| `by_source` | Keep results per source group | true, false (true) | 04, 05, 08, 12 |
| `resuspension_factor_per_m` | Lift deposited particles back into the air, 1/m | 0 or more (0) | 05 |
| `grid` | The concentration grid | block | 04 to 16, 18 |
| `receptors` | Points with time series and statistics | list of `name`, `lat`, `lon` | 04, 05, 06, 07, 09, 10, 11, 13, 14, 15, 16 |
| `aq` | Statistics settings | block | 04, 05, 07, 09, 10, 13 |

### Pollutants (`dispersion.pollutants[]`)

| Field | Meaning | Allowed values (default) | Examples |
|---|---|---|---|
| `name` | Name, used by `rates` and `conversions` | text | all Dispersion examples |
| `rate` | Mass per hour per source | 0 or more (1) | all except 07 (dust); 0 (formed only by conversion) in 05 |
| `bins` | Particle sizes `[[diameter µm, mass %], ...]`; none = a gas | list | 05, 06, 07, 08, 10 to 16, 18 |
| `density` | Particle density, g/cm³ | above 0 (1) | 05, 06, 07, 08, 10 to 16, 18 |
| `shape` | Dynamic shape factor (1 sphere); negative: Ganser, sphericity \|shape\| | (1) | 05 (1 and -0.8), 07, 12 |
| `dry_deposition` | Dry deposition method | `none`, `explicit`, `settling`, `resistance` (`none`) | none: 09, 10, 13, 14, 15, 18; explicit: 05, 06, 11, 12, 15, 16; settling: 05 to 08, 10 to 14, 16, 18; resistance: 04, 10, 12, 14 |
| `dry_velocity` | Deposition velocity for `explicit`, m/s | (0) | 05, 06, 11, 12, 15, 16 |
| `henry` | Henry's constant for gas wet removal, M/atm | (0) | 04, 05, 06, 10, 12, 14, 15, 16 |
| `in_cloud` | Particle in-cloud scavenging: ratio (L/L) above 1, rate (1/s) below | (0) | 05, 06, 07, 10 to 16, 18 |
| `below_cloud` | Particle below-cloud scavenging rate, 1/s | (0) | 05, 06, 07, 10 to 16, 18 |
| `half_life_days` | Radioactive or first-order decay half-life, days | (0: none) | 06, 09, 15, 18 |
| `molecular_weight` | Gas molecular weight for `resistance`, g/mol | (0) | 04, 10, 12, 14 |
| `reactivity` | Wesely f0 for `resistance`, 0 to 1 | (0) | 04 |
| `diffusivity_ratio` | D(H2O) / D(gas) for `resistance`; 0 = from the molecular weight | (0) | 04 |
| `dry_henry` | Effective Henry's constant for `resistance`, M/atm; 0 = use `henry` | (0) | 04, 10, 12, 14 |

### Conversions (`dispersion.conversions[]`)

| Field | Meaning | Allowed values (default) | Examples |
|---|---|---|---|
| `from`, `to` | Pollutant names | names in `pollutants` | 05 |
| `rate_pct_per_hour` | Share of `from` converted each hour, % | (1) | 05 |
| `mass_factor` | Mass of `to` made per unit mass of `from` | (1) | 05 |

### Grid (`dispersion.grid`)

| Field | Meaning | Allowed values (default) | Examples |
|---|---|---|---|
| `spacing_deg` | Cell size, degrees | (0.05) | 04 to 16, 18 |
| `span_lat_deg`, `span_lon_deg` | Extent, degrees | (10, 10) | 04 to 16, 18 |
| `centre` | `[lat, lon]` | (the middle of the releases) | 04, 07, 08, 12, 13, 14, 15 |
| `layer_tops_m` | Tops of the layers, m above ground, ascending | ([100]) | all Dispersion examples; several layers in 04, 07, 09, 10, 12, 14, 16 |
| `averaging_hours` | Length of each average, hours | (1) | 1: 04, 08, 10, 11, 13 to 16, 18; 3: 05, 07, 12; 6: 06; 24: 09 |
| `sample_start_hour`, `sample_stop_hour` | Sampling window, hours | (0, the end) | 04, 09 |

### Receptors and statistics

| Field | Meaning | Allowed values (default) | Examples |
|---|---|---|---|
| `receptors[].name`, `lat`, `lon` | A receptor | inside the grid for results | 04, 05, 06, 07, 09, 10, 11, 13, 14, 15, 16 |
| `aq.window_hours` | Rolling-average window for the statistics, hours | (the averaging period) | 04, 05, 07, 09, 10, 13 |
| `aq.limit` | Limit value in display units; exceedances are counted | none | 04, 07, 09, 10, 13 |
| `aq.percentile` | Percentile of the rolling averages | none | 04, 09 |

### Dust (`dust`)

| Field | Meaning | Allowed values (default) | Examples |
|---|---|---|---|
| `box` | Area of desert cells that emit | (the whole domain) | 08 |
| `scheme` | Dust emission scheme | `wrf`, `filtered`, `hysplit` (`wrf`) | wrf: 07; filtered: 08; all three: `dust_schemes.py` |
| `scale` | Multiplies the emitted mass | (1) | 07, 08 |
| `threshold_factor` | HYSPLIT's P10F on the threshold friction velocity | (1) | 08, `dust_schemes.py` |
| `particles_per_hour` | Particles released each hour | 1 or more (1000) | 07, 08 |
| `start_hour`, `end_hour` | Hours of emission | (0, the last hour) | 07, 08 |

## Python scripts

| Script | What it shows |
|---|---|
| [`run_examples.py`](run_examples.py) | Check and run every spec here on your WRF files |
| [`run_spec.sh`](run_spec.sh) | The command line from a shell script: check, run, read `result.json` |
| [`sweep_stack_height.py`](sweep_stack_height.py) | A parameter sweep built in code from [`point_source.json`](point_source.json) |
| [`dust_schemes.py`](dust_schemes.py) | The same dust run under each scheme and two threshold factors |
| [`read_results.py`](read_results.py) | Where and when the ground-level concentration peaked, from the netCDF grids |
| [`read_statistics_and_origin.py`](read_statistics_and_origin.py) | The grid statistics of a Dispersion run, or the origin products of a backward run |

Ensembles for the databases' uncertainty ranges follow the sweep's pattern. Scale the source strength (0.3×,
1×, 3×) after the run, since concentrations are proportional to it. Run plume height, timing and particle-size
variants separately, and run each meteorological member as its own `wrf_files`.

## Limits

- **Four pollutants per run.** Scale passive gases from a unit tracer, and particle subsets from their parent
  size class. Otherwise split the species over two runs.
- **Constant rates within a release block.** A rate that changes over time is a sequence of sources, each with
  its own release hours and `rates` (examples 13 and 14).
- **Passive dispersion only.** Dense or cold gases, catastrophic pressure releases and the near field of a
  building are outside the model.
- **No chemistry beyond first-order conversion** and no dose. Radiological results are in Bq/m³ and Bq/m²,
  for a dose system to take.
- **Moving and spreading sources** are sequences of fixed sources (examples 13 and 14).
