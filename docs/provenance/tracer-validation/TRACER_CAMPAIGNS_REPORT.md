# track-core and HYSPLIT against twelve tracer campaigns

2 November 2026. A model-against-measurement comparison of the track-core Lagrangian particle dispersion
model and NOAA HYSPLIT v5.2.2 (Draxler and Hess 1998; Stein et al. 2015) on twelve tracer field campaigns,
from 50 m to 3000 km. Both models run on the same meteorology with the same releases, and both are scored
against each campaign's own measurements. The full validation report, including the analytical verification
and the model-to-model equivalence suite, is [REPORT.md](REPORT.md); this report repeats what a reader needs
to follow the campaign comparison on its own.

## Summary

- **Long range (eight campaigns, 10 to 3000 km on gridded meteorology).** The two models score alike. On six
  of the eight the DATEM RANK (0 to 4) is within 0.15 between them. track-core is clearly ahead on ANATEX (1.98
  against 1.55), where HYSPLIT runs about 2.5 times low on all three tracers and track-core is nearly unbiased.
  HYSPLIT is ahead on SRP76 (1.44 against 1.15), where both overpredict.
- **The meteorology sets the level of both models.** Campaigns on fine WRF meteorology (CAPTEX) score 2.5
  to 3.0. Those on 2.5° reanalysis (INEL74, SRP76), or where the meteorology misses a low-level jet (OKC80),
  score 1.2 to 1.6 for both models.
- **Short range, passive surface releases (Prairie Grass, Sagebrush, Lillestrøm, Copenhagen).** track-core
  needs its 1 s step floor near the source. As shipped since 2 December 2026 (the 1 s floor, with
  concentration scored at every vertical sub-step), track-core matches HYSPLIT on Sagebrush (RANK 1.69 against
  1.66) with the higher correlation, is the closer of the two at Prairie Grass's 50 m arc, and on
  Copenhagen equals HYSPLIT's FAC2 (0.87) with the smaller bias (FB −0.28 against −0.33). Both models
  underpredict Lillestrøm and Sagebrush.
- **Buoyant power-plant stacks (Indianapolis, Kincaid).** With the original 60 s floor track-core's arc
  maxima are 5 to 13 times too high (FB +1.47 and +1.74, against HYSPLIT's +0.41 and +0.14), while its
  crosswind-integrated concentration is as good as HYSPLIT's. The cause was numerical. The 1 s floor
  brings the bias to +0.21 at Indianapolis and +0.90 at Kincaid; scoring at every sub-step brings it to
  −0.18 and +0.08, with FAC2 0.23 and 0.36 against HYSPLIT's 0.17 and 0.14. A small residual at Kincaid
  follows the plume-rise difference.

![HYSPLIT and track-core against tracer measurements](results/fig/campaigns_summary.png)

*Fractional bias (left; the dashed lines mark a factor of 2) and FAC2 (right) for every campaign, HYSPLIT
in blue and track-core in red. Rows labelled "track-core as shipped" run track-core as it is since 2 December
2026: a 1 s minimum time step, with concentration scored at every vertical sub-step. The others use the
original 60 s floor and end-of-step scoring.*

## 1. The models

| | HYSPLIT v5.2.2 | track-core |
| --- | --- | --- |
| Type | Lagrangian particle model, NOAA ARL | Lagrangian particle model, Numba-compiled Python |
| Meteorology | ARL-format files (converted from WRF by `arw2arl`, or NOAA's archived ARL files) | Native `wrfout`, or the same ARL files through the readers in section 3 |
| Boundary-layer turbulence | Kantha-Clayson (`KBLT=2`) where flux fields exist; on NARR, which has none, HYSPLIT uses its TKE scheme | Kantha-Clayson variances, Langevin vertical velocity with drift; entrainment zone 0.2 zi deep; mixing depth at least 200 m |
| Time step | 1 minute (`DELT=1`) at short range; HYSPLIT's own choice at long range | 0.75 of a grid cell at the local wind, between a floor (1 s since 2 December 2026, 60 s before; `TRACK_CORE_DT_MIN`) and 10 minutes |
| Concentration | Particle mass in the grid cell and layer, each time step | Particle mass × time in the cell and layer of each vertical sub-step (since 2 December 2026; before, at the end of each step) |
| Plume rise | Briggs, from the heat release in EMITIMES | Briggs, from the heat release (`heat_mw`) |
| Ensembles | 2 to 4 runs per campaign with different random numbers; the scores are of the run mean | as HYSPLIT |

The floor and the scoring are numerics only. They leave track-core's physics unchanged. On long-range grids
the cell size keeps the step above 60 s, so the two floors give the same scores (REPORT.md section 8;
METREX, the finest grid here, scores RANK 1.75 at 1 s against 1.74 at 60 s); the long-range campaigns were
not rerun with sub-step scoring. The results below give the original and the shipped configuration where
they differ.

## 2. The campaigns

| Campaign | Year | Release | Tracer | Distance | Samples | Data source |
| --- | --- | --- | --- | --- | --- | --- |
| Prairie Grass | 1956 | 0.46 m, 10 min, O'Neill, Nebraska; 62 runs | SO₂ | 50, 200, 800 m arcs | 10-minute arc samples at 1.5 m | campaign data set |
| Lillestrøm | 1987 | 36 m mast, near Oslo, winter, stable; 7 experiments | SF₆ | 0.1 to 0.9 km | arc statistics, 20 arcs | Model Validation Kit |
| Copenhagen | 1978–79 | 115 m tower, neutral to unstable; 9 experiments | SF₆ | 2 to 6 km | arc statistics, 23 arcs | Model Validation Kit |
| Indianapolis | 1985 | 83.8 m power-plant stack, urban; 167 hours | SF₆ | 0.25 to 12 km | hourly arc statistics | Model Validation Kit |
| Kincaid | 1980–81 | 187 m power-plant stack, rural Illinois; 129 hours | SF₆ | 0.5 to 50 km | hourly arc maxima | Model Validation Kit |
| Sagebrush phase 1 | 2013 | 1.5 m, Idaho National Laboratory; 5 tests | SF₆ | 0.2 to 3.2 km | 10-minute bags, averaged to hours | Finn et al. (2015) |
| SRP76 | 1975–77 | 62 m, Savannah River Plant, routine emission | ⁸⁵Kr | 30 to 150 km | weekly, some twice daily | DATEM |
| METREX | 1984 | 30 m and 2 m, round Washington DC, every 36 h | PMCH, PDCH | 10 to 60 km | 8-hour and monthly | DATEM |
| CAPTEX | 1983 | Dayton, Ohio and Sudbury, Ontario; 7 releases | PDCH | 300 to 1100 km | 3- and 6-hour | DATEM |
| ACURATE | 1982–83 | 60 m, Savannah River Plant, routine emission | ⁸⁵Kr | 300 to 1000 km | 12- and 24-hour at 5 sites | DATEM |
| OKC80 | 1980 | 10 m, Norman, Oklahoma, one 3-hour release | PMCH, PDCH | 600 km arc | 3-hour | DATEM |
| INEL74 | 1974 | 76 m, Idaho National Engineering Laboratory | ⁸⁵Kr | 1100 to 1500 km | 10-hour at 11 sites | DATEM |
| ETEX-1 | 1994 | Monterfil, Brittany, one release of 11 h 50 min | PMCH | to 2000 km | 3-hour at 159 sites | DATEM |
| ANATEX | 1987 | Glasgow, Montana and St Cloud, Minnesota, every 2.5 days, January to March | PTCH, PDCH, PMCH | to 3000 km | 24-hour at 77 sites | DATEM |

DATEM is NOAA ARL's Data Archive of Tracer Experiments and Meteorology (Draxler et al. 2001). The Model
Validation Kit is the European harmonisation initiative's collection of short-range data sets (Olesen 2005),
which gives arc statistics already reduced from the sampler data.

## 3. Meteorology

| Campaign | Meteorology | Read by track-core through |
| --- | --- | --- |
| Prairie Grass, the Model Validation Kit, Sagebrush | The campaign's own tower data, one horizontally uniform column per hour, built into a WRF file by `pg2wrf` and into ARL by `arw2arl` for HYSPLIT | the WRF file directly |
| CAPTEX | NOAA's WRF runs (AER 10 km for six releases; the 27 km tutorial run for release 2) | `captex/arl.py` |
| ETEX-1 | NOAA's CFSR 0.5° | `etex/cfsr.py` |
| OKC80, ANATEX, ACURATE | NOAA's archived NARR, 32 km, 3-hourly | `datem/narr.py` |
| INEL74, SRP76 | NCEP/NCAR reanalysis, 2.5°, 6-hourly (NARR starts in 1979) | `etex/cfsr.py` |
| METREX | NOAA's archived 4 km MM5 for 1984 | `datem/mm5.py` |

Both models read the same files. ACURATE's 20 months of NARR are cropped to 28–45° N, 90–68° W
(`datem/crop_arl.py`); HYSPLIT gives identical trajectories on the full and cropped files. Every download is
checked against the archive's MD5 listing.

## 4. Method

### 4.1 Scoring

Two kinds of score, depending on what the campaign provides:

- **Paired** (CAPTEX, ETEX, the DATEM campaigns, Sagebrush). Each measurement is paired with the modelled
  concentration at the sampler, interpolated bilinearly in the lowest layer and averaged over the sample's
  period, as DATEM's `c2datem` does. The statistics are HYSPLIT's own `statmain`, so the scores are
  comparable with NOAA's published DATEM results. Every pair counts, including those where both are zero.
- **Arc** (Prairie Grass and the Model Validation Kit). Per unit emission, along each sampling arc: the
  crosswind-integrated concentration (CY), the lateral spread (σy) and the arc maximum. The model's arc
  maximum is the largest value of the profile averaged over a quarter of σy, since single grid cells carry
  particle noise.

### 4.2 Metrics

| Metric | Definition | Range (perfect) | What it measures |
| --- | --- | --- | --- |
| FB, fractional bias | 2 (C̄ − M̄) / (C̄ + M̄) | −2 to 2 (0) | over- (positive) or underprediction. ±0.67 is a factor of 2; ±1.0 a factor of 3; ±1.5 a factor of 7 |
| FAC2 | share of pairs with C/M between 1/2 and 2 | 0 to 1 (1) | point-by-point agreement in magnitude |
| R | Pearson correlation | −1 to 1 (1) | whether high and low values occur at the same places and times |
| FMS, figure of merit in space | 100 × pairs with tracer in both / pairs with tracer in either | 0 to 100 % (100) | overlap of the modelled and measured plumes |
| KS | 100 × the largest difference between the two cumulative distributions | 0 to 100 % (0) | whether the model reproduces the spread of values, unpaired |
| **RANK** | R² + (1 − \|FB\|/2) + FMS/100 + (1 − KS/100) | 0 to 4 (4) | DATEM's combined score |

C is the modelled and M the measured concentration. NOAA reports HYSPLIT RANKs of 2.34 to 2.51 on CAPTEX
and 2.22 on ETEX (NOAA ARL 2026).

**Reading the scores.** Absolute values depend on the campaign: its distance, sampling time and
meteorology. Compare the two models on the same campaign. In paired long-range scoring, small errors of
timing or position move values out of a factor of 2, so FAC2 is low for every model there; Chang and
Hanna's (2004) acceptance criteria (FAC2 ≥ 0.5, |FB| ≤ 0.3) come from short-range studies and do not
transfer to paired long-range scores. Runs of the same model differ by under 0.1 in RANK, so differences
below that are noise.

### 4.3 Set-up

- **Short range.** Each case or hour gets steady meteorology from the measured u*, Monin-Obukhov length,
  mixing height and winds. Both models release 1 g/s continuously, long enough for the plume to cross the
  farthest arc before sampling starts. HYSPLIT: `KMIXD=0`, `KBLT=2`, `DELT=1` minute, `KMIX0=200` m.
  track-core: shipped settings, and a second run with the 1 s floor where noted.
- **Buoyant stacks.** Indianapolis's heat release is the kit's buoyancy flux divided by 8.8. Kincaid's
  comes from the kit's stack-gas temperature and exit velocity with the 9 m stack diameter.
- **Long range.** DATEM's emission files; releases grouped into 12- or 24-hour blocks where emission is
  continuous (ACURATE, INEL74, SRP76); 1000 to 50 000 particles per release depending on the campaign.

### 4.4 Exclusions and data handling

- Lillestrøm's last period (u* 0, L −9999) is excluded.
- Indianapolis and Kincaid hours below the kit's quality flag 2 are excluded.
- OKC80's 100 km samples (45 minutes) are shorter than the 3-hour averaging and are not scored.
- SRP76 writes 1 April 1976 as day 32 of March and midnight as hour 24; both roll over. SRP76's second
  tracer series has its emission scaled from the first, so its absolute bias is uncertain.
- ANATEX's first 24-hour sample begins before each release; the period containing the release is scored.
- Sagebrush's 10-minute bags are averaged to hours (all six present) to match hourly meteorology.

## 5. Results

| Campaign | Range | Meteorology | n | FB HYSPLIT / track-core | FAC2 HYSPLIT / track-core | R HYSPLIT / track-core | RANK HYSPLIT / track-core |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Prairie Grass, 50 m arc (as shipped) | 50 m | tower profiles | 62 | −1.55 / −0.67 | 0.00 / 0.45 | | |
| Prairie Grass, 200 m arc (as shipped) | 200 m | tower profiles | 62 | −0.91 / −1.02 | 0.27 / 0.08 | | |
| Prairie Grass, 800 m arc (as shipped) | 800 m | tower profiles | 62 | −0.88 / −1.19 | 0.35 / 0.26 | | |
| Lillestrøm, CY | 0.1–0.9 km | tower | 20 | −0.59 / −0.70 | 0.20 / 0.30 | 0.23 / 0.27 | |
| Lillestrøm, CY (as shipped) | | | 20 | −0.59 / −0.68 | 0.20 / 0.25 | 0.23 / 0.33 | |
| Copenhagen, CY | 2–6 km | tower | 23 | −0.33 / −0.26 | 0.87 / 0.96 | 0.75 / 0.87 | |
| Copenhagen, CY (as shipped) | | | 23 | −0.33 / −0.28 | 0.87 / 0.87 | 0.75 / 0.85 | |
| Indianapolis, CY | 0.25–12 km | tower | 724 | −0.53 / −0.38 | 0.32 / 0.25 | 0.16 / 0.16 | |
| Indianapolis, CY (as shipped) | | | 724 | −0.53 / −0.39 | 0.32 / 0.35 | 0.16 / 0.13 | |
| Indianapolis, arc maximum | 0.25–12 km | tower | 1190 | +0.41 / **+1.47** | 0.17 / 0.04 | 0.15 / 0.09 | |
| Indianapolis, arc maximum (as shipped) | | | 1190 | +0.41 / −0.18 | 0.17 / 0.23 | 0.15 / 0.22 | |
| Kincaid, arc maximum | 0.5–50 km | tower | 539 | +0.14 / **+1.74** | 0.14 / 0.11 | −0.11 / 0.08 | |
| Kincaid, arc maximum (as shipped) | | | 539 | +0.14 / +0.08 | 0.14 / 0.36 | −0.11 / −0.03 | |
| Sagebrush | 0.2–3.2 km | tower, hourly | 1045 | −0.63 / −0.94 | 0.13 / 0.02 | 0.39 / 0.47 | 1.66 / 0.97 |
| Sagebrush (as shipped) | | | 1045 | −0.63 / −1.13 | 0.13 / 0.09 | 0.39 / 0.49 | 1.66 / 1.69 |
| SRP76 (2 series) | 30–150 km | reanalysis 2.5° | 2638 | +0.90 / +1.27 | 0.10 / 0.07 | 0.21 / 0.07 | 1.44 / 1.15 |
| METREX (2 tracers) | 10–60 km | MM5 4 km | 6136 | −0.04 / −0.08 | 0.05 / 0.05 | 0.14 / 0.15 | 1.76 / 1.74 |
| CAPTEX release 2 | 300–1100 km | WRF 27 km | 382 | +0.39 / +0.45 | 0.24 / 0.20 | 0.81 / 0.79 | 2.95 / 2.86 |
| CAPTEX, 6 releases | 300–1100 km | WRF 10 km | 2154 | −0.04 / +0.20 | 0.13 / 0.11 | 0.63 / 0.60 | 2.67 / 2.52 |
| ACURATE | 300–1000 km | NARR 32 km | 3827 | −0.17 / −0.00 | 0.07 / 0.06 | 0.35 / 0.32 | 1.91 / 1.94 |
| OKC80 (2 tracers) | 600 km | NARR 32 km | 1183 | −1.47 / −1.57 | 0.00 / 0.01 | −0.02 / −0.01 | 1.18 / 1.21 |
| INEL74 | 1100–1500 km | reanalysis 2.5° | 1269 | +1.07 / +0.90 | 0.07 / 0.03 | 0.00 / 0.03 | 1.55 / 1.46 |
| ETEX-1 | to 2000 km | CFSR 0.5° | 3083 | +1.53 / +1.22 | 0.15 / 0.11 | 0.57 / 0.50 | 2.01 / 2.02 |
| ANATEX (3 tracers) | to 3000 km | NARR 32 km | 16466 | −0.97 / +0.21 | 0.08 / 0.09 | 0.12 / 0.21 | **1.55 / 1.98** |

n is the number of arcs (arc scores) or sampler pairs (paired scores). Multi-tracer RANKs pool all tracers.

### 5.1 Short range

**Prairie Grass** (50 to 800 m). Both models underpredict the crosswind integral on every arc. A particle
crosses the inner arcs in less than a minute, so a one-minute step decides the result there: HYSPLIT, on
its 1-minute step, is 7 times low at 50 m (FB −1.55, no arc within a factor of 2), while track-core with the
1 s floor is within a factor of 2 on 44 % of arcs. At 200 and 800 m HYSPLIT is somewhat closer. Both put
the near-source plume too deep, by 60 % (track-core) and 100 % (HYSPLIT) in mean plume height at the 100 m
towers.

**Sagebrush** (0.2 to 3.2 km, 1045 sampler-hours). With the original 60 s floor track-core jumps over the near
arcs and sees the plume at few samplers (FMS 12 %, against HYSPLIT's 42 %), giving RANK 0.97. With the
1 s floor it reaches 1.65, level with HYSPLIT's 1.66, with the higher correlation (0.55 against 0.39) and
the larger underprediction (FB −1.23 against −0.63); scored at every sub-step, 1.69 (FB −1.13, R 0.49). Hourly meteorology cannot carry the 10-minute
meander of the light-wind tests, which limits both models.

**Lillestrøm** (0.1 to 0.9 km, stable winter). Both models underpredict the crosswind integral by about a
factor of 2 (FB −0.59 and −0.70) with FAC2 of 0.20 to 0.30. The 1 s floor and sub-step scoring change
little.

**Copenhagen** (2 to 6 km, from a 115 m tower). The best-performing campaign for both models. With the
original 60 s floor track-core has FB −0.26, FAC2 0.96 and r 0.87; HYSPLIT −0.33, 0.87 and 0.75. The 1 s floor
alone, with end-of-step scoring, lowered track-core's FAC2 to 0.70 and its FB to −0.42, in the scored 0 to
10 m layer only (`mvk/copenhagen_floor.py`: every layer above it is the same at floors from 60 to 1 s). The
cause was the scoring: each step's whole time went to the layer where the step ended, and near the ground,
where the wind is slow and changes fast with height, steps are long and often end above 10 m. Scored at
every sub-step (as shipped), track-core has FB −0.28, FAC2 0.87 and r 0.85. REPORT.md section 8.3 gives the
tests that found this. Both models underpredict by about a factor of 1.3.

**Indianapolis and Kincaid** (buoyant stacks). track-core's crosswind integral at Indianapolis is as good as
HYSPLIT's (FB −0.38 against −0.53), so the amount of tracer reaching the ground across the arc is right.
With the original 60 s floor its arc maxima are far too high: FB +1.47 at Indianapolis and +1.74 at
Kincaid, 5 to 13 times the measured values, and its plumes are narrower than HYSPLIT's (Indianapolis σy
FB −0.19 against +0.30). The ground-level field is a set of streaks one or two cells wide, because
particles coming down from the plume cross the lowest layers in a few long steps.

The 1 s floor removes most of the error, and scoring at every sub-step most of the rest. The arc-maximum
bias falls to +0.21 at Indianapolis and +0.90 at Kincaid at 1 s, and to −0.18 and +0.08 as shipped; FAC2 is
0.23 and 0.36 as shipped, above HYSPLIT's 0.17 and 0.14; NMSE falls from 36.6 to 2.3 and from 281 to 3.2
(HYSPLIT 10.6 and 7.5). Indianapolis's σy becomes slightly wide (FB +0.49), like HYSPLIT's (+0.30).

Plume rise was the first suspect, after the first Indianapolis hour gave HYSPLIT 702 m against track-core's
375 m. `mvk/plume_rise_compare.py` compares the final rise for all 296 cases (results in
`results/mvk_plume_rise.csv`). That first hour is an outlier. In stable hours track-core's plume rises
higher than HYSPLIT's (median ratio HYSPLIT to track-core 0.83 at Indianapolis); in unstable hours HYSPLIT's
rises higher (1.29 at Indianapolis, 1.50 at Kincaid). With the 60 s floor the rise difference barely
tracks the error (Spearman +0.18 and −0.01). At Kincaid it tracks what remains:

| HYSPLIT rise ÷ track-core rise | Kincaid arcs | track-core FB, 1 s end of step | track-core FB, as shipped | HYSPLIT FB |
| --- | --- | --- | --- | --- |
| below 0.8 | 73 | +0.19 | −0.25 | +0.73 |
| 0.8 to 1.25 | 130 | +0.16 | −0.38 | +0.32 |
| 1.25 to 2 | 153 | +0.61 | +0.08 | +0.48 |
| above 2 | 183 | +1.31 | +0.38 | −1.14 |

The large residual that end-of-step scoring left on the high-rise hours was mostly that scoring. As shipped
track-core is a little low where its rise is the higher and a little high where HYSPLIT's is much higher, the
pattern a rise difference would give. Where HYSPLIT's rise is more than twice track-core's it is often exactly
twice the mixing depth, HYSPLIT's cap, and HYSPLIT then underpredicts. The measurements lie between the two
models on those hours, so copying HYSPLIT's rise is not supported. Correlations stay near zero for both
models on both campaigns.

### 5.2 Long range

**CAPTEX and ETEX-1.** Covered in detail in REPORT.md sections 7 and 8. On CAPTEX's six releases the
paired RANK difference (−0.15, 95 % interval −0.28 to +0.05) is not significant; on ETEX-1 the two models
tie (2.01 and 2.02). Both overpredict ETEX strongly near the source on the 0.5° meteorology.

**ANATEX** (to 3000 km, three tracers, 16 466 pairs). track-core's clearest lead. HYSPLIT is low on all three
tracers (FB −0.86 to −1.34); track-core is close to unbiased overall (+0.21), and its RANK is higher on every
tracer: 2.43 against 1.76 for PTCH from Glasgow, 1.79 against 1.67 for PDCH and 1.63 against 1.13 for
PMCH. The cause of HYSPLIT's low bias here has not been investigated; one candidate is the different
turbulence scheme HYSPLIT selects on NARR.

**ACURATE** (300 to 1000 km, 3827 pairs). The models tie: RANK 1.91 and 1.94, both with small bias (−0.17
and −0.00) and correlations of 0.35 and 0.32.

**METREX** (10 to 60 km, 4 km MM5, 6136 pairs). The models tie again: pooled RANK 1.76 and 1.74, FB −0.04
and −0.08. The 30 m PMCH release scores higher for both (2.05 and 2.07) than the 2 m PDCH release (1.61 and
1.57).

**OKC80** (600 km arc). Both models score poorly and almost identically (RANK 1.18 and 1.21, FB −1.47 and
−1.57, R about zero). The measured plume crossed the arc in the 08:00 UTC period on 9 July 1980, carrying
60 % of all the measured tracer; both models put it there one 3-hour period later. The measured transit
speed, 12 to 17 m/s, points to a nocturnal low-level jet that the 32 km NARR winds make too slow. The two
models' arc totals agree period by period, so the timing error belongs to the meteorology.

**INEL74** (1100 to 1500 km, 2.5° reanalysis). Both overpredict by a factor of 2.5 to 3 (FB +1.07 and
+0.90) with no correlation (0.00 and 0.03). On 250 km meteorology over this distance the plume's path is
largely unresolved; the campaign tests the meteorology more than either model.

**SRP76** (30 to 150 km, 2.5° reanalysis). HYSPLIT is ahead (RANK 1.44 against 1.15). Both overpredict,
track-core more (FB +1.27 against +0.90), and HYSPLIT's correlation is higher (0.21 against 0.07). The
meteorology's grid cell is larger than the whole sampling network.

## 6. Conclusions

1. **On gridded meteorology at long range, track-core performs as HYSPLIT does.** Across eight
   campaigns the RANKs agree within 0.15 on six, track-core leads clearly on one (ANATEX) and HYSPLIT on one
   (SRP76, on 2.5° meteorology).
2. **The meteorology limits both models more than the differences between them.** Coarse or old
   meteorology lowers both models together.
3. **Near-surface releases at short range need track-core's 1 s step floor,** the default since 2 December
   2026. With it track-core matches or beats HYSPLIT close to the source; with the original 60 s floor it
   misses the nearest samplers.
4. **Ground-level values need concentration scored at every vertical sub-step,** also the default since
   2 December 2026. With end-of-step scoring the 1 s floor lost a fifth of the bottom layer's mass in strong
   near-ground shear (Copenhagen) and left stack maxima high (Kincaid +0.90).
5. **As shipped, ground-level maxima from tall stacks are within 20 %** (FB −0.18 at Indianapolis and +0.08
   at Kincaid), where the original configuration was 5 to 13 times high. Elsewhere at short range the two
   models trade places by campaign and arc: track-core leads at Prairie Grass's 50 m arc and on Sagebrush's
   RANK and correlation, HYSPLIT at the 200 and 800 m arcs and on Sagebrush's bias.

## 7. Limitations

- **Meteorology.** Six campaigns use 32 km NARR or 2.5° reanalysis; short-range campaigns use one tower
  column per hour with no spatial variation, and Sagebrush loses its 10-minute changes.
- **Small ensembles.** Two to four runs per model. Members differ by under 0.1 in RANK.
- **No confidence intervals** for the campaigns added here; CAPTEX and ETEX have bootstrap intervals in
  REPORT.md.
- **Arc statistics from the Model Validation Kit** are the kit's own reductions of the sampler data; the
  models' arc values follow the same definitions but on gridded concentration.
- **HYSPLIT's turbulence differs by meteorology:** Kantha-Clayson where flux fields exist, TKE on NARR. Some
  campaign-to-campaign differences between the models may come from that.

## 8. Further work

1. **Convective plume rise** for the small residual Kincaid bias (section 5.1).
2. **Long range as shipped:** rerun CAPTEX, ETEX and the DATEM campaigns with sub-step scoring.
3. **Copenhagen:** the cause of the underprediction both models share (about a factor of 1.3).
4. **HYSPLIT's low bias on ANATEX:** test whether it follows from the TKE scheme it uses on NARR.
5. **Bootstrap intervals** for the new campaigns, as for CAPTEX and ETEX.
6. **Finer meteorology** for OKC80 and the reanalysis campaigns, to separate model error from
   meteorological error.

## 9. Reproducing the results

The scripts are in `validation/`. Meteorology and run directories are written under `data/validation/`
(about 30 GB of meteorology, not versioned).

```bash
.venv/bin/python validation/datem/fetch_met.py okc80 anatex acurate metrex inel74 srp76
```

```bash
.venv/bin/python validation/datem/run_datem.py run okc80
```

```bash
.venv/bin/python validation/datem/run_datem.py stats okc80
```

```bash
.venv/bin/python validation/mvk/run_mvk.py met copenhagen
```

```bash
.venv/bin/python validation/mvk/run_mvk.py run copenhagen
```

```bash
.venv/bin/python validation/mvk/run_mvk.py run1s copenhagen
```

```bash
.venv/bin/python validation/mvk/run_mvk.py stats copenhagen
```

```bash
.venv/bin/python validation/mvk/copenhagen_floor.py run cph_790706 60 30 10 3 1
```

```bash
.venv/bin/python validation/mvk/copenhagen_floor.py show cph_790706
```

```bash
.venv/bin/python validation/verification/surface_layer_floor.py 60
```

```bash
.venv/bin/python validation/verification/surface_layer_floor.py 1
```

```bash
.venv/bin/python validation/verification/surface_layer_floor.py 1 ss
```

```bash
.venv/bin/python validation/mvk/copenhagen_shear.py run cph_790706
```

```bash
.venv/bin/python validation/sagebrush/run_psb1.py run
```

```bash
.venv/bin/python validation/campaigns_summary.py
```

`run` keeps track-core on the original 60 s floor with end-of-step scoring, so it reproduces the "al" scores;
`run1` (Model Validation Kit, Sagebrush, DATEM) the 1 s floor with end-of-step scoring ("al1"); `run1s`
(Model Validation Kit, Sagebrush) runs track-core as shipped since 2 December 2026 ("al1s"). Prairie Grass's
`run_mine.py --dt-min 1 --substep-sample` is the shipped configuration. The scores are in
`validation/results/` (`datem_*.json`, `mvk_*.json`, `sagebrush.json`, `campaigns_summary.json`).

## References

Chang, J.C. and Hanna, S.R. (2004) 'Air quality model performance evaluation', *Meteorology and
Atmospheric Physics*, 87, pp. 167–196.

Draxler, R.R. and Hess, G.D. (1998) 'An overview of the HYSPLIT_4 modelling system for trajectories,
dispersion and deposition', *Australian Meteorological Magazine*, 47, pp. 295–308.

Draxler, R.R., Heffter, J.L. and Rolph, G.D. (2001) *DATEM: Data Archive of Tracer Experiments and
Meteorology*. Silver Spring, MD: NOAA Air Resources Laboratory. Available at:
https://www.arl.noaa.gov/research/dispersion/datem/ (Accessed: 16 October 2026).

Finn, D. et al. (2015) *Project Sagebrush phase 1*. NOAA Technical Memorandum OAR ARL-268. College Park, MD: NOAA Air
Resources Laboratory.

NOAA ARL (Air Resources Laboratory) (2026) *HYSPLIT evaluation results using DATEM*. Available at:
http://web.archive.org/web/2026/https://www.arl.noaa.gov/hysplit/datem-tracer-evaluation/hysplit-evaluation-results-using-datem/ (Wayback Machine copy, accessed: 16 October 2026).

Olesen, H.R. (2005) *User's guide to the Model Validation Kit*. Research Notes from NERI No. 226.
Roskilde: National Environmental Research Institute, Denmark. Kit available at: https://www.harmo.org/kit/.

Stein, A.F., Draxler, R.R., Rolph, G.D., Stunder, B.J.B., Cohen, M.D. and Ngan, F. (2015) 'NOAA's HYSPLIT
atmospheric transport and dispersion modeling system', *Bulletin of the American Meteorological Society*,
96, pp. 2059–2077.

Data: NOAA ARL meteorological archives (https://www.ready.noaa.gov/data/archives/: NARR, reanalysis, MM5,
CFSR, WRF ARW; MD5-checked); DATEM measurement and emission files (via https://web.archive.org/ copies of
`www.arl.noaa.gov/wp_arl/wp-content/uploads/documents/datem/exp_data/`); the Model Validation Kit
(harmo.org, `MvK_main.zip`); Prairie Grass and Sagebrush as above.
