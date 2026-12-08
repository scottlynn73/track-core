# track-core LPDM: validation report

19 October 2026. Every number and figure here comes from
track-core's final configuration (section 1), compared with NOAA HYSPLIT v5.2.2 (Draxler and Hess 1998;
Stein et al. 2015) and with tracer measurements. Numbers: `results/*.json` and `../hysplit-equivalence/summary.json`; figures:
`results/fig/` and `../hysplit-equivalence/fig/`.

## Summary

- **Analytical verification.** All 11 experiments pass: advection, horizontal and vertical diffusion,
  the well-mixed condition, Gaussian puff and plume, shear dispersion, mass conservation, time-step and
  particle-count convergence, and concentration reconstruction.
- **Against HYSPLIT on native WRF** (11 dispersion cases, 5 trajectory sets). track-core agrees with HYSPLIT
  at rank 2.7 to 3.3 (lowest layer, hourly) for every transport, deposition, decay and conversion case;
  HYSPLIT agrees with itself at 3.3 to 3.8. Time-integrated fields reach 2.9 to 3.7. Forward trajectories
  started at 1500 and 3000 m differ from HYSPLIT's by a median 0.6 to 7 % of the distance travelled.
- **CAPTEX** (seven releases, NOAA's own WRF meteorology).
  - **Six releases on the 10 km AER WRF.** HYSPLIT RANK 2.67 [2.37, 2.82]; track-core 2.52 [2.18, 2.81]. The
    paired difference, −0.15 [−0.28, +0.05], is not significant.
  - **Release by release.** track-core is level with HYSPLIT on releases 1, 2 and 5 and within 0.11 to 0.14
    on releases 3, 4 and 7; no release-level difference is significant.
  - **Release 2 on the 27 km tutorial WRF.** HYSPLIT 2.95, track-core 2.86, difference −0.09 [−0.28, +0.12].
  - **Bias.** track-core's fractional bias over the six releases is +0.20, HYSPLIT's −0.04.
- **ETEX-1** (3083 samples at 159 European sites, NOAA's CFSR 0.5° meteorology). The two models tie:
  HYSPLIT RANK 2.01 [1.83, 2.11], track-core 2.02 [1.92, 2.28], difference +0.01 [−0.12, +0.33]. Both
  overpredict strongly near the source on this coarse meteorology (FB +1.53 and +1.22).
- **Preprocessing and dispersion.** HYSPLIT run on files holding exactly the fields track-core reads scores
  within −0.20 to +0.11 of HYSPLIT on NOAA's originals. On identical input, track-core's dispersion is within
  −0.18 to +0.10 of HYSPLIT's; two of seven differences are significant (releases 1 and 3).
- **Known differences from HYSPLIT** (synthetic meteorology, section 3). HYSPLIT mixes stable layers more
  strongly, and the residual layer above a shallow night-time boundary layer much more strongly, than its
  documented formulas, which track-core follows, imply.
- **Twelve tracer campaigns, 50 m to 3000 km** (section 9, 30 October 2026).
  - **Long range.** On eight campaigns with gridded meteorology the two models score alike: six RANKs are
    within 0.15 of each other. track-core leads on ANATEX (1.98 against 1.55) and HYSPLIT on SRP76 (1.44
    against 1.15).
  - **Short range, surface releases.** track-core needs the 1 s step floor; as shipped it matches HYSPLIT on
    Sagebrush (RANK 1.69 against 1.66), leads at Prairie Grass's 50 m arc, and on Copenhagen matches
    HYSPLIT's FAC2 (0.87) with the smaller bias (FB −0.28 against −0.33).
  - **Buoyant stacks.** With the original 60 s floor track-core overpredicts the arc maxima at Indianapolis
    and Kincaid 5 to 13 times (FB +1.47 and +1.74, HYSPLIT +0.41 and +0.14). The cause was numerical: the
    1 s floor brings the bias to +0.21 and +0.90, and scoring concentration at every vertical sub-step to
    −0.18 and +0.08, with FAC2 0.23 and 0.36 against HYSPLIT's 0.17 and 0.14 (sections 8.3 and 9.1).
  - **Both are the default since 2 December 2026:** the 1 s floor (section 8.2) and scoring at every
    sub-step (section 8.3). The floor leaves the long-range scores unchanged (CAPTEX, ETEX and METREX, where
    the grid is finest), and app runs take about as long.
- **Speed.** An track-core CAPTEX or ETEX run (50 000 particles, 66 to 95 hours) takes 7 to 14 seconds.

## 1. Model description

The compute core is track-core; its switchable physics settings are listed at the top of
`trajectory_utils.py`.

| Component | Formulation |
| --- | --- |
| Meteorology | Native `wrfout`: U, V, W on the staggered grid, PH + PHB heights, T, PBLH, UST, HFX, T2, PSFC, COSALPHA/SINALPHA, MAPFAC_M; hourly outputs |
| Advection | Petterssen predictor-corrector; step ≤ 0.75 of a WRF (and concentration) cell and ≤ the maximum step (**10 min** by default; options 30 to 5), ≥ 1 s (60 s before 2 December 2026) |
| Interpolation | Bilinear on the staggered grid, linear between mass levels in height above ground, linear in time; below the lowest mass level the lowest level's wind |
| Turbulence in the boundary layer | Kantha-Clayson variances (Kantha and Clayson 2000; as HYSPLIT KBLT=2, Draxler and Hess 1997) from PBLH, u*, w*, L. Horizontal: Langevin, T_L = 3 h. Vertical: normalised Langevin with drift (Wilson et al. 1983), T_L = 200 s unstable, 5 s stable; random displacement where T_L is shorter than the sub-step |
| Mixing depth | WRF's PBLH, **at least 200 m** |
| Boundary-layer top | **Entrainment zone 0.2 zi deep:** the Kantha-Clayson profiles run to zi (1 + 0.2), so turbulence fades through a zone above the diagnosed top; turbulent steps reflect at the top of the zone. The depth is the lower end of the convective entrainment zone measured by Deardorff, Willis and Stockton (1980) |
| Above the boundary layer | Mixing-length diffusivity from the local Richardson number (ARL-224 eqs. 47 to 50), at least 0.01 m²/s; horizontal in proportion to vertical |
| Boundaries | Reflection at the ground and at the top of the turbulent layer; particles stop at the domain edge |
| Removal | Settling, dry deposition (explicit, settling, resistance, Wesely gases), wet removal, decay, conversion |
| Concentration | Box counting of mass × time in the cell and layer of each vertical turbulence sub-step (since 2 December 2026; before, the whole step in the cell and layer the step ends in, section 8.3) |
| Parallelism | Numba `prange` over particles on every core; random numbers are not seeded |

**Known limitations.**
1. **First-order operator splitting** between the mean and turbulent steps: shear dispersion is 3 to 4 %
   low at 2 h (section 2).
2. **Near-surface trajectories** differ from HYSPLIT's by 3 to 30 % at 10 m (sections 4 and 5); HYSPLIT
   remaps winds onto its own vertical grid, whose first level is at 10 m.
3. **Hourly meteorology only, and unseeded random numbers.** Single runs cannot be repeated exactly.
4. **Particles stop at the domain edge.**

## 2. Analytical verification

`verification/verify.py` runs the real kernels on synthetic WRF-like meteorology against known answers.
The homogeneous experiments use the model's neutral surface-layer turbulence under a 100 km boundary layer
(σu² = 4u*², σv² = 4.5u*², K = 15u*²). Concentration experiments are judged against the exact
expectation of the model's own estimator. Deterministic experiments have tolerances; stochastic ones have
99 % sampling intervals.

| # | Experiment | Criterion | Result | Verdict |
| --- | --- | --- | --- | --- |
| 1 | Uniform-wind advection on the sphere, 24 h | error < 50 m over about 860 km | 2.5 m | pass |
| 2 | Homogeneous horizontal diffusion against Taylor (1922) | σ² within the sampling interval + 1 % | ratio 0.991 to 1.008 at 1 to 24 h | pass |
| 3 | Vertical diffusion, reflecting ground, against the image solution | KS below the 1 % critical value (0.0081) | KS 0.0035 to 0.0065 | pass |
| 4 | Well-mixed condition (Thomson 1987), Kantha-Clayson neutral, convective and stable layers | each tenth of the turbulent layer within 10 %, < 1 % above it | within 1 to 7 %, none above | pass |
| 5 | Instantaneous Gaussian puff, 400 000 particles | \|FB\| < 0.02, NMSE < 0.05, FAC2 > 0.97 | FB −0.001 to 0.000, NMSE ≤ 0.004, FAC2 ≥ 0.998 | pass |
| 6 | Continuous plume | as 5 | FB +0.003, NMSE ≤ 0.008, FAC2 1.000 | pass |
| 7 | Vertical shear u = az | exact without turbulence; variance (2/3)Ka²t³ + Taylor within sampling + 2 % | exact; 0.961, 0.972, 0.979 at 2, 4, 6 h | pass |
| 8 | Mass conservation: gas, decay, dry deposition | budget error < 0.2 % | 1e-15, 4e-14, 0 | pass |
| 9 | Time-step convergence: solid-body vortex; Taylor spread | order > 1.7; spread independent of step | order 2.10; Taylor at 24 h within 3 % at 60, 15 and 5 min | pass |
| 10 | Particle-count convergence | RMSE ∝ N^−½ | slope −0.51 | pass |
| 11 | Concentration reconstruction, 0.025 to 0.2° cells | unbiased for the cell average | \|FB\| ≤ 0.001; peak smoothing 0.81 to 1.06 of the point value | pass |

The shear variance (7) is 3 to 4 % low at 2 h because of first-order splitting between the mean and
turbulent steps; the bias shrinks with the step (0.960 at 60 minutes, 0.978 at 5, 0.983 at 2).

![Taylor's spread](results/fig/verify_taylor.png)

*Experiment 2: horizontal variance against Taylor's Ornstein-Uhlenbeck solution.*

![Reflection at the ground](results/fig/verify_reflection.png)

*Experiment 3: vertical distribution against the image solution.*

![Well-mixed condition](results/fig/verify_well_mixed.png)

*Experiment 4: particles started uniform stay uniform through the turbulent layer.*

![Gaussian puff](results/fig/verify_puff.png)

*Experiment 5: modelled against exact puff concentrations.*

![Gaussian plume](results/fig/verify_plume.png)

*Experiment 6: modelled against exact plume concentrations.*

![Time-step convergence](results/fig/verify_timestep.png)

*Experiment 9: second-order convergence of the advection scheme.*

![Particle-count convergence](results/fig/verify_particles.png)

*Experiment 10: error against particle count.*

## 3. Boundary-layer mixing against HYSPLIT on identical synthetic meteorology

Synthetic meteorology is written as ARL files (`captex/arl.py`), so HYSPLIT v5.2.2 (KBLT=2, KMIXD=0,
KMIX0=150) and track-core read identical fields. There is no time variation. HYSPLIT's mixing depth, checked
along trajectories, equals the file's PBLH (floored at 150 m).

### 3.1 Exchange through the top of the boundary layer

`verification/wellmixed_hysplit.py`: tracer starts uniformly from the ground to zi; no wind; stable air
above. Share above zi:

| Layer | Model | 1 h | 3 h | 6 h | Top tenth of the layer ÷ mean, 6 h |
| --- | --- | --- | --- | --- | --- |
| Convective, zi 1500 m | HYSPLIT | 14.5 % | 19.4 % | 22.4 % | 0.97 |
| | track-core | 16.8 % | 16.5 % | 16.4 % | 1.01 |
| Neutral, zi 1000 m | HYSPLIT | 1.9 % | 3.2 % | 4.4 % | 0.73 |
| | track-core | 1.3 % | 2.3 % | 3.2 % | 0.80 |
| Stable, zi 300 m | HYSPLIT | 1.9 % | 3.6 % | 6.3 % | 1.24 |
| | track-core | 2.2 % | 3.7 % | 5.2 % | 0.76 |

- track-core's entrainment zone exchanges tracer through zi at about HYSPLIT's rate in all three layers.
- track-core fills the zone within an hour; HYSPLIT's convective exchange keeps growing over 6 hours.
- HYSPLIT lets tracer gather under zi in the stable layer (top tenth 1.24 times the mean after 6 h).

![Exchange through zi](results/fig/pbl_top_exchange.png)

### 3.2 Vertical spread in a stable layer

`verification/stable_hysplit.py`: release at 50 m in a constant stable layer.

| Layer | Model | σz 1 h | σz 2 h | σz 6 h | Mean height 6 h | Below 100 m, 6 h |
| --- | --- | --- | --- | --- | --- | --- |
| 600 m, u* 0.25 m/s | HYSPLIT | 58 m | 75 m | 109 m | 175 m | 29 % |
| | track-core | 51 m | 65 m | 96 m | 137 m | 42 % |
| 300 m, u* 0.12 m/s | HYSPLIT | 35 m | 43 m | 58 m | 93 m | 56 % |
| | track-core | 30 m | 36 m | 49 m | 72 m | 72 % |

Both models use Kantha-Clayson's σw² = 3.0 u*² (1 − z/zi)^1.5 (ARL-224 eq. 61), and both spread the
tracer in proportion to u*. HYSPLIT's effective stable diffusivity is 1.5 to 2 times track-core's. It did not
change with HYSPLIT's stable time scale (`VSCALES` 2.5 to 10 s), its time step (`DELT` 2 to 15 min), or
the stability, so it comes from the internals of HYSPLIT's vertical integration, which the binaries alone
do not reveal.

![Stable-layer spread](results/fig/stable_spread.png)

**Release-height sweep** (`verification/stable_release_height.py`, 28 Oct 2026). The same two layers, with
release heights from 2 m to two-thirds of zi, snapshots every 10 minutes for 2 hours and 5 m layers around each
release. The table gives HYSPLIT's σz divided by track-core's, and the gap in mean height (HYSPLIT minus track-core).

| Layer | Release | z/zi | σz ratio 10 min | σz ratio 60 min | σz ratio 60 min, DELT=1 | Mean height gap 2 h, DELT=1 |
| --- | --- | --- | --- | --- | --- | --- |
| 600 m | 2 m | 0.00 | 1.22 | 1.21 | 1.10 | +12 m |
| 600 m | 10 m | 0.02 | 1.18 | 1.20 | 1.10 | +13 m |
| 600 m | 25 m | 0.04 | 1.15 | 1.19 | 1.10 | +13 m |
| 600 m | 50 m | 0.08 | 1.16 | 1.16 | 1.09 | +13 m |
| 600 m | 100 m | 0.17 | 1.18 | 1.11 | 1.04 | +11 m |
| 600 m | 200 m | 0.33 | 1.14 | 1.11 | 1.02 | +8 m |
| 600 m | 400 m | 0.67 | 0.99 | 0.98 | 0.89 | +6 m |
| 300 m | 2 m | 0.01 | 1.19 | 1.29 | 1.18 | +7 m |
| 300 m | 10 m | 0.03 | 1.17 | 1.25 | 1.17 | +7 m |
| 300 m | 25 m | 0.08 | 1.16 | 1.23 | 1.15 | +7 m |
| 300 m | 50 m | 0.17 | 1.28 | 1.20 | 1.13 | +7 m |
| 300 m | 100 m | 0.33 | 1.26 | 1.21 | 1.11 | +3 m |
| 300 m | 200 m | 0.67 | 1.03 | 1.03 | 0.93 | +2 m |

- **The excess sits in the lower third of the layer.** HYSPLIT's σz is 15 to 30 % larger than track-core's for
  releases below z/zi = 0.33 (a diffusivity 1.3 to 1.6 times larger), and the two agree at z/zi = 0.67.
- **It appears within 10 minutes** and holds for the 2 hours, so it is a local diffusivity. Residence time
  plays no part.
- **track-core follows the documented profile.** Its effective diffusivity σz²/2t over the first 10 minutes for
  releases clear of the ground is within 15 % of 3.0 u*² (1 − z/zi)^1.5 × 5 s. HYSPLIT's exceeds that
  formula's ground-level maximum at z/zi = 0.17 (0.30 against 0.21 m²/s in the 300 m layer), so a shape or
  height-mapping difference in the profile cannot explain it alone. HYSPLIT's near-ground σw or T_L is larger
  than documented.
- **HYSPLIT's step moves it by about half.** With no wind, HYSPLIT steps 10 minutes. DELT 2 and 5 minutes give
  the same σz as 10 (as found above), and only DELT = 1 minute lowers it, by 6 to 9 %. With DELT = 1 HYSPLIT
  still spreads 10 to 18 % more below z/zi = 0.1 and 7 to 11 % less at z/zi = 0.67.
- **The excess near the ground lofts the plume.** Released anywhere in the lower third, HYSPLIT's plume
  mean ends 7 to 13 m higher after 2 hours with DELT = 1, and 11 to 22 m higher with its default step.

![Release-height sweep](results/fig/stable_release_height.png)

**HYSPLIT's σw and T_L** (`verification/hysplit_langevin_fit.py`, 28 Oct 2026). Each HYSPLIT run starts from a
PARINIT file: 40,000 particles at one height, all with w' = +σw, and a twin run with w' = −σw. Both use DELT = 1
min with 1-minute snapshots on 3 m layers. Half the gap between the twins' mean heights, once it stops growing, is
the memory term a = σw T_L; drift and gradient terms are common to both runs and cancel. Half the growth rate of the
height variance is K = σw² T_L. VSCALES ran from 2 to 50 s at two heights in each layer.

| Layer, release | VSCALES | K ÷ documented K | a ÷ documented σw T_L | K ÷ documented σw² |
| --- | --- | --- | --- | --- |
| 300 m, 50 m | 2 s | 3.60 | 0.12 | 7.2 s |
| | 5 s | 1.47 | 0.11 | 7.3 s |
| | 20 s | 0.67 | 0.46 | |
| | 50 s | 0.38 | 0.58 | |
| 300 m, 150 m | 5 s | 1.22 | 0.08 | 6.1 s |
| 600 m, 100 m | 5 s | 1.26 | −0.02 | 6.3 s |
| 600 m, 300 m | 5 s | 1.20 | 0.05 | 6.0 s |

(Documented: σw² = 3.0 u*² (1 − z/zi)^1.5 and T_L = VSCALES; the a noise is ±0.04 to 0.13 m. The full table is
`results/hysplit_langevin_fit.csv`.)

- **At its default VSCALES, HYSPLIT's vertical velocity has almost no memory.** The w0 memory is 5 to 12 % of
  σw × 5 s, which is zero within the noise in two of the four cases. HYSPLIT's vertical motion is a random walk on
  a step longer than T_L. A continuous Langevin model with T_L = 5 s does not describe it, so it has no fitted
  T_L.
- **Below VSCALES = 5 s, its diffusivity does not depend on VSCALES.** K at 2 s and 5 s agree within 5 % in all
  four cases. In that range K equals the documented σw² times 5.8 to 7.3 s. This explains why section 3.2 found
  K insensitive to VSCALES.
- **Its horizontal turbulence is stronger than documented.** HYSPLIT's PARDUMP stores the horizontal turbulent
  velocity in m/s. An hour after a layer-filling release (`results/hysplit_sigv_profile.csv`), σv is 1.05 to 1.19
  times Kantha-Clayson's 4.5 u*² (1 − z/zi)^1.5 through most of the layer. That is 1.14 to 1.35 times in variance,
  more in the 300 m layer than the 600 m layer. Near zi, σv is about twice the formula's value: a floor.
- **Together these close the account.** If HYSPLIT's σw² carries the same factor as its σv², its diffusivity is
  σw² times 4.5 to 5.5 s, which is track-core's T_L of 5 s. Within the lower layer, the excess vertical mixing then
  matches HYSPLIT's turbulence being 15 to 35 % stronger than the documented Kantha-Clayson variances. The vertical
  factor is inferred from the horizontal one, since the dump stores w' only in normalised form.
- **At long VSCALES the memory falls short of σw T_L** (0.46 to 0.65 of it at 20 to 50 s), so HYSPLIT's scheme is
  no exact Langevin integration there either. The K values at long VSCALES feel the ground and the layer's
  gradients, so they are less reliable than those at short VSCALES.

### 3.3 Exchange between the residual layer and a shallow night-time layer

`verification/residual_hysplit.py`: a stable boundary layer with PBLH 150 m (u* 0.2 m/s) under a stable
residual layer; tracer starts uniformly through 300 to 600 m (for the jets, the core ±150 m); no time
variation. Share of the tracer that has reached the lowest 150 m:

| Wind profile | HYSPLIT 2 h | HYSPLIT 6 h | track-core 2 h | track-core 6 h |
| --- | --- | --- | --- | --- |
| Uniform shear, 0 to 15 m/s over 1500 m | 28.5 % | 48.6 % | 0.6 % | 8.0 % |
| Low-level jet, core 300 m | 32.1 % | 44.9 % | 2.1 % | 5.7 % |
| Jet core 350 m | 39.0 % | 45.0 % | 5.3 % | 10.9 % |
| Jet core 430 m | 33.3 % | 51.4 % | 2.4 % | 5.1 % |
| Jet core 530 m | 29.2 % | 48.6 % | 1.1 % | 2.2 % |

In still air the same set-up gives an effective diffusivity above the boundary layer of 0.025 m²/s for
HYSPLIT and 0.010 m²/s (its floor) for track-core (`verification/calm_hysplit.py`).

- **HYSPLIT mixes the residual layer vigorously whenever there is shear,** at nearly the same rate
  whatever the shape of the wind profile or the height of a jet's core, and carries tracer upward as well.
- **track-core follows the local Richardson number** between WRF's levels, so low-shear layers such as a
  jet's core hold tracer. Its 200 m minimum mixing depth (240 m with the entrainment zone) also places the
  top of its boundary layer above HYSPLIT's in this set-up.
- Both models document the same mixing-length formula (ARL-224 eqs. 47 to 50). HYSPLIT's behaviour is
  consistent with shear measured over a deep layer; the source would be needed to confirm it.

![Residual-layer exchange](results/fig/residual_exchange.png)

## 4. Against HYSPLIT on native WRF: the equivalence suite

The equivalence harness runs HYSPLIT on `arw2arl` conversions of the same `wrfout` files
track-core reads: 11 dispersion cases (4 HYSPLIT and 4 track-core runs each, 20 000 particles) and 5 trajectory
sets. Full tables: [hysplit-equivalence/RESULTS.md](../hysplit-equivalence/RESULTS.md).

**Dispersion: rank of track-core against HYSPLIT (median over run pairs).** "HYSPLIT self" is HYSPLIT against
its own other runs, the agreement two equally valid runs reach.

| Case | Meteorology | Lowest layer, hourly: HYSPLIT self / track-core | Time-integrated: HYSPLIT self / track-core | Deposition: HYSPLIT self / track-core | Centroid separation (km) |
| --- | --- | --- | --- | --- | --- |
| Passive gas | Middle East, 19 Feb 2026, 27 km | 3.59 / 3.21 | 3.79 / 3.59 | | 24 |
| Passive gas, 48 h | UK, 16 to 17 Jul 2026, 9 km | 3.35 / 2.89 | 3.75 / 3.38 | | 14 |
| Passive gas | East Greenland, 5 Jun 2026, 9 km | 3.77 / 3.18 | 3.80 / 3.29 | | 21 |
| Passive gas, two met files | Middle East, 26 to 27 Mar 2026 | 3.64 / 3.28 | 3.82 / 3.42 | | 18 |
| Settling, 20 µm | Middle East | 3.69 / 3.14 | 3.86 / 3.45 | 3.83 / 3.49 | 20 |
| Dry deposition, 0.01 m/s | Middle East | 3.66 / 3.30 | 3.86 / 3.69 | 3.83 / 3.48 | 15 |
| SO2 resistance deposition | Middle East | 3.65 / 3.17 | 3.85 / 3.56 | 3.79 / 2.93 | 16 |
| Wet removal | UK | 3.37 / 2.73 | 3.61 / 2.95 | 3.91 / 3.26 | 72 |
| Decay | Middle East | 3.71 / 3.29 | 3.89 / 3.68 | | 3 |
| Conversion, SO2 / SO4 | Middle East | 3.70 / 3.29, 3.38 / 2.95 | 3.88 / 3.68, 3.62 / 3.32 | | 3 |
| Dust emission | Middle East | 2.13 / 0.18 | 2.64 / 0.73 | 2.33 / 0.57 | 80 |

- **Transport, deposition, decay and conversion** agree at rank 2.7 to 3.3 hourly and 2.9 to 3.7
  time-integrated.
- **SO2 resistance deposition** totals agree less well (2.93): track-core's Wesely surface resistance spans
  1 to 1000 s/m over the domain.
- **Wet removal** agrees least among the removal processes (2.73).
- **Dust** compares two emission schemes: HYSPLIT's simplified dust emits 8.2 × 10¹¹ g where the WRF
  run's own scheme, which track-core uses, emits 2.2 × 10⁹ g.

![Passive gas, Middle East](../hysplit-equivalence/fig/disp_gas_feb19.png)
![Passive gas, UK](../hysplit-equivalence/fig/disp_gas_surface_uk.png)
![Passive gas, Greenland](../hysplit-equivalence/fig/disp_gas_greenland.png)
![Passive gas, two met files](../hysplit-equivalence/fig/disp_gas_two_files.png)
![Settling](../hysplit-equivalence/fig/disp_settling_20um.png)
![Dry deposition](../hysplit-equivalence/fig/disp_dry_dep_gas.png)
![SO2 resistance deposition](../hysplit-equivalence/fig/disp_dry_dep_so2_resistance.png)
![Wet removal](../hysplit-equivalence/fig/disp_wet_removal.png)
![Decay](../hysplit-equivalence/fig/disp_decay.png)
![Conversion](../hysplit-equivalence/fig/disp_conversion.png)
![Dust](../hysplit-equivalence/fig/disp_dust.png)

*Each dispersion case: HYSPLIT and track-core fields and their agreement over time.*

**Q-Q plots.** The distributions of the lowest-layer cell values, every hour, track-core against HYSPLIT (one run
each), with HYSPLIT's second run against its first as the spread between two equally valid runs:

![Q-Q, equivalence suite](results/fig/qq_equivalence.png)

- **Transport, decay, conversion and dry deposition:** track-core's distribution follows HYSPLIT's within a
  factor of 2 from the highest values down to concentrations of a few particles per cell, and mostly
  inside HYSPLIT's own run-to-run spread.
- **Settling and wet removal:** the upper two to three decades agree within a factor of 2; below them
  track-core has fewer low-concentration cells than HYSPLIT (its tail falls below the factor-of-2 line).
- **The steep drop at the low end** of each track-core curve is the smallest non-zero cell value, the mass of a
  single particle. Dust is left out; it compares two emission schemes.

**Trajectories** (no turbulence, 9 starts per height; median relative horizontal transport deviation,
RHTD, % of distance travelled):

| Met set | 10 m | 100 m | 500 m | 1500 m | 3000 m |
| --- | --- | --- | --- | --- | --- |
| Middle East, 19 Feb | 7.4 | 2.2 | 2.7 | 3.6 | 2.5 |
| Middle East, 26 to 27 Mar | 4.7 | 2.7 | 16.5 | 5.7 | 7.3 |
| Greenland, 9 km | 7.7 | 8.7 | 5.5 | 1.6 | 2.4 |
| Greenland, 3 km nest | 22.2 | 28.7 | 4.0 | 1.2 | 2.2 |
| UK, 48 h | 8.9 | 6.5 | 6.8 | 1.8 | 0.6 |

Back trajectories (arrival at hour 23) agree similarly; per-set tables are in RESULTS.md.

**Q-Q plots** of the distance from the start and of the height above ground, every hour of every
trajectory, track-core against HYSPLIT (forward red, back orange). HYSPLIT's own trajectories from starts
moved by a fraction of a grid cell (grey) show how much a small change of start alone moves the
distribution. The last row is the CAPTEX tutorial file (section 5):

![Q-Q, trajectories](results/fig/qq_trajectories.png)

- **Distance travelled** follows 1:1 in every set, within the spread of HYSPLIT's offset starts: the two
  models move air at the same speeds.
- **Heights** follow 1:1 above about 100 m. Below it the points scatter around the 10 m start height,
  where the models treat the lowest layer differently (section 1, limitation 2); on the Greenland 3 km nest
  track-core's lowest trajectories sit higher than HYSPLIT's over the steep terrain.

![Trajectory agreement, forward](../hysplit-equivalence/fig/traj_scatter.png)
![Trajectory agreement, back](../hysplit-equivalence/fig/traj_back_scatter.png)

## 5. Tracer data and meteorology

**CAPTEX** (1983; Ferber et al. 1986; PMCH released at Dayton, Ohio for releases 1 to 4 and Sudbury, Ontario for 5 and 7):
DATEM `meas-t1.txt`, 3 and 6 h samples at 80 sites, pg/m³, background removed, non-detects stored as 0.
Meteorology: NOAA's AER WRF 10 km (`aer_captex*_PBL1A.d02`, MD5-checked; the WRF runs of Hegarty et al. 2013)
for releases 1 to 5 and 7, and NOAA's tutorial WRF 27 km (NOAA ARL 2026b) for release 2.

NOAA publishes its CAPTEX WRF runs only in HYSPLIT's ARL format. track-core reads them through
`captex/arl.py`, which rebuilds the core's WRF arrays:
- **Grid.** ARL files from WRF keep WRF's Arakawa C grid (checked against `arw2arl` output from native
  WRF). AER's grid is a two-parallel Lambert projection (33° and 45° N; the second true latitude is in the
  header's reserved field).
- **AER's time-averaged, mass-coupled fields.** Winds are u = UWND · MSFU / MUU0 and v = VWND · MSFV /
  MUV0, averaged over the hour ending at the stamp, so centred half an hour before it. WWND is the
  μ-coupled η velocity on each layer's top face. The pressure is PRES + PPRE.
- **Heights and layers.** Heights come from pressure and virtual temperature; layer interfaces are the
  midpoints between levels; values are interpolated to where the core takes them within each layer.

**Rewritten files.** `arl.rewrite_arl` writes exactly the fields track-core reads back into plain ARL files
(instantaneous winds, explicit pressures). HYSPLIT on NOAA's file against HYSPLIT on the rewritten file
measures the preprocessing effect; track-core against HYSPLIT on the rewritten file measures the dispersion
effect (section 7.3).

**Trajectory agreement on the CAPTEX files** (no turbulence, 9 starts per height, 48 h, median RHTD %,
`captex/traj_check.py`):

| File | 10 m | 500 m | 1500 m | 3000 m |
| --- | --- | --- | --- | --- |
| Tutorial WRF 27 km, release 2 | 2.1 | 0.8 | 2.0 | 1.3 |
| AER release 1 | 29.1 | 5.1 | 2.2 | 1.4 |
| AER release 2 | 16.1 | 3.3 | 1.5 | 1.4 |
| AER release 3 | 15.1 | 5.4 | 2.8 | 2.5 |
| AER release 4 | 7.3 | 1.1 | 1.2 | 2.8 |
| AER release 5 | 10.0 | 2.1 | 5.4 | 10.7 |
| AER release 7 | 10.9 | 10.6 | 7.8 | 2.0 |

![Trajectory agreement on the CAPTEX files](results/fig/captex_traj_check.png)

The AER rows were computed before the trajectory check used the final configuration's 10-minute step cap
(they used 60 minutes). The 0.75-cell limit sets the step anyway on the 10 km grid when winds exceed about
12 m/s; in slower winds those steps were longer than 10 minutes. The AER meteorology has since been removed
from this machine, so these rows were not rerun; the tutorial row was.

## 6. Statistical methodology

### 6.1 Set-up

- **Pairing.** Each measurement is paired with the modelled concentration at the sampler, interpolated
  bilinearly in the lowest layer (0 to 100 m) and averaged over the sample's period (as DATEM's `c2datem`).
- **Ensembles.** Each model runs 2 to 4 times with different random numbers; the statistics are of the run
  mean. Members differ by under 0.1 in RANK.
- **HYSPLIT set-up.** HYSPLIT's defaults as in NOAA's CAPTEX tutorial: 50 000 particles, Kantha-Clayson
  turbulence, mixing depth from the met file (minimum 150 m), `KRAND=4`.
- **track-core set-up.** The final configuration (section 1), 50 000 particles released in 6-minute slots.

### 6.2 Metrics

The concentration statistics are those of HYSPLIT's own evaluation program, `statmain` (Draxler 2006;
Draxler et al. 2001), so the scores here are comparable with NOAA's published DATEM results. For the
tracer experiments (sections 7 and 8) Cᵢ is the modelled and Mᵢ the measured concentration of pair i, N
the number of pairs, and a bar a mean over the pairs; every pair counts, including those where both are
zero (zero threshold 0). In the equivalence suite (section 4) the same formulas compare track-core's grid
cells (Cᵢ) with HYSPLIT's (Mᵢ), leaving out cells where both are zero.

| Metric | Definition | Range (perfect) | What it measures |
| --- | --- | --- | --- |
| R | Pearson correlation of Cᵢ and Mᵢ | −1 to 1 (1) | whether high and low values occur at the same places and times; insensitive to a constant factor |
| FB, fractional bias | 2 (C̄ − M̄) / (C̄ + M̄) | −2 to 2 (0) | overall over- (positive) or underprediction; FB = +0.67 is a factor of 2 too high, −0.67 a factor of 2 too low |
| NMSE, normalised mean square error | mean of (Cᵢ − Mᵢ)² / (C̄ M̄) | ≥ 0 (0) | scatter including bias; dominated by the largest values |
| FAC2, FAC5 | share of pairs, among those where either value is above zero, with Cᵢ/Mᵢ between 1/2 and 2 (FAC5: 1/5 and 5) | 0 to 1 (1) | point-by-point agreement in magnitude |
| FMS, figure of merit in space | 100 × (pairs with Cᵢ > 0 and Mᵢ > 0) / (pairs with Cᵢ > 0 or Mᵢ > 0) | 0 to 100 % (100) | overlap of the modelled and measured plumes, regardless of values; in the equivalence suite "above zero" means above 0.1 % of HYSPLIT's peak |
| KS, Kolmogorov-Smirnov parameter | 100 × the largest difference between the cumulative distributions of the Cᵢ and of the Mᵢ | 0 to 100 % (0) | whether the model reproduces the spread of concentrations, unpaired in space and time |
| **RANK** | R² + (1 − \|FB\|/2) + FMS/100 + (1 − KS/100) | 0 to 4 (4) | DATEM's single score combining correlation, bias, spatial overlap and distribution, each contributing 0 to 1 |
| POD, probability of detection | (pairs with Cᵢ > 0 and Mᵢ > 0) / (pairs with Mᵢ > 0) | 0 to 1 (1) | share of measured tracer the model also predicts |
| FAR, false alarm rate | (pairs with Cᵢ > 0 and Mᵢ = 0) / (pairs with Cᵢ > 0) | 0 to 1 (0) | share of predicted tracer where none was measured |

**Q-Q plots** (sections 4, 7 and 8) sort the two samples independently and plot the k-th smallest of one
against the k-th smallest of the other, on log axes. Points on the 1:1 line mean the two distributions
match (the same range and frequency of values) whatever their timing and position; the dashed lines mark a
factor of 2. They show where in the distribution a model departs: in the highest values, which matter for
peak exposure, or in the low tail. Pairs where either value is zero are left off the log axes.

**Event statistics** (sections 7 and 8), per site that measured tracer:
- **Peak ratio:** the site's largest modelled value divided by its largest measured value; the table gives
  the median over sites.
- **Arrival and peak-time errors:** the modelled minus the measured time of first arrival, and of the peak,
  in hours.
- **Centroid displacement:** for each sampling period with at least 10 samplers and tracer in both, the
  great-circle distance between the concentration-weighted centres of the measured and modelled values;
  the median over periods.

**Trajectory statistics** (sections 4 and 5; Stohl 1998), between an track-core and a HYSPLIT trajectory from
the same start, over the hours both stay inside the meteorological domain:
- **AHTD, absolute horizontal transport deviation:** the mean great-circle distance between the two
  positions at the same hours (km).
- **RHTD, relative horizontal transport deviation:** the distance between the end points as a percentage
  of the length of HYSPLIT's path. 5 % means the trajectories end 5 km apart for every 100 km travelled.
- **Height difference:** the mean absolute difference in height above ground (m).

**Equivalence suite** (section 4), in addition:
- **HYSPLIT self:** each HYSPLIT run compared with HYSPLIT's other runs, the agreement two equally valid
  runs of the same model reach with different random numbers. The scores are medians over all pairs of runs.
- **Centroid separation:** the distance between the mass-weighted centres of the two models' fields,
  median over hours.

**Analytical verification** (section 2) uses criteria specific to each experiment: absolute errors for the
deterministic ones; for the stochastic ones the 99 % sampling interval of the statistic (variance, KS
distance to the exact distribution, or FB, NMSE and FAC2 against the exact concentration expectation).

### 6.3 Uncertainty

- **Site-block bootstrap.** 95 % intervals come from 2000 resamples of whole sites with replacement,
  keeping every sample of a chosen site together, since samples at one site are correlated in time.
  When releases are pooled, sites are resampled within each release.
- **Paired differences.** For "track-core − HYSPLIT" both models are scored on the same resample each time,
  so the interval reflects the difference itself. A difference is significant when its interval excludes
  zero.

### 6.4 How to read the statistics

**Compare like with like.** Absolute scores depend on the experiment: its distance range, sampling
interval and meteorology. Read track-core's score against HYSPLIT's on the same data, and a model-to-model
score against the "HYSPLIT self" ceiling, rather than against fixed thresholds.

**Differences and intervals.** Two models' intervals can overlap even when one is consistently better,
because both depend on the same sites. Read the paired difference instead: when its 95 % interval excludes
zero the difference is significant. Runs of the same model differ by under 0.1 RANK, so differences below
that are within run-to-run noise even when significant.

| Statistic | How to read it | In this report |
| --- | --- | --- |
| RANK | Four parts of 0 to 1 each (correlation, bias, overlap, distribution); 4 is identical. A higher RANK can come from any part, so check which | Model against model on the same meteorology: HYSPLIT against itself reaches 3.3 to 3.8, the ceiling set by random particles; track-core against HYSPLIT 2.7 to 3.3. Against tracer measurements at long range, 2.0 to 2.7 is typical; NOAA reports 2.34 to 2.51 for HYSPLIT on CAPTEX and 2.22 on ETEX (NOAA ARL 2026a) |
| R | R² enters RANK (R 0.8 contributes 0.64). A few large pairs can dominate it; the Q-Q plot shows whether they do | 0.24 to 0.86 for single CAPTEX releases |
| FB | The ratio of the means is (2 + FB) / (2 − FB): FB +0.2 is 1.22 times too high, +0.67 twice, +1.0 three times, +1.5 seven times; negative values are the same factors too low. Errors in opposite directions cancel in it | track-core +0.20 over six CAPTEX releases (1.22 times the measured mean) |
| NMSE | Dominated by the largest values: one near-source pair can decide it. Use it to flag outliers, not to rank models | 6 to 104 for CAPTEX; 709 and 1265 for ETEX, from the near-source samples |
| FAC2, FAC5 | Point-by-point, paired in time and space. With 3-hour samples hundreds of kilometres away, small errors of timing or position move values out of a factor of 2, so all-pairs FAC2 is low for every model in long-range experiments. Chang and Hanna (2004) propose FAC2 ≥ 0.5, \|FB\| ≤ 0.3 and NMSE ≤ 1.5 as acceptable performance, from field experiments mostly at short range; they do not transfer to all-pairs scores at long range | 0.05 to 0.27 for both models |
| FMS | Only whether tracer is present in both, at zero threshold. A model that spreads tracer widely scores high FMS and a high FAR together | 28 to 67 % |
| KS | Only the distribution of values, whatever their time and place; the Q-Q plot shows the same information in full | 7 to 37 % |
| POD, FAR | A trade-off: read together with FMS | |
| Peak ratio, arrival and peak-time errors | Event-based: whether the model gets each site's peak and its timing right, independently of the other pairs | |
| Centroid displacement | Where the plume's centre is, period by period; a pure transport error, insensitive to magnitude | 22 to 47 km for release 2; 30 to 150 km across the other CAPTEX releases; 146 and 161 km for ETEX |
| Q-Q plot | A curve above 1:1 means the model's values of that rank are too high; the dashed lines are a factor of 2. Staircases at the low end are a reporting floor (measurements) or the mass of one particle in a cell (models). Says nothing about timing or position | sections 4, 7 and 8 |
| RHTD | End separation as a share of the distance travelled: 5 % is 5 km per 100 km. Between two models on the same meteorology, values under about 5 % above the boundary layer mean they interpolate the same winds; larger values near the ground reflect how each treats the lowest layer. Errors against real air motion are larger, typically about 20 % of the distance travelled (Stohl 1998) | 1 to 11 % above 1500 m; up to 30 % at 10 m |
| AHTD | Grows with travel time, so compare it between sets only for equal durations | |
| Verification verdicts | Pass when the result meets the criterion; "info" marks a diagnostic with no pass mark | all 11 pass |
| Synthetic HYSPLIT tests (section 3) | Shares of tracer in layers on identical meteorology, with no measured truth: they show how the two models differ, not which is right | |

## 7. CAPTEX results

### 7.1 Release 2 on the tutorial WRF (27 km)

| | HYSPLIT | track-core |
| --- | --- | --- |
| RANK, single runs | 3.02 to 3.05 | 2.90 to 2.93 |
| RANK of the run mean [95 % CI] | 2.95 [2.42, 3.38] | 2.86 [2.35, 3.29] |
| R / FB | 0.81 / +0.39 | 0.79 / +0.45 |
| FMS / KS % | 66 / 18 | 65 / 19 |
| Mean, pg/m³ (measured 474) | 702 | 750 |
| Peak ratio, median | 0.95 | 0.90 |
| Centroid displacement, median km | 28 | 36 |

- **Paired difference:** −0.09 [−0.28, +0.12].
- **Model against model:** the two models agree with each other at RANK 3.67, R 0.92.
- **NOAA's figure:** NOAA's tutorial (NOAA ARL 2026b) reports 3.19 for HYSPLIT on this file, with 13 more samples, its own
  pairing tool and possibly another version.

### 7.2 Six releases on the AER 10 km WRF

| Release | Pairs (measured > 0) | HYSPLIT RANK [95 % CI] | track-core RANK [95 % CI] | R H / A | FB H / A | FMS H / A | KS % H / A | track-core − HYSPLIT [95 % CI] |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 395 (92) | 2.21 [2.04, 2.43] | 2.17 [1.71, 2.33] | 0.54 / 0.40 | −0.44 / +0.10 | 39 / 36 | 25 / 30 | −0.03 [−0.51, +0.07] |
| 2 | 382 (194) | 3.12 [2.62, 3.32] | 3.12 [2.47, 3.30] | 0.86 / 0.85 | −0.23 / +0.10 | 67 / 65 | 18 / 19 | +0.00 [−0.28, +0.18] |
| 3 | 404 (120) | 1.77 [1.24, 2.06] | 1.66 [1.09, 2.11] | 0.53 / 0.58 | +0.97 / +1.24 | 33 / 31 | 35 / 37 | −0.11 [−0.24, +0.13] |
| 4 | 367 (85) | 2.50 [1.81, 2.64] | 2.39 [1.76, 2.56] | 0.33 / 0.24 | −0.03 / +0.20 | 49 / 51 | 8 / 7 | −0.11 [−0.30, +0.13] |
| 5 | 318 (74) | 2.77 [2.48, 2.99] | 2.76 [2.30, 3.02] | 0.82 / 0.80 | +0.17 / −0.08 | 30 / 28 | 12 / 11 | −0.01 [−0.30, +0.20] |
| 7 | 288 (47) | 2.57 [2.26, 2.91] | 2.42 [2.16, 2.83] | 0.62 / 0.52 | −0.19 / −0.24 | 36 / 36 | 9 / 9 | −0.14 [−0.21, +0.02] |
| **All six** | **2154** | **2.67 [2.37, 2.82]** | **2.52 [2.18, 2.81]** | 0.63 / 0.60 | −0.04 / +0.20 | 45 / 43 | 15 / 17 | **−0.15 [−0.28, +0.05]** |

- **HYSPLIT's 2.67** compares with NOAA's published HYSPLIT v5.0.0 scores for the same six releases: 2.34 to 2.51,
  depending on the meteorology (NARR, or the 27 km CONUS WRF archive of Ngan and Stein 2017) and the turbulence
  scheme (NOAA ARL 2026a). Hegarty et al. (2013) evaluate
  HYSPLIT and other particle models on these releases with the 10 km AER WRF.
- **track-core** matches HYSPLIT's pattern skill (FMS 43 against 45, KS 17 against 15). Its correlation is
  lower on releases 1, 4 and 7, and its bias higher after the Dayton releases (1 to 4).
- **Release 3** is the hardest case for both models; both overpredict strongly.

![CAPTEX by release](results/fig/captex_releases.png)

*RANK with 95 % site-bootstrap intervals, and fractional bias, by release.*

**Q-Q plots** of the paired samples, each model against the measurements and track-core against HYSPLIT (ETEX
is section 8):

![Q-Q, tracer experiments](results/fig/qq_tracer.png)

*Quantiles of the run means against the measured quantiles (blue: HYSPLIT, red: track-core) and track-core's
against HYSPLIT's (grey); lines 1:1 and factor of 2. The vertical runs of points at 15 to 30 pg/m³ are the
many measured values at the reporting floor.*

- **Both models reproduce the measured distribution within a factor of 2 above about 300 pg/m³** in
  releases 2, 4, 5 and 7 and in the six releases together; between the reporting floor and 300 pg/m³
  both predict too many moderate values, the overprediction FB records.
- **Release 3:** both models are 3 to 5 times too high through the middle of the distribution.
- **track-core against HYSPLIT** stays within a factor of 2 across four to five decades in every release; its
  low values sit slightly above HYSPLIT's.

### 7.3 Preprocessing against dispersion

HYSPLIT on NOAA's original files against HYSPLIT on the rewritten files measures the preprocessing
effect; track-core against HYSPLIT on the rewritten files measures the dispersion effect (`captex/decompose.py`).

| Episode | HYSPLIT, NOAA's file | HYSPLIT, rewritten | Preprocessing [95 % CI] | track-core, rewritten | Dispersion [95 % CI] |
| --- | --- | --- | --- | --- | --- |
| Release 2, 27 km | 2.95 | 3.00 | +0.05 [+0.01, +0.09] | 2.88 | −0.12 [−0.31, +0.10] |
| Release 1 | 2.21 | 2.32 | +0.11 [−0.12, +0.19] | 2.18 | −0.14 [−0.47, −0.03] |
| Release 2 | 3.12 | 3.14 | +0.02 [−0.03, +0.35] | 3.14 | +0.00 [−0.38, +0.16] |
| Release 3 | 1.77 | 1.86 | +0.09 [−0.07, +0.23] | 1.68 | −0.18 [−0.22, −0.04] |
| Release 4 | 2.50 | 2.48 | −0.02 [−0.20, +0.06] | 2.40 | −0.08 [−0.17, +0.17] |
| Release 5 | 2.77 | 2.69 | −0.08 [−0.19, +0.07] | 2.79 | +0.10 [−0.30, +0.36] |
| Release 7 | 2.57 | 2.37 | −0.20 [−0.27, −0.03] | 2.39 | +0.02 [−0.06, +0.10] |

- **Preprocessing.** track-core's reading of NOAA's meteorology serves HYSPLIT as well as NOAA's own
  reading, except on release 7, where HYSPLIT does better on its own reading.
- **Dispersion.** On identical input track-core is within −0.18 to +0.10 of HYSPLIT; the differences on
  releases 1 and 3 are significant.

![Decomposition](results/fig/captex_decomposition.png)

### 7.4 Where the tracer is: release 2, seven layers to 5 km

Release 2 run with layers to 5 km on the AER file; share of the tracer below the local PBLH and in the
lowest 100 m over the first night (`captex/night_pblh.py`). WRF's PBLH sits at the 150 m floor under most
of the plume from 00 to 09 UTC.

| UTC, 26 Sep | HYSPLIT: below PBLH / lowest 100 m | track-core: below PBLH / lowest 100 m |
| --- | --- | --- |
| 00 | 11 % / 4 % | 12 % / 3 % |
| 03 | 20 % / 10 % | 17 % / 7 % |
| 06 | 22 % / 12 % | 21 % / 11 % |
| 09 | 15 % / 7 % | 20 % / 10 % |
| 12 | 10 % / 3 % | 15 % / 5 % |
| 15 | 50 % / 4 % | 38 % / 4 % |

The models agree through the night. Around dawn HYSPLIT clears tracer out of the night layer faster, and
the next afternoon it mixes more of the tracer back into the growing boundary layer.

![Vertical distribution, release 2](results/fig/captex2_layers.png)

*Mass-weighted mean height, share in the lowest 100 m, and vertical profiles over the 66 hours.*

## 8. ETEX-1 on NOAA's CFSR meteorology

**Data.** ETEX-1 (Nodop et al. 1998) released 340 kg of PMCH at Monterfil, Brittany (48.058° N, 2.006° W, 8 m above ground)
from 16:00 UTC on 23 October to 03:50 UTC on 24 October 1994. DATEM's measurements: 3-hour samples at 159
sites across Europe until 27 October, pg/m³ (3083 samples inside the modelled period, 938 above zero).

**Meteorology.** NOAA's only ETEX meteorology in ARL format is CFSR on a 0.5° latitude-longitude grid,
6-hourly, on 29 pressure levels, with terrain height, surface pressure and 2 m humidity at the surface
(`CFSR19941023.bin` to `CFSR19941027.bin`, 205 MB each, MD5-checked). HYSPLIT reads it directly and
diagnoses its own mixing depth and stability. `etex/cfsr.py` builds the core's arrays the same way:
- **Levels.** Column by column, the pressure levels above the ground are interpolated to 25 fixed heights
  above ground (layer tops 40 m to 16.5 km); below the lowest pressure level the wind follows the
  logarithmic profile with HYSPLIT's roughness length (`ROUGLEN.ASC`).
- **Mixing depth.** The height at which potential temperature exceeds the lowest level's by 2 K, found
  from the top down (ARL-224 section 4.1).
- **Stability.** The bulk Richardson number between the lowest two pressure levels gives z/L; u* follows
  from the lowest level's wind (Businger et al. 1971; Dyer 1974), and the heat flux from u* and L.
- **Time.** Linear interpolation from 6-hourly to hourly fields.

Along trajectories from Monterfil the reconstructed mixing depth is 1.3 to 2.6 times the one HYSPLIT
reports for the same points (`TM_MIXD`), so HYSPLIT's own diagnosis from pressure-level data gives
shallower layers. The low-level winds agree (HYSPLIT's 10 m trajectory moves at about 8 m/s; track-core's
lowest layer has 7 to 7.5 m/s).

**Results** (2 HYSPLIT runs, 4 track-core runs, 50 000 particles each, `run_captex.py run etex`):

| | HYSPLIT | track-core |
| --- | --- | --- |
| RANK, single runs | 1.98 to 2.00 | 1.98 to 1.99 |
| RANK of the run mean [95 % CI] | 2.01 [1.83, 2.11] | 2.02 [1.92, 2.28] |
| R / FB | 0.57 / +1.53 | 0.50 / +1.22 |
| FMS / KS % | 55 / 11 | 51 / 13 |
| Mean, pg/m³ (measured 96) | 714 | 399 |
| RANK within 300 km / 300 to 600 km / 600 to 1200 km | 1.98 / 1.61 / 1.94 | 1.95 / 2.07 / 2.22 |
| Centroid displacement, median km | 146 | 161 |

- **Paired difference:** +0.01 [−0.12, +0.33]; the models tie.
- **Model against model:** RANK 3.27, R 0.95.
- **NOAA's figure:** NOAA reports RANK 2.22 for HYSPLIT v5.0.0 on ETEX-1 with its 2.5° global reanalysis
  (NOAA ARL 2026a).
- **Overprediction near the source in both models.** Within 300 km HYSPLIT's mean is 6400 pg/m³ and
  track-core's 3300 against 224 measured. A 12-hour release at 8 m, moved by 6-hourly 0.5° winds into a
  0.25° concentration grid, places the night-time plume over the nearest samplers more consistently than
  happened; beyond 1000 km both models are within a factor of 1.5 of the measured mean.
- **track-core does better with distance** (RANK 2.07 and 2.22 beyond 300 km, against HYSPLIT's 1.61 and
  1.94), consistent with its deeper diagnosed mixing depth.

![ETEX-1](results/fig/etex.png)

*Mean surface concentration over 23 to 27 October for each model (pg/m³), with the samplers' measured
means on the same colour scale; RANK by distance from the source.*

The Q-Q plot (section 7.2, last panel) shows both models matching the measured distribution up to about
1000 pg/m³ and overpredicting increasingly above it, HYSPLIT the more; track-core's highest values are 3 to 10
times below HYSPLIT's.

### 8.1 The step floor at long range

Prairie Grass needed a 1 s step floor near the source (`TRACK_CORE_DT_MIN`; 60 s until 2 December 2026, 1 s since). `captex/dt_floor_check.py`
(28 Oct 2026) reran track-core's four members of every CAPTEX and ETEX episode at both floors with the current code.

| Episode | Shortest step the cells allow | RANK, 60 s floor | RANK, 1 s floor | FB 60 s / 1 s | RANK between members, one floor / across floors |
| --- | --- | --- | --- | --- | --- |
| CAPTEX 2, 27 km | 273 s | 2.88 | 2.90 | +0.45 / +0.45 | 3.89–3.92 / 3.90–3.93 |
| CAPTEX 1, 10 km | 89 s | 2.18 | 2.17 | +0.12 / +0.11 | 3.83–3.87 / 3.78–3.86 |
| CAPTEX 2, 10 km | 111 s | 3.15 | 3.14 | +0.09 / +0.09 | 3.88–3.90 / 3.87–3.90 |
| CAPTEX 3, 10 km | 102 s | 1.67 | 1.69 | +1.24 / +1.24 | 3.87–3.90 / 3.88–3.92 |
| CAPTEX 4, 10 km | 104 s | 2.39 | 2.40 | +0.21 / +0.21 | 3.80–3.90 / 3.78–3.89 |
| CAPTEX 5, 10 km | 102 s | 2.78 | 2.79 | −0.08 / −0.07 | 3.84–3.95 / 3.80–3.90 |
| CAPTEX 7, 10 km | 112 s | 2.39 | 2.37 | −0.24 / −0.26 | 3.84–3.89 / 3.81–3.90 |
| Six AER releases pooled | | 2.54 | 2.53 | +0.20 / +0.20 | |
| ETEX-1, CFSR 0.5° | 152 s | 2.01 | 2.01 | +1.22 / +1.22 | 3.84–3.86 / 3.83–3.86 |

The shortest step is 0.75 of the smaller of the WRF and concentration cells at the fastest wind anywhere in the
meteorology (50 to 81 m/s, jet level). It is above 60 s in every episode, so the floor never acts. The scores
differ by member noise: members at one floor agree with each other as closely as members at different floors, and
RANK moves by at most 0.02. The current-code reruns also reproduce the stored members (pooled AER RANK 2.52) within
that noise. On grids of these sizes a 1 s floor changes nothing and costs nothing; it acts only on fine
concentration grids near a source, as at Prairie Grass.

### 8.2 The 1 s floor as the default

From 2 December 2026 the floor is 1 s. Two further checks came before the change.

**METREX**, on a 0.01° concentration grid, is the one long-range campaign where the 60 s floor can act
(0.75 of a cell is under 60 s above 11 m/s). `datem/run_datem.py run1 metrex` reran track-core's 486 releases at
1 s: pooled RANK 1.75 against 1.74 at 60 s (HYSPLIT 1.76), FB −0.08 at both.

**App runs.** `step_floor/bench.py` runs seven point-source cases set up as the application sets them up (1000
particles, 24 h, maximum step 10 min) at both floors, after a warm-up at each so compile time is left out:

| Case | WRF | Grid | 60 s | 1 s | Surface maximum, 1 s ÷ 60 s | Same cells (overlap) |
| --- | --- | --- | --- | --- | --- | --- |
| Gulf, 50 m release | 27 km | 0.05° | 4.7 s | 3.8 s | 0.98 | 0.85 |
| Scotland, 10 m | 9 km | 0.05° | 6.4 s | 6.1 s | 1.00 | 0.86 |
| Scotland, fine grid | 9 km | 0.01° | 6.9 s | 7.0 s | 0.98 | 0.76 |
| Greenland Sea, 10 m | 1 km | 0.01° | 2.2 s | 1.9 s | 0.99 | 0.96 |
| Greenland Sea, finest grid | 1 km | 0.005° | 1.9 s | 2.4 s | 1.00 | 0.95 |
| Greenland Sea, 100 m stack, 50 MW | 1 km | 0.005° | 1.9 s | 2.3 s | 1.08 | 0.87 |
| Scotland, trajectories | 9 km | | 23.3 s | 23.8 s | | |

Overlap is the share of the 60 s run's surface mass that the 1 s run puts in the same cells. Two runs at the
same floor differ as much (overlap 0.76, 0.87 and 0.85, maximum within 4 %, on the three cases repeated), so
on the grids the app offers (0.005° and coarser) the floor changes the result by no more than the random
numbers do, and costs at most a quarter more time. It acts where cells are tens of metres across, as in the
short-range campaigns of section 9.

### 8.3 Scoring concentration at every vertical sub-step

From 2 December 2026 concentration is scored at the end of every vertical turbulence sub-step, each with its
own share of the step. Before, a step's whole time went to the cell and layer the step ended in.

**Why it matters.** The step length follows the local wind: 0.75 of a concentration cell at the wind where
the step starts. Near the ground, where the wind is slow and changes fastest with height, steps are long;
higher up they are short. During a long step the vertical sub-steps (2 s near the ground) carry the particle
up and down, so a step that starts in the bottom layer often ends above it, and end-of-step scoring booked
its ground-level time to the layer above. With a 60 s floor every step is 60 s and the bias cancels; with
the 1 s floor it does not.

**How it was found.** The 1 s floor lowered track-core's Copenhagen FAC2 from 0.96 to 0.70.

- `mvk/copenhagen_floor.py` ran the 6 July 1979 case at floors of 60, 30, 10, 3 and 1 s, twice each with
  100 000 particles and six layers to 3 km. Every layer above 10 m was the same at every floor; only the
  scored 0 to 10 m layer moved (0.72 of the measured crosswind integral at 60 s, 0.62 at 1 s).
- `mvk/copenhagen_shear.py` tested the first suspect, the wind at the step's starting height used through
  the shear of a long step. With the wind made uniform in height the gap between the floors vanished (60 s
  ÷ 1 s 0.91, against 1.27), so shear was needed. A test switch moving the particle with the wind of each
  sub-step (`TRACK_CORE_SUBSTEP_WIND`) left it at 1.22, so the starting-height wind was not the cause.
- `verification/surface_layer_floor.py` then started particles uniformly through a convective layer with
  Copenhagen's own wind profile (0.85 m/s at 1 m, about 10 m/s at 50 m) on its 33 m grid. A correct model
  keeps every layer at 1.00:

| Layer | 0–5 m | 5–10 m | 10–20 m | 20–30 m | 30–50 m |
| --- | --- | --- | --- | --- | --- |
| 60 s floor, end of step | 1.01 | 1.02 | 1.01 | 1.01 | 1.00 |
| 1 s floor, end of step | **0.77** | **0.84** | 0.98 | 1.05 | 1.03 |
| 1 s floor, every sub-step | 1.00 | 1.00 | 1.01 | 1.00 | 1.00 |

With uniform wind all three keep the layers within 2 %. The engine's WRF regression reference changes only
in concentration: trajectories, masses and dry and wet deposition are identical.

**Effect on the campaigns** (section 9): Copenhagen FAC2 0.70 → 0.87 (FB −0.42 → −0.28); arc-maximum bias
at Indianapolis +0.21 → −0.18 and at Kincaid +0.90 → +0.08 (FAC2 0.26 → 0.36); Prairie Grass, Lillestrøm
and Sagebrush within 0.10 in FB (Sagebrush RANK 1.65 → 1.69).

**Cost.** `step_floor/bench.py` reruns the seven app cases of section 8.2 at 1 s with each scoring:

| Case | 1 s, end of step | 1 s, every sub-step | Surface maximum, ratio | Surface total, ratio | Same cells (overlap) |
| --- | --- | --- | --- | --- | --- |
| Gulf, 50 m release | 3.9 s | 4.1 s | 1.03 | 1.05 | 0.86 |
| Scotland, 10 m | 5.7 s | 5.3 s | 1.02 | 1.05 | 0.88 |
| Scotland, fine grid | 5.9 s | 6.1 s | 1.00 | 1.04 | 0.77 |
| Greenland Sea, 10 m | 2.1 s | 2.3 s | 1.02 | 1.01 | 0.96 |
| Greenland Sea, finest grid | 2.7 s | 2.5 s | 1.03 | 1.01 | 0.96 |
| Greenland Sea, 100 m stack, 50 MW | 2.7 s | 2.5 s | 1.11 | 1.00 | 0.91 |
| Scotland, trajectories | 4.7 s | 4.0 s | | | |

The run times differ by no more than they do between repeats (0.85 to 1.10), so the scoring costs nothing
measurable. The surface layer gains up to 5 % of its mass, the time that end-of-step scoring had booked to
the layers above, and the overlap matches that of two runs with different random numbers (0.76 to 0.87).

## 9. Every tracer campaign: both models against the measurements

30 October 2026. Twelve campaigns from 50 m to 3000 km, each run with both models from the same meteorology
and the same release, and scored against the campaign's own measurements. `campaigns_summary.py` collects
the scores into `results/campaigns_summary.{json,md}` and the figure below.

| Group | Campaigns | Source of data | Meteorology | Script |
| --- | --- | --- | --- | --- |
| Short range, surface | Prairie Grass, Sagebrush phase 1 | campaign reports | tower profiles, hourly | `prairie_grass/`, `sagebrush/run_psb1.py` |
| Short range, Model Validation Kit | Lillestrøm, Copenhagen, Indianapolis, Kincaid | MvK (harmo.org) | tower data per hour | `mvk/run_mvk.py` |
| Long range, DATEM | OKC80, ANATEX, ACURATE, INEL74, SRP76, METREX | NOAA ARL DATEM archive | NOAA's archived NARR, reanalysis and MM5 | `datem/run_datem.py` |
| Long range, earlier sections | CAPTEX, ETEX-1 | sections 7 and 8 | WRF, CFSR | `captex/run_captex.py` |

Paired scores (DATEM statmain, sampler by sampler) apply where the campaign gives sampler concentrations.
The Model Validation Kit and Prairie Grass give arc statistics per unit emission: the crosswind integral
(CY), the arc maximum and σy. Kincaid's kit file has no CY, so its row is the arc maximum.

![HYSPLIT and track-core against tracer measurements](results/fig/campaigns_summary.png)

*Fractional bias (dashed lines: a factor of 2) and FAC2 for every campaign. The FAC2 shown is the
fraction of all pairs within a factor of 2, zeros included, so it is small for the long-range campaigns.*

| Campaign | Range | Meteorology | n | FB HYSPLIT / track-core | FAC2 HYSPLIT / track-core | R HYSPLIT / track-core | RANK HYSPLIT / track-core |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Prairie Grass, 50 m arc (track-core as shipped) | 50 m | tower profiles | 62 | −1.55 / −0.67 | 0.00 / 0.45 | | |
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
| SRP76 (2 tracers) | 30–150 km | reanalysis 2.5° | 2638 | +0.90 / +1.27 | 0.10 / 0.07 | 0.21 / 0.07 | 1.44 / 1.15 |
| METREX (2 tracers) | 10–60 km | MM5 4 km | 6136 | −0.04 / −0.08 | 0.05 / 0.05 | 0.14 / 0.15 | 1.76 / 1.74 |
| CAPTEX release 2 | 300–1100 km | WRF 27 km | 382 | +0.39 / +0.45 | 0.24 / 0.20 | 0.81 / 0.79 | 2.95 / 2.86 |
| CAPTEX, 6 releases | 300–1100 km | WRF 10 km | 2154 | −0.04 / +0.20 | 0.13 / 0.11 | 0.63 / 0.60 | 2.67 / 2.52 |
| ACURATE | 300–1000 km | NARR 32 km | 3827 | −0.17 / −0.00 | 0.07 / 0.06 | 0.35 / 0.32 | 1.91 / 1.94 |
| OKC80 (2 tracers) | 600 km | NARR 32 km | 1183 | −1.47 / −1.57 | 0.00 / 0.01 | −0.02 / −0.01 | 1.18 / 1.21 |
| INEL74 | 1100–1500 km | reanalysis 2.5° | 1269 | +1.07 / +0.90 | 0.07 / 0.03 | 0.00 / 0.03 | 1.55 / 1.46 |
| ETEX-1 | to 2000 km | CFSR 0.5° | 3083 | +1.53 / +1.22 | 0.15 / 0.11 | 0.57 / 0.50 | 2.01 / 2.02 |
| ANATEX (3 tracers) | to 3000 km | NARR 32 km | 16466 | −0.97 / +0.21 | 0.08 / 0.09 | 0.12 / 0.21 | **1.55 / 1.98** |

Rows marked "as shipped" run track-core as it is since 2 December 2026: the 1 s step floor, with concentration
scored at every vertical sub-step. The others use the original 60 s floor and end-of-step scoring. The 1 s
floor with end-of-step scoring sits between the two, and section 9.1 quotes it where it explains a change. On
the long-range campaigns the two floors score the same (section 8); they were not rerun with sub-step
scoring.
Multi-tracer RANKs pool all tracers.

### 9.1 What the campaigns show

- **Long range, gridded meteorology (eight campaigns).** The two models score alike. On six of the eight
  (CAPTEX, ETEX, OKC80, ACURATE, INEL74, METREX) the RANKs are within 0.15 of each other. track-core is
  clearly ahead on ANATEX (1.98 against 1.55): HYSPLIT is a factor of about 2.5 low on all three tracers
  and track-core is nearly unbiased. HYSPLIT is ahead on SRP76 (1.44 against 1.15), where both overpredict.
- **The meteorology sets the level.** The campaigns on fine meteorology (CAPTEX on WRF) score 2.5 to 3.0;
  those on 2.5° reanalysis or with a missed low-level jet score 1.2 to 1.6 for both models. In OKC80 the
  measured plume crossed the 600 km arc in the 08:00 UTC period on 9 July 1980, carrying 60 % of all the
  measured tracer; both models put it there 3 hours later, and their arc totals agree period by period, so
  the timing error belongs to the NARR winds.
- **Short range, passive surface releases.** With the original 60 s floor track-core steps over the nearest arcs
  (Sagebrush FMS 12 %, against HYSPLIT's 42 %). With the 1 s floor it matches HYSPLIT's Sagebrush RANK
  (1.65 against 1.66; 1.69 as shipped) with the higher correlation, and leads at the 50 m Prairie Grass arc.
  Both models underpredict Sagebrush and Lillestrøm. Sub-step scoring changes Prairie Grass, Lillestrøm and
  Sagebrush by little (FB within 0.10).
- **Copenhagen: end-of-step scoring under the 1 s floor.** The 1 s floor alone lowered track-core's FAC2 from
  0.96 to 0.70 (FB −0.26 to −0.42); 20 of the 23 arcs fell, median ratio 0.84. Only the scored 0 to 10 m
  layer moved; every layer above it was the same at every floor. End-of-step scoring explains the change
  (section 8.3): scored at every sub-step, track-core has FB −0.28, FAC2 0.87 and r 0.85, against HYSPLIT's
  −0.33, 0.87 and 0.75. Both models still underpredict, by about a factor of 1.3.
- **Short range, buoyant stacks: mostly numerical.** With the original 60 s floor track-core's arc
  maxima at Indianapolis and Kincaid are 5 to 13 times too high (FB +1.47 and +1.74), while its crosswind
  integral is as good as HYSPLIT's. The plume reaches the ground in thin streaks one or two cells wide:
  particles cross the lowest layers in a few long steps and land in the same cells.
  - *The step floor.* With the 1 s floor the arc-maximum bias falls to +0.21 at Indianapolis (HYSPLIT +0.41)
    and +0.90 at Kincaid (HYSPLIT +0.14), and FAC2 rises to 0.20 and 0.26.
  - *Then the scoring.* Scored at every sub-step (as shipped), the bias is −0.18 at Indianapolis and +0.08
    at Kincaid, and FAC2 0.23 and 0.36, above HYSPLIT's 0.17 and 0.14. End-of-step scoring put each step's
    whole time in the one cell and layer where it ended, and near the ground, where the wind is slow, the
    steps are long (section 8.3); the arc maxima, which take the highest cells, felt that most.
    Indianapolis's σy is slightly wide (FB +0.49, HYSPLIT +0.30), and its crosswind integral is FB −0.39
    against HYSPLIT's −0.53.
  - *Plume rise.* `mvk/plume_rise_compare.py` compares the final rise of all 296 cases, HYSPLIT's from its
    log and track-core's from the engine's Briggs code. In stable hours track-core's plume rises higher than
    HYSPLIT's (median ratio HYSPLIT to track-core 0.83 at Indianapolis); in unstable hours HYSPLIT's rises
    higher (1.29 at Indianapolis, 1.50 at Kincaid). With the 60 s floor the rise difference barely tracks the
    error (Spearman +0.18 and −0.01).
  - *What remains at Kincaid.* As shipped, track-core's bias is −0.25 and −0.38 on hours where HYSPLIT's rise is
    lower or similar (HYSPLIT +0.73 and +0.32), +0.08 where HYSPLIT's is 1.25 to 2 times track-core's (HYSPLIT
    +0.48), and +0.38 on the 183 arcs where it is more than twice track-core's. On those arcs HYSPLIT
    underpredicts (−1.14), and its rise is often exactly twice the mixing depth, its cap. With end-of-step
    scoring at 1 s these four groups were +0.19, +0.16, +0.61 and +1.31: the large residual the earlier
    analysis put on plume rise was mostly scoring. The remaining pattern (track-core lower where its rise is
    higher, and the reverse) is what a rise difference would give, but the measurements lie between the
    two models, so copying HYSPLIT's rise is not supported.
  - The first Indianapolis hour (HYSPLIT 702 m, track-core 375 m), which first raised plume rise as the
    cause, is an outlier: track-core's figure is the neutral Briggs rise at the 94 m wind.

### 9.2 Method notes

- **Meteorology.** NOAA's archived ARL files: NARR 32 km for OKC80, ANATEX and ACURATE (`datem/narr.py`
  for track-core; ACURATE's 20 months cropped to 28–45° N, 90–68° W by `datem/crop_arl.py`, checked to give
  HYSPLIT identical trajectories); the 2.5° NCEP reanalysis for INEL74 and SRP76 (`etex/cfsr.py`, which
  now derives terrain and humidity when SHGT and SPHU are absent); METREX's 4 km MM5 (`datem/mm5.py`).
  HYSPLIT finds no flux fields in NARR and uses its TKE turbulence there.
- **Short-range meteorology.** The kit's hourly tower data and Sagebrush's 10-minute tables (transcribed
  from ARL-268 into `sagebrush/psb1_met.csv`) become single-column WRF files through `pg2wrf`, then ARL by
  `arw2arl`. Sagebrush uses whole-hour meteorology, so 10-minute changes inside an hour are lost.
- **Plume rise.** Both models use Briggs from the stated heat release (HYSPLIT through EMITIMES heat,
  track-core through `heat_mw`). Kincaid's heat comes from the kit's stack temperature, exit velocity and the
  9 m stack diameter.
- **Exclusions.** Lillestrøm's last period (u* 0, L −9999) and Indianapolis and Kincaid hours below the
  kit's quality 2.
- **Data quirks.** SRP76 writes 1 April 1976 as day 32 of March and midnight as hour 24; `read_table` rolls
  both over. SRP76's t3 emission is scaled from t2, so its absolute bias is uncertain. ANATEX's first
  24-hour sample begins before each release; the period containing the release is scored.
- **Ensembles.** Two to four members per model, as in sections 7 and 8.

## 10. Computational performance

| Run | HYSPLIT v5.2.2 | track-core |
| --- | --- | --- |
| CAPTEX on the AER 10 km WRF, 50 000 particles, 66 to 95 h, an M-series Mac (12 cores) | 5700 to 6300 s per run under x86-64 emulation, single-threaded | 8 to 10 s (all cores) |
| CAPTEX release 2 on the 27 km tutorial WRF | 1500 s (emulated) | 14 s |
| ETEX-1 on CFSR 0.5°, 50 000 particles, 92 h | 4650 s (emulated) | 7 s |
| Equivalence cases, 20 000 particles | 84 to 440 s on a 4 vCPU x86-64 Linux server (native) | 1 to 4 s on the M-series Mac |

HYSPLIT was emulated or on other hardware, so these are not identical-hardware measurements.

## 11. Limitations and uncertainties

- **One meteorological source per episode** (NOAA's WRF runs for CAPTEX, CFSR for ETEX, read as ARL).
  track-core's own native-WRF path is tested against HYSPLIT by the equivalence suite but not yet against
  tracer data.
- **The minimum mixing depth (200 m) and the entrainment-zone depth (0.2 zi)** were set on CAPTEX; ETEX,
  scored after they were fixed, is the independent check, on coarse meteorology.
- **ETEX's surface fields are diagnosed**, for track-core by `etex/cfsr.py` and for HYSPLIT by its own code;
  the two diagnoses differ (section 8).
- **Small ensembles** (2 to 4 runs). Members differ by under 0.1 in RANK, so site-to-site variation
  dominates the intervals.
- **Overlapping releases.** Release 7's samples may hold traces of releases 5 and 6, which neither model
  includes.
- **Synthetic verification** checks the numerics against the model's own turbulence formulas, not the
  formulas themselves.
- **HYSPLIT's internals.** Its stable-layer and residual-layer mixing differ from its documented formulas
  (section 3); without the source the cause cannot be confirmed.
- **Coarse or old meteorology for six campaigns** (section 9). INEL74 and SRP76 use 2.5° reanalysis;
  OKC80, ANATEX and ACURATE use 32 km NARR. Their scores test the meteorology as much as the models.
- **Short-range meteorology from towers.** One column per hour for the whole domain; no spatial variation.

## 12. Recommendations

1. **A native-WRF tracer test**: a WRF run for one tracer experiment, so track-core's own WRF path meets
   measurements.
2. **HYSPLIT's source** (available to registered users) to settle its stable-layer and residual-layer
   mixing.
3. **ETEX on finer meteorology:** a WRF run for October 1994 over Europe would test both models where
   CFSR's 0.5° and 6-hourly fields limit them most, near the source.
4. **Reproducibility:** seed the random numbers.
5. **The identical-hardware computational benchmark.**
6. **Convective plume rise:** a small residual at Kincaid (+0.38 where HYSPLIT's rise is more than twice
   track-core's, −0.25 to −0.38 where it is lower or similar) still follows the rise difference (section 9.1).
7. **Long range with sub-step scoring:** rerun CAPTEX, ETEX and the DATEM campaigns as shipped. Their
   scores here use end-of-step scoring; their grids are coarse enough that little should change.
8. **The shared Copenhagen underprediction** (about a factor of 1.3 for both models): test the
   single-tower meteorology against the release-height winds.

## References

Businger, J.A., Wyngaard, J.C., Izumi, Y. and Bradley, E.F. (1971) 'Flux-profile relationships in the
atmospheric surface layer', *Journal of the Atmospheric Sciences*, 28, pp. 181–189.

Chang, J.C. and Hanna, S.R. (2004) 'Air quality model performance evaluation', *Meteorology and
Atmospheric Physics*, 87, pp. 167–196.

Deardorff, J.W., Willis, G.E. and Stockton, B.H. (1980) 'Laboratory studies of the entrainment zone of a
convectively mixed layer', *Journal of Fluid Mechanics*, 100, pp. 41–64.

Draxler, R.R. (2006) 'The use of global and mesoscale meteorological model data to predict the transport
and dispersion of tracer plumes over Washington, D.C.', *Weather and Forecasting*, 21, pp. 383–394.

Draxler, R.R. and Hess, G.D. (1997) *Description of the HYSPLIT_4 modeling system*. NOAA Technical
Memorandum ERL ARL-224 (revised 2014). Silver Spring, MD: NOAA Air Resources Laboratory.

Draxler, R.R. and Hess, G.D. (1998) 'An overview of the HYSPLIT_4 modelling system for trajectories,
dispersion and deposition', *Australian Meteorological Magazine*, 47, pp. 295–308.

Draxler, R.R., Heffter, J.L. and Rolph, G.D. (2001) *DATEM: Data Archive of Tracer Experiments and
Meteorology*. Silver Spring, MD: NOAA Air Resources Laboratory. Available at:
https://www.arl.noaa.gov/research/dispersion/datem/ (Accessed: 16 October 2026).

Dyer, A.J. (1974) 'A review of flux-profile relationships', *Boundary-Layer Meteorology*, 7, pp. 363–372.

Ferber, G.J., Heffter, J.L., Draxler, R.R., Lagomarsino, R.J., Thomas, F.L., Dietz, R.N. and Benkovitz,
C.M. (1986) *Cross-Appalachian Tracer Experiment (CAPTEX '83) final report*. NOAA Technical Memorandum
ERL ARL-142. Silver Spring, MD: NOAA Air Resources Laboratory.

Hegarty, J., Draxler, R.R., Stein, A.F., Brioude, J., Mountain, M., Eluszkiewicz, J., Nehrkorn, T., Ngan,
F. and Andrews, A. (2013) 'Evaluation of Lagrangian particle dispersion models with measurements from
controlled tracer releases', *Journal of Applied Meteorology and Climatology*, 52, pp. 2623–2637.

Kantha, L.H. and Clayson, C.A. (2000) *Small scale processes in geophysical fluid flows*. San Diego:
Academic Press.

Ngan, F. and Stein, A.F. (2017) 'A long-term WRF meteorological archive for dispersion simulations:
application to controlled tracer experiments', *Journal of Applied Meteorology and Climatology*, 56,
pp. 2203–2220.

NOAA ARL (Air Resources Laboratory) (2026a) *HYSPLIT evaluation results using DATEM*. Available at:
http://web.archive.org/web/2026/https://www.arl.noaa.gov/hysplit/datem-tracer-evaluation/hysplit-evaluation-results-using-datem/ (Wayback Machine copy, accessed: 16 October 2026).

NOAA ARL (Air Resources Laboratory) (2026b) *HYSPLIT tutorial: CAPTEX release 2 data*. Available at:
https://www.ready.noaa.gov/documents/Tutorial/captex/ (Accessed: 16 October 2026).

Nodop, K., Connolly, R. and Girardi, F. (1998) 'The field campaigns of the European Tracer Experiment
(ETEX)', *Atmospheric Environment*, 32, pp. 4095–4108.

Stein, A.F., Draxler, R.R., Rolph, G.D., Stunder, B.J.B., Cohen, M.D. and Ngan, F. (2015) 'NOAA's HYSPLIT
atmospheric transport and dispersion modeling system', *Bulletin of the American Meteorological Society*,
96, pp. 2059–2077.

Stohl, A. (1998) 'Computation, accuracy and applications of trajectories: a review and bibliography',
*Atmospheric Environment*, 32, pp. 947–966.

Taylor, G.I. (1922) 'Diffusion by continuous movements', *Proceedings of the London Mathematical Society*,
s2-20, pp. 196–212.

Thomson, D.J. (1987) 'Criteria for the selection of stochastic models of particle trajectories in
turbulent flows', *Journal of Fluid Mechanics*, 180, pp. 529–556.

Wilson, J.D., Legg, B.J. and Thomson, D.J. (1983) 'Calculation of particle trajectories in the presence
of a gradient in turbulent-velocity variance', *Boundary-Layer Meteorology*, 27, pp. 163–169.

Data: NOAA ARL AER WRF CAPTEX meteorology (https://www.ready.noaa.gov/data/archives/wrfarw/, MD5-checked);
NOAA ARL CFSR ETEX meteorology (https://www.ready.noaa.gov/data/archives/cfsr/, MD5-checked);
NOAA ARL DATEM CAPTEX and ETEX measurement files (via https://web.archive.org/ copies of
`www.arl.noaa.gov/wp_arl/wp-content/uploads/documents/datem/`).
