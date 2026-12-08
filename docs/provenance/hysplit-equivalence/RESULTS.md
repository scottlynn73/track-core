# track-core against HYSPLIT: results

20000 particles per run, 4 runs per model per dispersion case.

## Trajectories

AHTD: mean horizontal distance between the track-core and HYSPLIT trajectories over the run. RHTD: separation at the end as a percentage of the HYSPLIT path length. Reference: the same statistics for HYSPLIT against itself started one WRF grid cell away (median of 8 offsets).

| Met | Start | n | track-core AHTD km (median) | track-core RHTD % | Mean height diff m | HYSPLIT 1-cell AHTD km | HYSPLIT 1-cell RHTD % | track-core within 1-cell sensitivity |
|---|---|---|---|---|---|---|---|---|
| feb19 | 10 m | 9 | 14.9 | 7.4 | 8 | 35.0 | 14.2 | 100 % |
| feb19 | 100 m | 9 | 5.8 | 2.2 | 27 | 38.2 | 14.3 | 100 % |
| feb19 | 500 m | 9 | 7.3 | 2.7 | 37 | 43.9 | 13.1 | 100 % |
| feb19 | 1500 m | 9 | 8.8 | 3.6 | 49 | 40.3 | 14.8 | 100 % |
| feb19 | 3000 m | 9 | 8.2 | 2.5 | 52 | 35.0 | 5.6 | 89 % |
| mar26 | 10 m | 9 | 23.7 | 4.7 | 144 | 84.3 | 13.7 | 67 % |
| mar26 | 100 m | 9 | 19.8 | 2.7 | 60 | 68.8 | 12.0 | 78 % |
| mar26 | 500 m | 9 | 83.7 | 16.5 | 191 | 109.4 | 20.7 | 67 % |
| mar26 | 1500 m | 9 | 21.9 | 5.7 | 175 | 109.0 | 15.9 | 100 % |
| mar26 | 3000 m | 9 | 39.6 | 7.3 | 386 | 62.0 | 8.8 | 89 % |
| greenland9 | 10 m | 9 | 11.7 | 7.7 | 7 | 12.1 | 6.8 | 67 % |
| greenland9 | 100 m | 9 | 12.1 | 8.7 | 14 | 13.8 | 6.4 | 67 % |
| greenland9 | 500 m | 9 | 7.2 | 5.5 | 27 | 24.0 | 8.7 | 89 % |
| greenland9 | 1500 m | 9 | 4.0 | 1.6 | 90 | 13.0 | 4.8 | 89 % |
| greenland9 | 3000 m | 9 | 4.4 | 2.4 | 165 | 12.2 | 3.1 | 78 % |
| greenland3 | 10 m | 9 | 4.1 | 22.2 | 49 | 3.9 | 10.6 | 44 % |
| greenland3 | 100 m | 8 | 7.0 | 28.7 | 58 | 5.3 | 9.8 | 50 % |
| greenland3 | 500 m | 7 | 2.9 | 4.0 | 109 | 7.1 | 15.3 | 57 % |
| greenland3 | 1500 m | 8 | 1.1 | 1.2 | 79 | 6.2 | 9.2 | 88 % |
| greenland3 | 3000 m | 9 | 1.3 | 2.2 | 172 | 3.9 | 3.7 | 67 % |
| uk | 10 m | 9 | 20.9 | 8.9 | 71 | 14.0 | 6.5 | 11 % |
| uk | 100 m | 9 | 24.2 | 6.5 | 23 | 63.6 | 16.3 | 56 % |
| uk | 500 m | 9 | 9.2 | 6.8 | 49 | 54.7 | 18.7 | 89 % |
| uk | 1500 m | 9 | 6.5 | 1.8 | 52 | 30.0 | 7.2 | 100 % |
| uk | 3000 m | 9 | 1.8 | 0.6 | 33 | 20.6 | 4.8 | 100 % |

![trajectory scatter](fig/traj_scatter.png)

![feb19](fig/traj_feb19.png)
![mar26](fig/traj_mar26.png)
![greenland9](fig/traj_greenland9.png)
![greenland3](fig/traj_greenland3.png)
![uk](fig/traj_uk.png)

## Back trajectories

The same start points as arrival points at hour 23, followed back to hour 0. Pairs are compared in integration order over the hours both are inside the WRF domain; 'left domain' counts back trajectories that left it before hour 0 (air that entered the domain less than 23 h before arrival).

| Met | Arrival height | n | track-core AHTD km (median) | track-core RHTD % | Mean height diff m | HYSPLIT 1-cell AHTD km | track-core within 1-cell sensitivity | Left domain HYSPLIT / track-core | Same exit hour |
|---|---|---|---|---|---|---|---|---|---|
| feb19 | 10 m | 9 | 14.4 | 4.7 | 52 | 34.4 | 78 % | 0 / 0 | 9 of 9 |
| feb19 | 100 m | 9 | 6.5 | 3.2 | 73 | 44.4 | 100 % | 0 / 0 | 9 of 9 |
| feb19 | 500 m | 9 | 6.3 | 2.9 | 72 | 46.7 | 100 % | 0 / 0 | 9 of 9 |
| feb19 | 1500 m | 9 | 4.7 | 3.5 | 41 | 42.7 | 100 % | 0 / 0 | 9 of 9 |
| feb19 | 3000 m | 9 | 8.8 | 3.2 | 52 | 35.7 | 89 % | 1 / 1 | 8 of 9 |
| mar26 | 10 m | 9 | 15.0 | 11.1 | 56 | 43.5 | 89 % | 0 / 0 | 9 of 9 |
| mar26 | 100 m | 9 | 27.2 | 5.0 | 81 | 42.6 | 56 % | 1 / 1 | 8 of 9 |
| mar26 | 500 m | 9 | 13.1 | 5.6 | 47 | 36.5 | 89 % | 1 / 1 | 9 of 9 |
| mar26 | 1500 m | 9 | 13.5 | 4.7 | 76 | 46.1 | 78 % | 1 / 1 | 9 of 9 |
| mar26 | 3000 m | 9 | 11.4 | 2.3 | 93 | 40.4 | 100 % | 1 / 1 | 8 of 9 |
| greenland9 | 10 m | 9 | 11.2 | 6.9 | 90 | 12.8 | 33 % | 7 / 6 | 5 of 9 |
| greenland9 | 100 m | 9 | 9.2 | 5.3 | 96 | 12.3 | 44 % | 6 / 5 | 5 of 9 |
| greenland9 | 500 m | 9 | 10.9 | 4.7 | 114 | 22.3 | 78 % | 6 / 6 | 6 of 9 |
| greenland9 | 1500 m | 9 | 15.6 | 4.0 | 104 | 13.3 | 56 % | 8 / 8 | 2 of 9 |
| greenland9 | 3000 m | 9 | 4.5 | 2.4 | 101 | 12.3 | 78 % | 9 / 9 | 5 of 9 |
| greenland3 | 10 m | 9 | 9.7 | 29.9 | 117 | 12.1 | 56 % | 9 / 9 | 0 of 9 |
| greenland3 | 100 m | 9 | 13.1 | 19.6 | 168 | 12.0 | 44 % | 8 / 9 | 5 of 9 |
| greenland3 | 500 m | 8 | 2.2 | 4.5 | 86 | 6.3 | 88 % | 7 / 8 | 5 of 8 |
| greenland3 | 1500 m | 9 | 4.2 | 8.3 | 90 | 4.9 | 78 % | 9 / 9 | 3 of 9 |
| greenland3 | 3000 m | 9 | 0.6 | 1.1 | 49 | 3.8 | 89 % | 9 / 9 | 3 of 9 |
| uk | 10 m | 9 | 11.2 | 4.9 | 24 | 12.7 | 78 % | 0 / 0 | 9 of 9 |
| uk | 100 m | 9 | 21.8 | 5.2 | 25 | 15.9 | 78 % | 2 / 2 | 8 of 9 |
| uk | 500 m | 9 | 2.5 | 1.0 | 25 | 14.6 | 100 % | 2 / 2 | 8 of 9 |
| uk | 1500 m | 9 | 2.1 | 2.3 | 27 | 17.2 | 100 % | 1 / 1 | 9 of 9 |
| uk | 3000 m | 9 | 1.2 | 2.0 | 24 | 12.7 | 89 % | 1 / 1 | 9 of 9 |

![back trajectory scatter](fig/traj_back_scatter.png)

![feb19 back](fig/traj_back_feb19.png)
![mar26 back](fig/traj_back_mar26.png)
![greenland9 back](fig/traj_back_greenland9.png)
![greenland3 back](fig/traj_back_greenland3.png)
![uk back](fig/traj_back_uk.png)

## Dispersion

Rank: HYSPLIT's combined statistic R² + (1 − |FB|/2) + FMS/100 + (1 − KS/100), 0 to 4. HYSPLIT–HYSPLIT: every pair of HYSPLIT runs (different random numbers). track-core–HYSPLIT: every track-core run against every HYSPLIT run. Total ratio: track-core total ÷ HYSPLIT total over the grid.

| Case | Field | Rank H–H median (min) | Rank T–H median | FB T–H | R T–H | FMS % T–H | KS % H–H / T–H | Total ratio T/H | Verdict |
|---|---|---|---|---|---|---|---|---|---|
| gas_feb19 | air, lowest layer, hourly | 3.59 (3.58) | 3.21 | -0.02 | 0.89 | 55 | 2 / 13 | 0.98 | outside HYSPLIT run-to-run spread |
| gas_feb19 | air, all layers, hourly | 3.74 (3.74) | 3.34 | +0.03 | 0.90 | 60 | 1 / 5 | 1.04 | outside HYSPLIT run-to-run spread |
| gas_feb19 | air, lowest layer, time-integrated | 3.79 (3.76) | 3.59 | -0.02 | 0.98 | 74 | 3 / 10 | 0.98 | close (within 0.3 rank of the spread) |
| gas_surface_uk | air, lowest layer, hourly | 3.35 (3.34) | 2.89 | +0.31 | 0.86 | 41 | 1 / 11 | 1.37 | outside HYSPLIT run-to-run spread |
| gas_surface_uk | air, all layers, hourly | 3.41 (3.41) | 2.99 | +0.19 | 0.86 | 44 | 0 / 9 | 1.21 | outside HYSPLIT run-to-run spread |
| gas_surface_uk | air, lowest layer, time-integrated | 3.75 (3.74) | 3.38 | +0.31 | 0.96 | 68 | 2 / 8 | 1.37 | outside HYSPLIT run-to-run spread |
| gas_greenland | air, lowest layer, hourly | 3.77 (3.76) | 3.18 | -0.02 | 0.95 | 35 | 1 / 6 | 0.97 | outside HYSPLIT run-to-run spread |
| gas_greenland | air, all layers, hourly | 3.81 (3.80) | 3.13 | +0.01 | 0.95 | 41 | 1 / 18 | 1.01 | outside HYSPLIT run-to-run spread |
| gas_greenland | air, lowest layer, time-integrated | 3.80 (3.79) | 3.29 | -0.02 | 0.99 | 42 | 1 / 9 | 0.97 | outside HYSPLIT run-to-run spread |
| gas_two_files | air, lowest layer, hourly | 3.64 (3.63) | 3.28 | +0.19 | 0.97 | 66 | 2 / 23 | 1.21 | outside HYSPLIT run-to-run spread |
| gas_two_files | air, all layers, hourly | 3.79 (3.78) | 3.38 | +0.14 | 0.96 | 71 | 1 / 19 | 1.15 | outside HYSPLIT run-to-run spread |
| gas_two_files | air, lowest layer, time-integrated | 3.82 (3.81) | 3.42 | +0.19 | 0.99 | 78 | 3 / 25 | 1.21 | outside HYSPLIT run-to-run spread |
| settling_20um | air, lowest layer, hourly | 3.69 (3.67) | 3.14 | -0.16 | 0.98 | 56 | 2 / 31 | 0.85 | outside HYSPLIT run-to-run spread |
| settling_20um | air, all layers, hourly | 3.75 (3.74) | 3.22 | -0.11 | 0.97 | 55 | 1 / 22 | 0.90 | outside HYSPLIT run-to-run spread |
| settling_20um | air, lowest layer, time-integrated | 3.86 (3.83) | 3.45 | -0.16 | 0.99 | 75 | 4 / 21 | 0.85 | outside HYSPLIT run-to-run spread |
| settling_20um | deposition, total | 3.83 (3.82) | 3.49 | +0.02 | 0.98 | 77 | 4 / 23 | 1.02 | outside HYSPLIT run-to-run spread |
| dry_dep_gas | air, lowest layer, hourly | 3.66 (3.65) | 3.30 | +0.04 | 0.94 | 58 | 2 / 14 | 1.04 | outside HYSPLIT run-to-run spread |
| dry_dep_gas | air, all layers, hourly | 3.78 (3.78) | 3.35 | -0.02 | 0.93 | 63 | 1 / 13 | 0.98 | outside HYSPLIT run-to-run spread |
| dry_dep_gas | air, lowest layer, time-integrated | 3.86 (3.83) | 3.69 | +0.04 | 0.99 | 85 | 3 / 12 | 1.04 | close (within 0.3 rank of the spread) |
| dry_dep_gas | deposition, total | 3.83 (3.78) | 3.48 | +0.39 | 0.99 | 82 | 3 / 13 | 1.48 | close (within 0.3 rank of the spread) |
| dry_dep_so2_resistance | air, lowest layer, hourly | 3.65 (3.64) | 3.17 | +0.25 | 0.92 | 59 | 1 / 15 | 1.28 | outside HYSPLIT run-to-run spread |
| dry_dep_so2_resistance | air, all layers, hourly | 3.77 (3.76) | 3.26 | +0.13 | 0.92 | 62 | 1 / 14 | 1.14 | outside HYSPLIT run-to-run spread |
| dry_dep_so2_resistance | air, lowest layer, time-integrated | 3.85 (3.84) | 3.56 | +0.25 | 0.99 | 83 | 3 / 12 | 1.28 | close (within 0.3 rank of the spread) |
| dry_dep_so2_resistance | deposition, total | 3.79 (3.75) | 2.93 | -0.55 | 0.96 | 56 | 3 / 27 | 0.57 | outside HYSPLIT run-to-run spread |
| wet_removal | air, lowest layer, hourly | 3.37 (3.35) | 2.73 | -0.30 | 0.89 | 39 | 2 / 31 | 0.74 | outside HYSPLIT run-to-run spread |
| wet_removal | air, all layers, hourly | 3.63 (3.62) | 2.86 | -0.25 | 0.85 | 51 | 1 / 26 | 0.78 | outside HYSPLIT run-to-run spread |
| wet_removal | air, lowest layer, time-integrated | 3.61 (3.59) | 2.95 | -0.30 | 0.93 | 52 | 4 / 28 | 0.74 | outside HYSPLIT run-to-run spread |
| wet_removal | deposition, total | 3.91 (3.88) | 3.26 | +0.16 | 0.82 | 74 | 2 / 7 | 1.17 | outside HYSPLIT run-to-run spread |
| decay | air, lowest layer, hourly | 3.71 (3.70) | 3.29 | +0.07 | 0.91 | 63 | 2 / 14 | 1.07 | outside HYSPLIT run-to-run spread |
| decay | air, all layers, hourly | 3.80 (3.80) | 3.28 | +0.08 | 0.92 | 61 | 1 / 13 | 1.08 | outside HYSPLIT run-to-run spread |
| decay | air, lowest layer, time-integrated | 3.89 (3.87) | 3.68 | +0.07 | 0.98 | 89 | 4 / 14 | 1.07 | close (within 0.3 rank of the spread) |
| conversion | air, lowest layer, hourly SO2 | 3.70 (3.69) | 3.29 | +0.07 | 0.90 | 64 | 2 / 14 | 1.07 | outside HYSPLIT run-to-run spread |
| conversion | air, all layers, hourly SO2 | 3.80 (3.80) | 3.27 | +0.08 | 0.91 | 60 | 1 / 13 | 1.08 | outside HYSPLIT run-to-run spread |
| conversion | air, lowest layer, time-integrated SO2 | 3.88 (3.86) | 3.68 | +0.07 | 0.98 | 89 | 4 / 12 | 1.07 | close (within 0.3 rank of the spread) |
| conversion | air, lowest layer, hourly SO4 | 3.38 (3.36) | 2.95 | -0.08 | 0.73 | 59 | 2 / 14 | 0.92 | outside HYSPLIT run-to-run spread |
| conversion | air, all layers, hourly SO4 | 3.65 (3.64) | 3.18 | -0.03 | 0.79 | 70 | 1 / 13 | 0.97 | outside HYSPLIT run-to-run spread |
| conversion | air, lowest layer, time-integrated SO4 | 3.62 (3.58) | 3.32 | -0.08 | 0.92 | 64 | 4 / 13 | 0.92 | close (within 0.3 rank of the spread) |
| dust | air, lowest layer, hourly | 2.13 (2.03) | 0.18 | +1.96 | 0.11 | 7 | 6 / 92 | 86.88 | outside HYSPLIT run-to-run spread |
| dust | air, all layers, hourly | 2.47 (2.45) | 0.33 | +1.95 | 0.29 | 11 | 3 / 89 | 82.96 | outside HYSPLIT run-to-run spread |
| dust | air, lowest layer, time-integrated | 2.64 (2.48) | 0.73 | +1.96 | 0.37 | 29 | 8 / 74 | 86.88 | outside HYSPLIT run-to-run spread |
| dust | deposition, total | 2.33 (2.25) | 0.57 | +1.97 | 0.31 | 25 | 6 / 80 | 134.05 | outside HYSPLIT run-to-run spread |

| Case | Process | Plume centre separation km, H–H / T–H | Run time s, HYSPLIT / track-core |
|---|---|---|---|
| gas_feb19 | Transport and turbulence (passive gas) | 3.3 / 24.2 | 83 / 1 |
| gas_surface_uk | Transport and turbulence, surface release, 48 h | 1.3 / 13.6 | 231 / 4 |
| gas_greenland | Transport and turbulence, complex terrain (9 km) | 0.5 / 21.5 | 162 / 1 |
| gas_two_files | Transport across two met files (night release, 300 m) | 2.6 / 17.6 | 161 / 2 |
| settling_20um | Gravitational settling and settling deposition (20 µm) | 0.6 / 20.2 | 130 / 2 |
| dry_dep_gas | Dry deposition, explicit velocity 0.01 m/s | 1.9 / 15.0 | 114 / 1 |
| dry_dep_so2_resistance | Dry deposition, resistance method (SO2) | 2.0 / 15.9 | 116 / 1 |
| wet_removal | Wet removal (particles, HYSPLIT suggested 8e-5 in/below cloud) | 6.1 / 71.9 | 440 / 1 |
| decay | Radioactive decay (half-life 6 h) | 1.6 / 3.3 | 114 / 1 |
| conversion | Conversion SO2 -> SO4 (10 %/h, mass factor 1.5) | 0.9 / 3.2 | 84 / 1 |
| dust | HYSPLIT simplified dust emission, Q = 0.01 u*^4 A (PM10) | 10.5 / 79.9 | 4 / 1 |

![gas_feb19](fig/disp_gas_feb19.png)
![gas_surface_uk](fig/disp_gas_surface_uk.png)
![gas_greenland](fig/disp_gas_greenland.png)
![gas_two_files](fig/disp_gas_two_files.png)
![settling_20um](fig/disp_settling_20um.png)
![dry_dep_gas](fig/disp_dry_dep_gas.png)
![dry_dep_so2_resistance](fig/disp_dry_dep_so2_resistance.png)
![wet_removal](fig/disp_wet_removal.png)
![decay](fig/disp_decay.png)
![conversion](fig/disp_conversion.png)
![dust](fig/disp_dust.png)
