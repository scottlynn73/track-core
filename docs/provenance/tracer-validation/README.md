# Tracer validation

track-core and NOAA HYSPLIT v5.2.2 run on the same meteorology with the same releases, scored against each
other and against measurements from tracer field campaigns, led by CAPTEX.

| File | What |
| --- | --- |
| [REPORT.md](REPORT.md) | the full validation report (19 October 2026, updated to December 2026): analytical verification, synthetic comparisons with HYSPLIT, the equivalence suite on native WRF, CAPTEX, ETEX-1, step-floor tests and the wider campaign comparison |
| [TRACER_CAMPAIGNS_REPORT.md](TRACER_CAMPAIGNS_REPORT.md) | the twelve tracer campaigns on their own (2 November 2026), from 50 m to 3000 km |
| `results/` | the numbers behind both reports (JSON and CSV), the campaign summary table and the verification log |
| `results/fig/` | the reports' figures |

The CAPTEX results are in `results/captex.json`, `results/captex_decomposition.json` and
`results/captex*_traj_check.json`, with figures `captex_releases.png`, `captex2_layers.png`,
`captex_decomposition.png` and `captex_traj_check.png`.

The reports name the scripts that produced each result (for example `captex/run_captex.py`). Those scripts
belong to the harness, which is not part of this repository; the names record how each number was made.
The Prairie Grass detail that `TRACER_CAMPAIGNS_REPORT.md` summarises is not included.

## Licence

This folder (the reports, `results/` and the figures) is licensed under the GNU General Public License,
version 3 (GPL-3.0); the full text is in [LICENSE](LICENSE). The rest of the repository is under its own
licence in the top-level `LICENSE`.
