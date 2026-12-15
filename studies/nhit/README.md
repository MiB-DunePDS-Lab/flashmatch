# Minimum NHits per flash (DUNE VD)

Scripts of the study documented in
`analyses_notes/flash_match/vd_min_nhit_study/vd_min_nhit_study.tex` (v2, Dec 2026).
Run them from the repository root with the Python environment active; every
script writes into its own run folders, never into the sample folders.

| Script | What it does |
|---|---|
| `nhit_chain.sh` | Full offline chain (`fm_distributions` → `fm_match_quality.py`) on one or more sample configs, each in `$OUT_DIR/<sample>/` |
| `nhit_scan.sh` | Offline NHits cut N (`min_flash_nhits`): `fm_maker` → `fm_LightGBM.py` → `fm_match_quality.py` in `minhits_N/`, likelihood inputs from `$PARAM_DIR` |
| `nhit_halftrain.sh` | Reruns the ML steps of `minhits_N/` with a fraction of the training events or another training seed |
| `train_fraction.py` | Wrapper used by `nhit_halftrain.sh` (fixed event split, reduced train/validation, seed) |
| `nhit_flash_study.py` | Flash-level study from `SolarNuAnaMerged.root` only (signal coverage, NHits spectra) |
| `nhit_event_match.py` | Event-by-event check that the offline cut equals the production cut |
| `nhit_compare.py` | v1 comparison (old workflow); also provides the loaders used by v2 |
| `nhit_compare_v2.py` | v2 comparison: paired bootstrap, iso-purity efficiency, training and workflow checks |

The study outputs are in `vd_testing_MLL_FM/nhit_study_v2/`; the note's
appendix lists the exact commands.
