# Near-anode events without a signal flash (DUNE VD)

Scripts of the study documented in
`analyses_notes/flash_match/anode/anode.tex` (Dec 2026). Run the Python scripts
from the repository root with the Python environment active.

| Script | What it does |
|---|---|
| `run_prod_gpvm.sh` | SolarNuAna on files 1-12 of `dataset_vd_nuecc_pure.list` (signal-only reco2), 2 jobs in parallel, inside the SL7 container on the gpvm |
| `anode_adjacency.py` | Step 1: where clustered events lose their signal flash (time window, ellipse, NHits, preselection, no plane-0 signal flash), the flash position resolution and offline scans of the ellipse, NHits and MaxPE/PE cuts |
| `anode_centroid.py` | Step 1b (offline): flash Y/Z recomputed from the flash OpHits with other centroid estimators (hit threshold, PE power); `--points R:N` adds the coverage at other plane-0 radii and NHits cuts |
| `run_scan_gpvm.sh` | Step 1b (reruns): files 1-6 with one flash-building override each (`OpFlashAlgoRad`, `MinTime`, `MaxTime`, `HitDuplicates`, `WeightedTime`), outputs in `to_claude/anode/scan/<config>/` |
| `anode_scan.py` | Step 1b (reruns): compares each rerun configuration with the nominal production of files 1-6; `--points R:N` adds the coverage at other plane-0 radii and NHits cuts |
| `anode_upstream.py` | Step 2: cascade from true cathode photons to signal OpHits, flash and target; P(hit given photons) per OpDet |
| `bkg_matched_subset.py` | Step 3: the 100 cm background production (`with_bkg_3hits_v11`) restricted to the events of the 200 cm one |
| `bkg_steps_plots.py` | Step 3: matching efficiency vs drift of Oracle, GBDT, λ' and max PE for NHits ≥ 6 → 3, v10 → v11 and 100 → 200 cm, all on the same events (thesis-style ROOT figures) |
| `bkg_ellipse_compare.py` | Step 3: 100 vs 200 cm ellipse after the full offline chain (`studies/nhit/nhit_chain.sh`, run folders in `anode/bkg_ellipse/runs/`) |
| `ellipse_shape.py` | Step 4A: which drift dependence the ellipse needs. Signal coverage (signal-only files) against background candidates (200 cm production) for fixed, linear-in-dT, resolution-scaled and optimal radii; writes the shapes for the scan (`anode/ellipse/shape/`) |
| `ellipse_scan.sh` | Step 4: offline ellipse configurations (`adj_ellipse_*` in `ana_config`) on one production, same parametrizer and truth split, maker → LightGBM → match quality |
| `ellipse_closure.py` | Step 4: compares the `fm_maker` outputs of two runs event by event (e.g. 100 cm emulated from the 200 cm production against the 100 cm production) |
| `ellipse_compare.py` | Step 4: the scan configurations on the same test events: every method, paired differences to a reference, drift bins, efficiency against candidates per event; also reads the `rRRR_nN` runs of `studies/defaults` |

Production (gpvm):
- Code: `/exp/dune/app/users/fgalizzi/fm` (dunesw v11_01_00d00, e28:prof). duneana branch `fgalizzi_fm_debug` from `fgalizzi_mll_flashmatch`, plus:
  - the PE x purity cheat;
  - the `SaveAllOpHits` and `SaveTruePhotons` options.
- fcl: `to_claude/anode/custom_vd_solar_pure_cheat_3hits.fcl`, local and not committed. It is the user's `custom_vd_solar_pure_cheat_3hits.fcl` plus:
  - `LikelihoodInputDir: "/exp/dune/data/users/fgalizzi/public/LikelihoodInputDir/"`;
  - `SaveAllOpHits: true` and `SaveTruePhotons: true`.
- Outputs: `/exp/dune/data/users/fgalizzi/to_claude/anode/prod/anode_fNN.root`. Copies are in `vd_testing_MLL_FM/anode/prod/`; the analysis outputs are in `vd_testing_MLL_FM/anode/{adjacency,centroid,upstream,scan_results}/`.
- Reruns copied to `vd_testing_MLL_FM/anode/scan/<config>/`; `anode_scan.py` links `scan/nominal/` to the production files 1-6.
