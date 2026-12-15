# Near-anode events without a signal flash (DUNE VD)

Scripts of the study documented in
`analyses_notes/flash_match/anode/anode.tex` (Dec 2026). Run the Python scripts
from the repository root with the Python environment active.

| Script | What it does |
|---|---|
| `run_prod_gpvm.sh` | SolarNuAna on files 1-12 of `dataset_vd_nuecc_pure.list` (signal-only reco2), 2 jobs in parallel, inside the SL7 container on the gpvm |
| `anode_adjacency.py` | Step 1: where clustered events lose their signal flash (time window, ellipse, NHits, preselection, no plane-0 signal flash), the flash position resolution and offline scans of the ellipse, NHits and MaxPE/PE cuts |

Production (gpvm):
- Code: `/exp/dune/app/users/fgalizzi/fm` (dunesw v11_01_00d00, e28:prof). duneana branch `fgalizzi_fm_debug` from `fgalizzi_mll_flashmatch`, plus:
  - the PE x purity cheat;
  - the `SaveAllOpHits` and `SaveTruePhotons` options.
- fcl: `to_claude/anode/custom_vd_solar_pure_cheat_3hits.fcl`, local and not committed. It is the user's `custom_vd_solar_pure_cheat_3hits.fcl` plus:
  - `LikelihoodInputDir: "/exp/dune/data/users/fgalizzi/public/LikelihoodInputDir/"`;
  - `SaveAllOpHits: true` and `SaveTruePhotons: true`.
- Outputs: `/exp/dune/data/users/fgalizzi/to_claude/anode/prod/anode_fNN.root`. Copies are in `vd_testing_MLL_FM/anode/prod/`; the analysis outputs are in `vd_testing_MLL_FM/anode/adjacency/`.
