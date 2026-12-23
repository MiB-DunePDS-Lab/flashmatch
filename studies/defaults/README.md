# MLL defaults for SolarNuAna (DUNE VD, then HD)

Scripts of the study documented in
`analyses_notes/flash_match/fcl_defaults/fcl_defaults.tex` (Dec 2026): new SolarNuAna fcl
values for `FlashMatchBy: "maximumlikelihood"`, cathode flashes only (`adj_cathode_only`).
Run the Python scripts from the repository root with the Python environment active.

| Script | What it does |
|---|---|
| `vd_cathode.sh` | VD driver, one stage per call: `lambda` (`fm_maker` on the grid `rRRR_nN` of cathode radius × NHits cut, walls dropped, 400 cm production and its parametrizer), `mll` (`mll_scan.py`), `clf` (LightGBM and match quality of the runs in `$CLF`, plus 3 seeds), `compare` (`ellipse_compare.py`) |
| `mll_scan.py` | λ′ efficiency (the lowest NLL/n², what LArSoft's MLL keeps), wrong-match and no-candidate fractions of every run of a scan, on all events or on the test split; paired differences to a reference, drift and energy bins, curves against the cathode radius per NHits cut |
| `flash_params.py` | flash-building reruns (`OpFlashAlgoRad`, `OpFlashAlgoMaxTime`) against the 400 cm production restricted to their events (`studies/anode/bkg_matched_subset.py`): λ′ on all events and the classifier on the test events of each configuration, matched by truth key across productions, paired differences overall and per drift bin. Runs: `SAMPLE=configs/<production>.json SCAN=<dir>/<production> RADII="200 300" NHITS=6 vd_cathode.sh lambda`, then `CLF="r200_n6 r300_n6" ... vd_cathode.sh clf` |
