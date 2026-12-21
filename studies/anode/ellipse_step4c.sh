#!/bin/bash
# Near-anode study, step 4C: offline ellipse scan up to 400 cm on the 400 cm production
# (AdjOpFlashX/Y/Z = 400, the 5997 v11 jobs). One stage per call, in this order:
#   base      full chain on the 400 cm sample (runs_truthsplit/with_bkg_3hits_v11_ellipses400);
#             its parametrizer is used by every configuration of the scan
#   closure   200 cm and 100 cm emulated from it against the real productions (fm_maker only,
#             each with the parametrizer of the run it is compared with)
#   cathode   cathode radius and dT shapes, walls at 200 cm as in step 4B
#   walls     walls at 300 and 400 cm with the best fixed cathode radius (BEST_R)
#   robust    the best dT shape (BEST, a name of scan_configs.json) scaled by x0.8 and x1.2,
#             radii capped at the 400 cm envelope
#   m400      cathode radii and dT shapes again with the walls at 400 cm, in scan400_m400/
#             (fixed250 there is a link to scan400/fixed250_m400)
#   seeds     3 more trainings of every scan run that has none yet
#   compare   ellipse_compare.py against fixed200 and, if set, against fixed$BEST_R
#
# Usage:  studies/anode/ellipse_step4c.sh STAGE    (BEST_R=300 for walls, BEST=lin400_200 for robust)
#         SCAN=.../scan400_m400 for seeds and compare on the m400 scan
set -euo pipefail

REPO=$(cd "$(dirname "$0")/../.." && pwd)
A=/Users/federico/PhD/LowEnergy/flashmatch/data/vd_testing_MLL_FM/anode
SAMPLE=$REPO/configs/vd_nuecc_with_bkg_3hits_v11_ellipses400.json
BASE=$A/bkg_ellipse/runs_truthsplit/with_bkg_3hits_v11_ellipses400
SCAN=${SCAN:-$A/ellipse/scan400}
CHECKS=$A/ellipse/checks400
CONFIGS=$A/ellipse/shape/scan_configs.json
source ~/CERN/env/bin/activate >/dev/null 2>&1 || true
cd "$REPO"

scan() {  # ellipse_scan.sh on the 400 cm sample, walls at 200 cm unless the configuration says otherwise
  SAMPLE_JSON=$SAMPLE SCAN_DIR=$SCAN PARAM_DIR=$BASE EXTRA='{"adj_ellipse_r_other": 200}' \
    bash studies/anode/ellipse_scan.sh "$@"
}

case "${1:-}" in
  base)
    src=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['input_dir'])" "$SAMPLE")
    [ -e "$src/SolarNuAnaMerged.root" ] || { echo "missing $src/SolarNuAnaMerged.root"; exit 1; }
    OUT_DIR=$A/bkg_ellipse/runs_truthsplit ANA_OVERRIDES='{"split_key": "truth"}' \
      bash studies/nhit/nhit_chain.sh "$SAMPLE"
    ;;
  closure)
    SAMPLE_JSON=$SAMPLE SCAN_DIR=$CHECKS PARAM_DIR=$A/bkg_ellipse/runs_truthsplit/with_bkg_3hits_v11_ellipses200 \
      STEPS=maker bash studies/anode/ellipse_scan.sh 'closure200={"adj_ellipse_r":[200],"adj_ellipse_r_other":200}'
    SAMPLE_JSON=$SAMPLE SCAN_DIR=$CHECKS PARAM_DIR=$A/bkg_ellipse/runs/with_bkg_3hits_v11 \
      STEPS=maker bash studies/anode/ellipse_scan.sh 'closure100={"adj_ellipse_r":[100],"adj_ellipse_r_other":100}'
    python studies/anode/ellipse_closure.py "$CHECKS/closure200" $A/bkg_ellipse/runs_truthsplit/with_bkg_3hits_v11_ellipses200
    python studies/anode/ellipse_closure.py "$CHECKS/closure100" $A/bkg_ellipse/runs/with_bkg_3hits_v11
    ;;
  cathode)
    scan fixed100 fixed200 fixed250 fixed300 fixed400 \
         lin300_100 lin400_100 lin400_200 \
         opt400_b200 opt400_b300 opt400_b400 lin400_b200 lin400_b300 \
         'fixed100_m100={"adj_ellipse_r":[100],"adj_ellipse_r_other":100}'
    ;;
  walls)
    : "${BEST_R:?set BEST_R, the best fixed cathode radius of the cathode stage}"
    scan "fixed${BEST_R}_m300={\"adj_ellipse_r\":[${BEST_R}],\"adj_ellipse_r_other\":300}" \
         "fixed${BEST_R}_m400={\"adj_ellipse_r\":[${BEST_R}],\"adj_ellipse_r_other\":400}"
    ;;
  m400)
    SAMPLE_JSON=$SAMPLE SCAN_DIR=$A/ellipse/scan400_m400 PARAM_DIR=$BASE EXTRA='{"adj_ellipse_r_other": 400}' \
      bash studies/anode/ellipse_scan.sh fixed150 fixed200 fixed300 fixed400 opt400_b300 opt400_b400 lin400_b200
    ;;
  robust)
    : "${BEST:?set BEST, the best dT shape of the cathode stage}"
    specs=$(python3 - "$CONFIGS" "$BEST" <<'EOF'
import json, sys
cfg = json.load(open(sys.argv[1]))[sys.argv[2]]
for k in (0.8, 1.2):
    c = dict(cfg, adj_ellipse_r=[min(400.0, round(k * r, 1)) for r in cfg["adj_ellipse_r"]])
    print(f"{sys.argv[2]}_x{k}=" + json.dumps(c, separators=(",", ":")))
EOF
)
    args=()
    while IFS= read -r line; do args+=("$line"); done <<< "$specs"
    scan "${args[@]}"
    ;;
  seeds)
    todo=()
    for run in "$SCAN"/*/; do
      run=${run%/}; name=$(basename "$run")
      [[ $name == seeds || $name == compare* ]] && continue
      ls "$SCAN/seeds/$name"/f1.0_s3/MLL_MatchQuality_*_test_events.csv >/dev/null 2>&1 || todo+=("$run")
    done
    [ ${#todo[@]} -eq 0 ] && { echo "all runs have seeds"; exit 0; }
    OUT_DIR=$SCAN/seeds FRACTIONS="1.0" SEEDS="1 2 3" bash studies/anode/bkg_learning_curve.sh "${todo[@]}"
    ;;
  compare)
    python studies/anode/ellipse_compare.py "$SCAN" --ref fixed200
    if [ -n "${BEST_R:-}" ] && [ "$BEST_R" != 200 ]; then
      python studies/anode/ellipse_compare.py "$SCAN" --ref "fixed$BEST_R" --out "$SCAN/compare_ref$BEST_R"
    fi
    ;;
  *) awk 'NR > 1 && !/^#/ {exit} NR > 1' "$0"; exit 1 ;;
esac
