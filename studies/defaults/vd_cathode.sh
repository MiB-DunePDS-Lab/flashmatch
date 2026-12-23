#!/bin/bash
# MLL defaults for SolarNuAna, VD: cathode radius and NHits cut with the walls neglected
# (adj_cathode_only), on the 400 cm production and with its parametrizer. One stage per call:
#   lambda    fm_maker for the grid rRRR_nN, R in $RADII, N in $NHITS (lambda' needs no training)
#   mll       mll_scan.py on every run, all events (and the test split in mll_test/)
#   clf       full chain (LightGBM, match quality) of the runs named in $CLF, then 3 more seeds
#   compare   ellipse_compare.py (classifier, test split) against $REF and, if set, $BEST
# SAMPLE selects another production (the flash-parameter reruns); the parametrizer stays the
# 400 cm one, as LArSoft reads a single set of likelihood inputs.
#
# Usage:  studies/defaults/vd_cathode.sh STAGE
#         CLF="r100_n3 r200_n3" studies/defaults/vd_cathode.sh clf
#         SAMPLE=configs/X.json SCAN=... RADII="200 300" NHITS=6 studies/defaults/vd_cathode.sh lambda
set -euo pipefail

REPO=$(cd "$(dirname "$0")/../.." && pwd)
A=/Users/federico/PhD/LowEnergy/flashmatch/data/vd_testing_MLL_FM/anode
SAMPLE=${SAMPLE:-$REPO/configs/vd_nuecc_with_bkg_3hits_v11_ellipses400.json}
BASE=$A/bkg_ellipse/runs_truthsplit/with_bkg_3hits_v11_ellipses400
SCAN=${SCAN:-$A/defaults/vd_cathode}
RADII=${RADII:-"100 125 150 175 200 250 300 400"}
NHITS=${NHITS:-"3 4 5 6"}
CLF=${CLF:-"r100_n3 r150_n3 r200_n3 r250_n3 r300_n3 r400_n3 r100_n6"}
REF=${REF:-r100_n6}
source ~/CERN/env/bin/activate >/dev/null 2>&1 || true
cd "$REPO"

scan() {
  SAMPLE_JSON=$SAMPLE SCAN_DIR=$SCAN PARAM_DIR=$BASE EXTRA='{"adj_cathode_only": true}' \
    bash studies/anode/ellipse_scan.sh "$@"
}

spec() { echo "r$1_n$2={\"adj_ellipse_r\":[$1],\"min_flash_nhits\":$2}"; }

case "${1:-}" in
  lambda)
    specs=()
    for n in $NHITS; do for r in $RADII; do specs+=("$(spec "$r" "$n")"); done; done
    STEPS=maker scan "${specs[@]}"
    ;;
  mll)
    python studies/defaults/mll_scan.py "$SCAN" --ref "$REF"
    python studies/defaults/mll_scan.py "$SCAN" --ref "$REF" --test-only --out "$SCAN/mll_test"
    ;;
  clf)
    specs=() runs=()
    for name in $CLF; do
      r=${name#r}; r=${r%_n*}; n=${name##*_n}
      specs+=("$(spec "$r" "$n")"); runs+=("$SCAN/$name")
    done
    STEPS="lgbm mq" scan "${specs[@]}"
    OUT_DIR=$SCAN/seeds FRACTIONS="1.0" SEEDS="1 2 3" bash studies/anode/bkg_learning_curve.sh "${runs[@]}"
    ;;
  compare)
    python studies/anode/ellipse_compare.py "$SCAN" --ref "$REF"
    if [ -n "${BEST:-}" ]; then
      python studies/anode/ellipse_compare.py "$SCAN" --ref "$BEST" --out "$SCAN/compare_ref_$BEST"
    fi
    ;;
  *) awk 'NR > 1 && !/^#/ {exit} NR > 1' "$0"; exit 1 ;;
esac
