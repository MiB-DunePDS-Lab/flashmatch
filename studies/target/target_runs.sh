#!/bin/bash
# Runs of the cheat-target study on one sample, one folder per criterion:
#   $OUT_DIR/<criterion>/<sample>/        full chain with target_flash = <criterion>
#   $OUT_DIR/<criterion>/<sample>_seedS/  ML steps retrained with seed S on the same features
# The baseline (SolarNuAna MatchedOpFlash) is the NHits-study production run and its seeds.
#
# Usage:  OUT_DIR=... studies/target/target_runs.sh [SAMPLE_JSON]
# Environment: CRITERIA (default "max_pe max_signal_pe"), SEEDS (default "1 2 3 4")
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../.." && pwd)
: "${OUT_DIR:?set OUT_DIR}"
SAMPLE_JSON=${1:-$REPO/configs/vd_nuecc_with_bkg_3hits.json}
CRITERIA=${CRITERIA:-"max_pe max_signal_pe"}
SEEDS=${SEEDS:-"1 2 3 4"}
name=$(basename "$SAMPLE_JSON" .json); name=${name#vd_nuecc_}
source ~/CERN/env/bin/activate >/dev/null 2>&1 || true

(cd "$REPO" && root -l -b -q -e '.L fm_distributions.cpp++' -e '.L fm_parametrizer.cpp++' -e '.L fm_ana.cpp++' \
   -e '.L fm_Offline.cpp++' -e '.L fm_maker.cpp++' > /dev/null)

pids=()
for c in $CRITERIA; do
  OUT_DIR="$OUT_DIR/$c" ANA_OVERRIDES="{\"target_flash\": \"$c\"}" \
    "$REPO/studies/nhit/nhit_chain.sh" "$SAMPLE_JSON" & pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done

for c in $CRITERIA; do
  src="$OUT_DIR/$c/$name"
  for s in $SEEDS; do
    run="$OUT_DIR/$c/${name}_seed$s"
    mkdir -p "$run/configs"
    cp "$src"/configs/*.json "$run/configs/"
    python3 - "$run" <<'EOF'
import json, sys
from pathlib import Path
p = Path(sys.argv[1]) / "configs/sample.json"
s = json.loads(p.read_text())
s["input_dir"] = str(p.parent.parent) + "/"
p.write_text(json.dumps(s, indent=2) + "\n")
EOF
    for f in "$src"/MLL_Features_*.root; do ln -sf "$f" "$run/"; done
    for script in fm_LightGBM fm_match_quality; do
      (cd "$run" && python "$REPO/studies/nhit/train_fraction.py" 1.0 "$script" --train-seed "$s" > "log_$script.txt" 2>&1) \
        && echo "$script done: $run" || { echo "$script FAILED: $run"; exit 1; }
    done
  done
done
echo "Target runs finished: $OUT_DIR"
