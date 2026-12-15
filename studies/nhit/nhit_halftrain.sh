#!/bin/bash
# Training-size check: for every N, copy the run folder $SCAN_DIR/minhits_N into
# $SCAN_DIR/minhits_N_halftrain (feature file symlinked) and rerun fm_LightGBM.py and
# fm_match_quality.py with only FRACTION of the train/validation events
# (studies/nhit/train_fraction.py). The test events are the same as in minhits_N.
#
# With TRAIN_SEED=S the ranker and classifier are retrained with seed S on the same
# event split (training-variance check); SUFFIX names the new folders.
#
# Usage:  SCAN_DIR=... [FRACTION=0.5] [TRAIN_SEED=S] [SUFFIX=_halftrain] studies/nhit/nhit_halftrain.sh 3 6 10
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../.." && pwd)
: "${SCAN_DIR:?set SCAN_DIR}"
FRACTION=${FRACTION:-0.5}
SUFFIX=${SUFFIX:-_halftrain}
SEED_ARGS=()
[ -n "${TRAIN_SEED:-}" ] && SEED_ARGS=(--train-seed "$TRAIN_SEED")
source ~/CERN/env/bin/activate >/dev/null 2>&1 || true

for n in "$@"; do
  src="$SCAN_DIR/minhits_$n" run="$SCAN_DIR/minhits_${n}${SUFFIX}"
  mkdir -p "$run/configs"
  cp "$src"/configs/*.json "$run/configs/"
  python3 - "$run" <<'EOF'
import json, sys
from pathlib import Path
run = Path(sys.argv[1])
p = run / "configs/sample.json"
s = json.loads(p.read_text())
s["input_dir"] = str(run) + "/"
p.write_text(json.dumps(s, indent=2) + "\n")
EOF
  for f in "$src"/MLL_Features_*.root; do b=$(basename "$f"); ln -sf "$f" "$run/${b/_charge/}"; done
  for script in fm_LightGBM fm_match_quality; do
    (cd "$run" && python "$REPO/studies/nhit/train_fraction.py" "$FRACTION" "$script" ${SEED_ARGS[@]+"${SEED_ARGS[@]}"} > "log_$script.txt" 2>&1) \
      && echo "$script done: $run" || { echo "$script FAILED: $run"; exit 1; }
  done
done
