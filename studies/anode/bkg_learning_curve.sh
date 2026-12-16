#!/bin/bash
# Learning curve: rerun fm_LightGBM.py and fm_match_quality.py of an existing run folder with
# a fraction of its train/validation events and another training seed
# (studies/nhit/train_fraction.py; the test events stay those of the run). Each point goes to
# $OUT_DIR/<run>/f<fraction>_s<seed>/, with the run's feature files linked; <run> is the run's
# path relative to the parent of $OUT_DIR (its name if it is elsewhere).
#
# Usage:  OUT_DIR=... [FRACTIONS="0.25 0.5 0.75 1.0"] [SEEDS="571 1"] [JOBS=3] \
#           studies/anode/bkg_learning_curve.sh RUN_DIR [...]
# Seed 571 at fraction 1.0 is the run itself and is skipped.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../.." && pwd)
: "${OUT_DIR:?set OUT_DIR}"
FRACTIONS=${FRACTIONS:-"0.25 0.5 0.75 1.0"}
SEEDS=${SEEDS:-"571 1"}
JOBS=${JOBS:-3}
source ~/CERN/env/bin/activate >/dev/null 2>&1 || true

point() {
  local src=$1 frac=$2 seed=$3 run name parent
  parent=$(cd "$OUT_DIR/.." 2>/dev/null && pwd || dirname "$OUT_DIR")
  case "$src" in "$parent"/*) name=${src#"$parent"/} ;; *) name=$(basename "$src") ;; esac
  run="$OUT_DIR/$name/f${frac}_s${seed}"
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
  for f in "$src"/MLL_Features_*.root; do ln -sf "$f" "$run/"; done
  for script in fm_LightGBM fm_match_quality; do
    (cd "$run" && python "$REPO/studies/nhit/train_fraction.py" "$frac" "$script" --train-seed "$seed" \
      > "log_$script.txt" 2>&1) || { echo "$script FAILED: $run"; return 1; }
  done
  echo "done: $run"
}

pids=(); status=0
for src in "$@"; do
  src=$(cd "$src" && pwd)
  for frac in $FRACTIONS; do
    for seed in $SEEDS; do
      [ "$frac" = "1.0" ] && [ "$seed" = "571" ] && continue
      point "$src" "$frac" "$seed" & pids+=($!)
      if [ ${#pids[@]} -ge "$JOBS" ]; then wait "${pids[0]}" || status=1; pids=("${pids[@]:1}"); fi
    done
  done
done
for p in ${pids[@]+"${pids[@]}"}; do wait "$p" || status=1; done
echo "Learning curve finished (status $status)"
exit $status
