#!/bin/bash
# Full offline chain (fm_distributions -> fm_parametrizer -> fm_ana -> fm_Offline ->
# fm_maker -> fm_LightGBM.py -> fm_match_quality.py) on one or more samples, each in
# its own run folder $OUT_DIR/<sample>/ holding a symlink to the sample's
# SolarNuAnaMerged.root and a local configs/ folder (input_dir = the run folder).
# The sample folders and the repository configs are never written.
#
# Usage:  OUT_DIR=/path studies/nhit/nhit_chain.sh configs/vd_nuecc_with_bkg.json [...]
# Environment:
#   OUT_DIR   parent of the run folders (required)
#   STEPS     subset of "dist par ana offline maker lgbm mq" (default: all)
#   JOBS      samples processed in parallel (default: 3)
#   ANA_OVERRIDES  JSON object of ana_config keys to change in the run, e.g. '{"target_flash": "max_signal_pe"}'
set -euo pipefail

REPO=$(cd "$(dirname "$0")/../.." && pwd)
: "${OUT_DIR:?set OUT_DIR}"
STEPS=${STEPS:-"dist par ana offline maker lgbm mq"}
JOBS=${JOBS:-3}
if [ $# -eq 0 ]; then echo "Usage: OUT_DIR=... $0 SAMPLE_JSON [...]"; exit 1; fi

source ~/CERN/env/bin/activate >/dev/null 2>&1 || true

setup_run() {
  local sample_json=$1 run=$2
  mkdir -p "$run/configs"
  python3 - "$REPO" "$sample_json" "$run" <<'EOF'
import json, os, shutil, sys
from pathlib import Path
repo, sample_json, run = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
ana = json.loads((repo / "configs/ana_config.json").read_text())
ana.update(json.loads(os.environ.get("ANA_OVERRIDES") or "{}"))
sample = json.loads(sample_json.read_text())
src = Path(sample["input_dir"]) / ana["ana_file_name"]
link = run / ana["ana_file_name"]
if not link.exists():
    os.symlink(src, link)
sample["input_dir"] = str(run) + "/"
ana["sample_config_file"] = "sample.json"
(run / "configs/ana_config.json").write_text(json.dumps(ana, indent=2) + "\n")
(run / "configs/sample.json").write_text(json.dumps(sample, indent=2) + "\n")
shutil.copy(repo / f"configs/{sample['geom_identifier']}.json", run / "configs")
EOF
}

run_chain() {
  local run=$1 macro
  cd "$run"
  for step in dist par ana offline maker; do
    [[ " $STEPS " == *" $step "* ]] || continue
    case $step in
      dist) macro=fm_distributions ;; par) macro=fm_parametrizer ;; ana) macro=fm_ana ;;
      offline) macro=fm_Offline ;; maker) macro=fm_maker ;;
    esac
    root -l -b -q "$REPO/$macro.cpp+" > "log_$macro.txt" 2>&1 || { echo "$macro FAILED: $run"; return 1; }
    echo "$macro done: $run"
  done
  for step in lgbm mq; do
    [[ " $STEPS " == *" $step "* ]] || continue
    case $step in lgbm) macro=fm_LightGBM ;; mq) macro=fm_match_quality ;; esac
    python "$REPO/$macro.py" > "log_$macro.txt" 2>&1 || { echo "$macro FAILED: $run"; return 1; }
    echo "$macro done: $run"
  done
}

RUNS=()
for sj in "$@"; do
  name=$(basename "$sj" .json); name=${name#vd_nuecc_}
  run="$OUT_DIR/$name"
  setup_run "$(cd "$(dirname "$sj")" && pwd)/$(basename "$sj")" "$run"
  RUNS+=("$run")
done

# compile once, so that parallel jobs only load the libraries
(cd "$REPO" && root -l -b -q -e '.L fm_distributions.cpp++' -e '.L fm_parametrizer.cpp++' -e '.L fm_ana.cpp++' \
   -e '.L fm_Offline.cpp++' -e '.L fm_maker.cpp++' > /dev/null)

pids=(); status=0
for run in "${RUNS[@]}"; do
  (run_chain "$run") & pids+=($!)
  if [ ${#pids[@]} -ge "$JOBS" ]; then wait "${pids[0]}" || status=1; pids=(${pids[@]+"${pids[@]:1}"}); fi
done
for p in ${pids[@]+"${pids[@]}"}; do wait "$p" || status=1; done
echo "Chain finished (status $status): ${RUNS[*]}"
exit $status
