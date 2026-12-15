#!/bin/bash
# Offline scan of the minimum number of optical hits per candidate flash.
#
# For every N given on the command line, build a run folder
#   $SCAN_DIR/minhits_N$RUN_SUFFIX/
# with symlinks to the sample's SolarNuAnaMerged.root and to the likelihood
# inputs (parametrizer, distributions) of $PARAM_DIR, plus a local
# configs/ folder (ana_config.json with min_flash_nhits = N). Then run, from
# that folder, fm_maker.cpp, fm_LightGBM.py and fm_match_quality.py. All of
# them read ./configs/ana_config.json, so the repository configs are untouched.
#
# Usage:  studies/nhit/nhit_scan.sh 3 4 5 6 8 10
# Environment (all optional):
#   SAMPLE_JSON  sample config to start from  (default: configs/vd_nuecc_with_bkg_3hits_half_stat.json)
#   PARAM_DIR    folder with MLL_Parametrizer/Distributions (default: the sample input_dir)
#   SCAN_DIR     where run folders are created (default: <sample input_dir>/nhit_scan)
#   RUN_SUFFIX   appended to the run folder name (default: empty)
#   STEPS        subset of "maker lgbm mq" (default: all three)
#   JOBS         run folders processed in parallel by fm_maker (default: 3)
set -euo pipefail

REPO=$(cd "$(dirname "$0")/../.." && pwd)
SAMPLE_JSON=${SAMPLE_JSON:-$REPO/configs/vd_nuecc_with_bkg_3hits_half_stat.json}
SRC_DIR=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['input_dir'])" "$SAMPLE_JSON")
SRC_DIR=${SRC_DIR%/}
PARAM_DIR=${PARAM_DIR:-$SRC_DIR}
SCAN_DIR=${SCAN_DIR:-$SRC_DIR/nhit_scan}
RUN_SUFFIX=${RUN_SUFFIX:-}
STEPS=${STEPS:-"maker lgbm mq"}
JOBS=${JOBS:-3}

if [ $# -eq 0 ]; then echo "Usage: $0 N1 [N2 ...]"; exit 1; fi

source ~/CERN/env/bin/activate >/dev/null 2>&1 || true

setup_run() {
  local n=$1 run=$2
  mkdir -p "$run/configs"
  ln -sf "$SRC_DIR/SolarNuAnaMerged.root" "$run/SolarNuAnaMerged.root"
  # inputs made before the repository cleanup carry a _charge tag: link them under the current name
  for f in "$PARAM_DIR"/MLL_Parametrizer_*.root "$PARAM_DIR"/MLL_Distributions_*.root; do
    b=$(basename "$f"); [ -e "$f" ] && ln -sf "$f" "$run/${b/_charge/}"
  done
  python3 - "$REPO" "$SAMPLE_JSON" "$run" "$n" <<'EOF'
import json, shutil, sys
from pathlib import Path
repo, sample_json, run, n = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4])
ana = json.loads((repo / "configs/ana_config.json").read_text())
sample = json.loads(sample_json.read_text())
sample["input_dir"] = str(run) + "/"
ana["sample_config_file"] = "sample.json"
ana["min_flash_nhits"] = n
(run / "configs/ana_config.json").write_text(json.dumps(ana, indent=2) + "\n")
(run / "configs/sample.json").write_text(json.dumps(sample, indent=2) + "\n")
shutil.copy(repo / f"configs/{sample['geom_identifier']}.json", run / "configs")
EOF
}

run_maker() {
  local run=$1
  (cd "$run" && root -l -b -q "$REPO/fm_maker.cpp+" > log_fm_maker.txt 2>&1) \
    && echo "fm_maker done: $run" || { echo "fm_maker FAILED: $run (see log_fm_maker.txt)"; return 1; }
}

run_python() {
  local run=$1 script=$2
  (cd "$run" && python "$REPO/$script" > "log_${script%.py}.txt" 2>&1) \
    && echo "$script done: $run" || { echo "$script FAILED: $run (see log_${script%.py}.txt)"; return 1; }
}

RUNS=()
for n in "$@"; do
  run="$SCAN_DIR/minhits_${n}${RUN_SUFFIX}"
  setup_run "$n" "$run"
  RUNS+=("$run")
done

if [[ " $STEPS " == *" maker "* ]]; then
  # compile once, so that parallel jobs only load the library
  (cd "$REPO" && root -l -b -q -e '.L fm_maker.cpp+' > /dev/null)
  pids=(); status=0
  for run in "${RUNS[@]}"; do
    run_maker "$run" & pids+=($!)
    if [ ${#pids[@]} -ge "$JOBS" ]; then wait "${pids[0]}" || status=1; pids=(${pids[@]+"${pids[@]:1}"}); fi
  done
  for p in ${pids[@]+"${pids[@]}"}; do wait "$p" || status=1; done
  [ $status -eq 0 ] || exit 1
fi

for run in "${RUNS[@]}"; do
  if [[ " $STEPS " == *" lgbm "* ]]; then run_python "$run" fm_LightGBM.py; fi
  if [[ " $STEPS " == *" mq "* ]]; then run_python "$run" fm_match_quality.py; fi
done
echo "Scan finished: ${RUNS[*]}"
