#!/bin/bash
# Offline scan of the adjacency ellipse (near-anode study, step 4).
#
# For every configuration on the command line, build a run folder $SCAN_DIR/<name>/ with
# symlinks to the production's SolarNuAnaMerged.root and to the likelihood inputs
# (parametrizer, distributions) of $PARAM_DIR, plus a local configs/ folder: the repository
# ana_config.json with split_key = truth, the configuration's adj_ellipse_* keys (Utils.hpp,
# adj_ellipse_mask) and $EXTRA. Then run fm_maker.cpp, fm_LightGBM.py and fm_match_quality.py
# from that folder. The parametrizer is the same for every configuration, so only the ellipse
# changes.
#
# A configuration is NAME (looked up in $CONFIGS) or NAME='{"adj_ellipse_r": [...], ...}'.
#
# Usage:  SCAN_DIR=... PARAM_DIR=... studies/anode/ellipse_scan.sh fixed100 lin200_100 'c100={"adj_ellipse_r":[100]}'
# Environment:
#   SCAN_DIR     where run folders are created (required)
#   PARAM_DIR    folder with MLL_Parametrizer/Distributions (required)
#   SAMPLE_JSON  sample config of the production (default: configs/vd_nuecc_with_bkg_3hits_v11_ellipses200.json)
#   CONFIGS      named configurations (default: scan_configs.json of ellipse_shape.py)
#   EXTRA        JSON object merged into every configuration; the configuration wins (default: {})
#   STEPS        subset of "maker lgbm mq" (default: all three)
#   JOBS         run folders processed in parallel by fm_maker (default: 3)
set -euo pipefail

REPO=$(cd "$(dirname "$0")/../.." && pwd)
: "${SCAN_DIR:?set SCAN_DIR}"
: "${PARAM_DIR:?set PARAM_DIR}"
SAMPLE_JSON=${SAMPLE_JSON:-$REPO/configs/vd_nuecc_with_bkg_3hits_v11_ellipses200.json}
CONFIGS=${CONFIGS:-/Users/federico/PhD/LowEnergy/flashmatch/data/vd_testing_MLL_FM/anode/ellipse/shape/scan_configs.json}
EXTRA=${EXTRA:-"{}"}
STEPS=${STEPS:-"maker lgbm mq"}
JOBS=${JOBS:-3}
SRC_DIR=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['input_dir'])" "$SAMPLE_JSON")
SRC_DIR=${SRC_DIR%/}

if [ $# -eq 0 ]; then echo "Usage: $0 NAME[=JSON] ..."; exit 1; fi

source ~/CERN/env/bin/activate >/dev/null 2>&1 || true

setup_run() {
  local spec=$1 run=$2
  mkdir -p "$run/configs"
  ln -sf "$SRC_DIR/SolarNuAnaMerged.root" "$run/SolarNuAnaMerged.root"
  for f in "$PARAM_DIR"/MLL_Parametrizer_*.root "$PARAM_DIR"/MLL_Distributions_*.root; do
    [ -e "$f" ] && ln -sf "$f" "$run/$(basename "$f")"
  done
  python3 - "$REPO" "$SAMPLE_JSON" "$run" "$spec" "$CONFIGS" "$EXTRA" <<'EOF'
import json, shutil, sys
from pathlib import Path
repo, sample_json, run, spec, configs, extra = sys.argv[1:]
repo, run = Path(repo), Path(run)
name, _, inline = spec.partition("=")
ellipse = json.loads(inline) if inline else json.loads(Path(configs).read_text())[name]
ana = json.loads((repo / "configs/ana_config.json").read_text())
sample = json.loads(Path(sample_json).read_text())
sample["input_dir"] = str(run) + "/"
ana.update({"sample_config_file": "sample.json", "split_key": "truth", **json.loads(extra), **ellipse})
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
for spec in "$@"; do
  run="$SCAN_DIR/${spec%%=*}"
  setup_run "$spec" "$run"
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
