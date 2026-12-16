#!/bin/bash
# Anode study step 1b: flash-building reruns on files 1-6 of dataset_vd_nuecc_pure.list, 2 workers in parallel.
# Each configuration = base fcl + one override line (fhicl includes need FHICL_FILE_PATH), outputs in scan/<name>/.
cd /exp/dune/app/users/fgalizzi/fm/ ; source setup.sh >/dev/null 2>&1
D=/exp/dune/data/users/fgalizzi/to_claude/anode
S=$D/scan
declare -A CONF=(
  [rad150]="OpFlashAlgoRad: 150"
  [rad300]="OpFlashAlgoRad: 300"
  [rad1000]="OpFlashAlgoRad: 1000"
  [mintime0p5]="OpFlashAlgoMinTime: 0.5"
  [mintime2p0]="OpFlashAlgoMinTime: 2.0"
  [maxtime0p8]="OpFlashAlgoMaxTime: 0.8"
  [maxtime3p2]="OpFlashAlgoMaxTime: 3.2"
  [nodup]="OpFlashAlgoHitDuplicates: false"
  [noweightedtime]="OpFlashAlgoWeightedTime: false"
)
ORDER="rad150 rad300 rad1000 mintime0p5 mintime2p0 maxtime0p8 maxtime3p2 nodup noweightedtime"
worker() {
  local name=$1; shift
  for i in "$@"; do
    F=$(sed -n "${i}p" $D/../dataset_vd_nuecc_pure.list)
    tag=$(printf "f%02d" $i)
    start=$(date +%s)
    lar -c $S/$name/run.fcl -s $F -T $S/$name/anode_${tag}.root > $S/$name/anode_${tag}.log 2>&1
    echo "$name $tag exit=$? seconds=$(( $(date +%s) - start ))" >> $S/status.txt
  done
}
for name in $ORDER; do
  mkdir -p $S/$name
  { cat $D/custom_vd_solar_pure_cheat_3hits.fcl; echo ""; echo "physics.analyzers.solarnuana.${CONF[$name]}"; } > $S/$name/run.fcl
  cd $S/$name
  worker $name 1 3 5 &
  worker $name 2 4 6 &
  wait
done
echo "all done" >> $S/status.txt
