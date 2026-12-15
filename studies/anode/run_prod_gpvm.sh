#!/bin/bash
# Anode study production: files 1-12 of dataset_vd_nuecc_pure.list, 2 workers in parallel.
cd /exp/dune/app/users/fgalizzi/fm/ ; source setup.sh >/dev/null 2>&1
D=/exp/dune/data/users/fgalizzi/to_claude/anode
cd $D/prod
worker() {
  for i in "$@"; do
    F=$(sed -n "${i}p" $D/../dataset_vd_nuecc_pure.list)
    tag=$(printf "f%02d" $i)
    start=$(date +%s)
    lar -c $D/custom_vd_solar_pure_cheat_3hits.fcl -s $F -T anode_${tag}.root > anode_${tag}.log 2>&1
    echo "$tag exit=$? seconds=$(( $(date +%s) - start )) file=$F" >> status.txt
  done
}
worker 1 3 5 7 9 11 &
worker 2 4 6 8 10 12 &
wait
echo "all done" >> status.txt
