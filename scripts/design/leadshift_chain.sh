#!/bin/bash
# Outlet lead shifted vertically against the inlet, in whole-cell steps (offsets between grid lines change the
# lead's effective width, a mesh artifact). Only the relative offset matters because the chamber is free, so the
# inlet stays at 0. At each offset the other 47 parameters are re-optimized, starting from the neighbor.
# I/ν = 60 from gsp1, fixed forward budget 23.56 (the value gsp1's family ran with). Tags lo60p10 (outlet +0.1) ...
# DUCT=1: walls may not cut into the straight duct between the leads (no throat narrower than the lead).
# LEGS="-1" runs only the downward leg.
# Usage: [DUCT=1] [LEGS="1 -1"] leadshift_chain.sh <Re> <start state> <prefix> <budget>
cd /Users/juliagao/cu/ElectronHydro
re=$1; start0=$2; pre=$3; dpb=$4; log=out/leadshift_$pre.log; echo "START $(date)" >> $log
leg() { sgn=$1; start=$start0
  for k in 1 2 3 4 5; do off=$(awk -v s=$sgn -v k=$k 'BEGIN{printf "%.1f", s*k*0.1}'); tag=${pre}$([ $sgn = 1 ] && echo p || echo m)${k}0
    if ! grep -q "DONE" out/$tag/chain.log 2>/dev/null; then
      DUCT=${DUCT:-0} LEADFIX=0,$off DPB=$dpb INIT=$start BETAG=2000 OVERHANG=0 RE=$re STOP=2e-4 MAXB=12 PROBE=0.5 bash scripts/design/tighten_chain.sh 0.1 $tag
    fi
    good=$(grep "last cold-reproducible state" out/$tag/chain.log | tail -1 | awk '{print $NF}')
    echo "$tag outlet=$off: $(grep 'FINAL Di' out/$tag/chain.log | tail -1) $(grep -h "it=$good\]" out/$tag/run.log | tail -1 | grep -o 'Dprobe=[0-9.]*') $(date)" >> $log
    [[ "$good" =~ ^[0-9]+$ ]] || { echo "$tag has no cold-reproducible state; leg stopped" >> $log; return; }
    start=$(printf "out/%s/state_%04d.jld2" $tag $good)
  done }
for sg in ${LEGS:-1 -1}; do leg $sg; done
echo "DONE $(date)" >> $log
