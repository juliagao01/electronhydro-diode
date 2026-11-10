#!/bin/bash
# Continuation in current for the fabricable setup (two harmonics, clearance 0.1, no wall overhang):
# optimize at I/nu = 80, 100, 120 in turn, each warm-started from the previous optimum, so the
# mentor's question "how does the optimal geometry change as Re rises" gets one geometry per Re.
# Usage: re_sweep.sh <start state.jld2>   (tags re080s, re100s, re120s; log out/re_sweep.log)
cd /Users/juliagao/cu/ElectronHydro
start=$1; log=out/re_sweep.log; echo "SWEEP START from $start $(date)" >> $log
for re in 80 100 120; do
  tag=$(printf "re%03ds" $re)
  INIT=$start BETAG=2000 OVERHANG=0 RE=$re bash scripts/design/tighten_chain.sh 0.1 $tag
  echo "$tag: $(grep 'FINAL Di' out/$tag/chain.log)  $(date)" >> $log
  good=$(grep "last cold-reproducible state" out/$tag/chain.log | awk '{print $NF}')
  [ -z "$good" ] && { echo "$tag has no cold-reproducible state; stopping sweep" >> $log; break; }
  start=$(printf "out/%s/state_%04d.jld2" $tag $good)
done
echo "SWEEP DONE $(date)" >> $log
