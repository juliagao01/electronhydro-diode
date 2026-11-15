#!/bin/bash
# Option 4 then option 2: (1) re-optimize the reference family with the four-terminal objective (probe60),
# (2) coarse global search gs60, (3) polish the top global-search candidates on the fine mesh (gsp1..3).
cd /Users/juliagao/cu/ElectronHydro
log=out/global_chain.log; echo "CHAIN START $(date)" >> $log
[ -f out/probe60/chain.log ] && grep -q "DONE" out/probe60/chain.log || \
  INIT=out/re080s/state_0030.jld2 BETAG=2000 OVERHANG=0 RE=60 DPB=30.72 STOP=2e-4 MAXB=12 PROBE=0.5 bash scripts/design/tighten_chain.sh 0.1 probe60
echo "probe60: $(grep 'FINAL Di' out/probe60/chain.log | tail -1) $(date)" >> $log
julia --heap-size-hint=1200M --project scripts/design/global_search.jl gs60 40 12 60 1 30.72 > out/gs60.stdout 2>&1
echo "gs60: $(grep -E 'GEN|SEARCH DONE' out/gs60/search.log | tail -2 | tr '\n' ' ') $(date)" >> $log
for k in 1 2 3; do
  f=$(printf "out/gs60/top%02d.jld2" $k); [ -f $f ] || continue
  INIT=$f BETAG=2000 OVERHANG=0 RE=60 DPB=30.72 STOP=2e-4 MAXB=12 PROBE=0.5 bash scripts/design/tighten_chain.sh 0.1 gsp$k
  echo "gsp$k: $(grep 'FINAL Di' out/gsp$k/chain.log | tail -1) $(date)" >> $log
done
echo "CHAIN DONE $(date)" >> $log
