#!/bin/bash
# I/ν = 120 with the mid-lead objective: gsp1 (global-search best at 60) against the reference family (re120s).
cd /Users/juliagao/cu/ElectronHydro
log=out/re120_chain.log; echo "START $(date)" >> $log
run() { # <init> <tag>
  INIT=$1 BETAG=2000 OVERHANG=0 RE=120 STOP=2e-4 MAXB=12 PROBE=0.5 bash scripts/design/tighten_chain.sh 0.1 $2
  echo "$2: $(grep 'FINAL Di' out/$2/chain.log | tail -1) $(grep -h 'it=' out/$2/run.log | tail -1 | grep -o 'Dprobe=[0-9.]*') $(date)" >> $log
}
run out/gsp1/state_0090.jld2 g120
run out/re120s/state_0075.jld2 r120p
echo "DONE $(date)" >> $log
