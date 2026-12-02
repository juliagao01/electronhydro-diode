#!/bin/bash
# Lead offsets present from the start of the optimization: default starting shape (not an already optimized
# zero-offset design), outlet offset held at a whole-cell value, no throat narrower than the lead (DUCT=1).
# Waits for smooth_chain.sh to finish so only one Julia process runs. Log: out/fromscratch.log
cd /Users/juliagao/cu/ElectronHydro
until grep -q "^DONE" out/smooth.log; do sleep 120; done
echo "START $(date)" >> out/fromscratch.log
for cfg in "0.5 fs60p50" "-0.2 fs60m20"; do set -- $cfg
  LEADFIX=0,$1 DUCT=1 DPB=23.56 BETAG=2000 OVERHANG=0 RE=60 STOP=2e-4 MAXB=12 PROBE=0.5 bash scripts/design/tighten_chain.sh 0.1 $2
  st=$(printf "out/%s/state_%04d.jld2" $2 $(grep "cold-reproducible" out/$2/chain.log | tail -1 | awk '{print $NF}'))
  echo "$2: $(grep FINAL out/$2/chain.log | tail -1) $(julia --heap-size-hint=1200M --project scripts/design/re_eval_probe.jl $st 60 | tail -1)" >> out/fromscratch.log
done
echo "DONE $(date)" >> out/fromscratch.log
