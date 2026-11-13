#!/bin/bash
# Multi-start check: N random feasible starting designs, each optimized with the fabricable setup
# (two harmonics, clearance 0.1, no overhang, same absolute forward-pressure budget as gap01s).
# Usage: [RE=60] [DPB=30.72] multistart.sh <first seed> <last seed>
cd /Users/juliagao/cu/ElectronHydro
re=${RE:-60}; dpb=${DPB:-30.72}; stop=${STOP:-2e-4}; maxb=${MAXB:-16}; log=out/multistart.log; mkdir -p out/ms_init
echo "MULTISTART seeds $1..$2 I/ν=$re budget=$dpb $(date)" >> $log
for seed in $(seq $1 $2); do
  tag=$(printf "ms%02d" $seed); init=out/ms_init/$tag.jld2
  [ -f $init ] || julia --heap-size-hint=1200M --project scripts/design/random_init.jl $init $seed $re 0.1 0 2>&1 | grep "seed" >> $log
  [ -f $init ] || { echo "$tag: no feasible start" >> $log; continue; }
  # stricter stop than the warm-started chains: random starts improve slowly but steadily (about 1e-3 per iteration)
  last=$(ls out/$tag/state_*.jld2 2>/dev/null | sort | tail -1)
  if [ -n "$last" ]; then
    RESUME=$last BETAG=2000 OVERHANG=0 RE=$re STOP=$stop MAXB=$maxb bash scripts/design/tighten_chain.sh 0.1 $tag
  else
    INIT=$init BETAG=2000 OVERHANG=0 RE=$re DPB=$dpb STOP=$stop MAXB=$maxb bash scripts/design/tighten_chain.sh 0.1 $tag
  fi
  echo "$tag: $(grep 'FINAL Di' out/$tag/chain.log | tail -1)  $(date)" >> $log
done
echo "MULTISTART DONE $(date)" >> $log
