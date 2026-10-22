#!/bin/bash
# Sequential pipeline after the audit fixes (one Julia at a time, heap-capped).
cd /Users/juliagao/cu/ElectronHydro
J="julia --heap-size-hint=1200M --project"
echo "STAGE tesla-benchmark (Re on channel width)"
$J scripts/design/benchmark_tesla2.jl > out/chamber1/benchmark2.log 2>&1
echo "STAGE v1 lead-length test"
$J scripts/design/leadlength_v1.jl out/re80c/state_0143.jld2 > out/re80c/leadlength.log 2>&1
echo "STAGE leads-only reference (no obstacle)"
$J scripts/design/lead_reference.jl > out/chamber1/lead_reference2.log 2>&1
echo "STAGE chamber at true Re=80 (I/nu=80), warm start from chamber1 latest state"
mkdir -p out/chamber80
last=$(ls out/chamber1/state_*.jld2 | sort | tail -1)
$J scripts/design/optimize.jl chamber80 geom=chamber nx=160 ny=80 Re=80 iters=15 pixels_from=1000 betaR=2.0 dp_budget=-1.5 lr_p=0.012 init=$last > out/chamber80/run.log 2>&1 || echo "chamber80 batch 0 FAILED"
for b in 1 2 3 4 5; do
  last=$(ls out/chamber80/state_*.jld2 | sort | tail -1)
  $J scripts/design/optimize.jl chamber80 geom=chamber nx=160 ny=80 Re=80 iters=15 pixels_from=1000 betaR=2.0 lr_p=0.012 resume=$last >> out/chamber80/run.log 2>&1 || { echo "chamber80 batch $b FAILED"; break; }
  rate=$(tail -n 6 out/chamber80/history.csv | awk -F, 'NR>1{d=$2-prev; s+=(d<0?-d:d)} {prev=$2} END{printf "%.3e", s/(NR-1)}')
  it=$(tail -n 1 out/chamber80/history.csv | cut -d, -f1)
  echo "BATCH $b done at iter $it: mean |dJ|/iter over last 5 = $rate"
  if awk -v r="$rate" 'BEGIN{exit !(r < 4e-4)}'; then echo "CONVERGED at iter $it"; break; fi
done
echo "STAGE verify chamber80"
last=$(ls out/chamber80/state_*.jld2 | sort | tail -1)
FINE=0 $J scripts/design/verify_final.jl "$last" > out/chamber80/verify.log 2>&1
FINE=1.25 $J scripts/design/verify_fine_only.jl "$last" > out/chamber80/verify_fine.log 2>&1
$J scripts/design/robustness.jl "$last" > out/chamber80/robustness.log 2>&1
$J scripts/design/diagram_chamber.jl "$last" out/chamber80/diagram.png > out/chamber80/diagram.log 2>&1
echo "STAGE verify v1 state 143 (binary, no filter)"
FINE=0 $J scripts/design/verify_final.jl out/re80c/state_0143.jld2 > out/re80c/verify_binary.log 2>&1
echo "CHAIN2 DONE"
