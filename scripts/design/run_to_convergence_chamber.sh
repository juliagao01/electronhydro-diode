#!/bin/bash
# Resume out/chamber1 in batches of 15 until mean |ΔJ|/iter over the last 5 < TOL (max MAXBATCH batches),
# then verify (coarse + Re sweep, then fine mesh on its own).
cd /Users/juliagao/cu/ElectronHydro
TOL=4e-4; MAXBATCH=4; HIST=out/chamber1/history.csv
for b in $(seq 1 $MAXBATCH); do
  last=$(ls out/chamber1/state_*.jld2 | sort | tail -1)
  julia --heap-size-hint=1200M --project scripts/design/optimize.jl chamber1 geom=chamber nx=160 ny=80 Re=80 iters=15 pixels_from=1000 \
        betaR=2.0 dp_budget=9.601 lr_p=0.012 resume=$last >> out/chamber1/run.log 2>&1 || { echo "batch $b FAILED"; exit 1; }
  rate=$(tail -n 6 $HIST | awk -F, 'NR>1{d=$2-prev; s+=(d<0?-d:d)} {prev=$2} END{printf "%.3e", s/(NR-1)}')
  it=$(tail -n 1 out/chamber1/history.csv | cut -d, -f1)
  echo "BATCH $b done at iter $it: mean dJ/iter over last 5 = $rate"
  if awk -v r="$rate" -v t="$TOL" 'BEGIN{exit !(r < t)}'; then echo "CONVERGED at iter $it (rate $rate < $TOL)"; break; fi
done
last=$(ls out/chamber1/state_*.jld2 | sort | tail -1)
echo "verifying $last"
FINE=0 julia --heap-size-hint=1200M --project scripts/design/verify_final.jl "$last" > out/chamber1/verify_conv.log 2>&1 || true
FINE=1.25 julia --heap-size-hint=1200M --project scripts/design/verify_fine_only.jl "$last" > out/chamber1/verify_conv_fine.log 2>&1
julia --heap-size-hint=1200M --project scripts/design/robustness.jl "$last" > out/chamber1/robustness_conv.log 2>&1
echo "VERIFY DONE"
