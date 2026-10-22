#!/bin/bash
# Resume out/re80c in batches of 15 until the mean |ΔJ| per iteration over the last 5 < TOL.
cd /Users/juliagao/cu/ElectronHydro
TOL=4e-4; MAXBATCH=8; HIST=out/re80c/history.csv
for b in $(seq 1 $MAXBATCH); do
  last=$(ls out/re80c/state_*.jld2 | sort | tail -1)
  julia --project scripts/design/optimize.jl re80c nx=160 ny=60 Re=80 iters=15 pixels_from=1 beta0=4.0 beta1=4.0 \
        betav=0.05 betaR=2.0 dp_budget=3.5 lr_rho=0.03 resume=$last >> out/re80c/run.log 2>&1 || { echo "batch $b FAILED"; exit 1; }
  # history.csv columns: iter,J,...
  rate=$(tail -n 6 $HIST | awk -F, 'NR>1{d=$2-prev; s+=(d<0?-d:d)} {prev=$2} END{printf "%.3e", s/(NR-1)}')
  it=$(tail -n 1 out/re80c/history.csv | cut -d, -f1)
  echo "BATCH $b done at iter $it: mean dJ/iter over last 5 = $rate"
  if awk -v r="$rate" -v t="$TOL" 'BEGIN{exit !(r < t)}'; then echo "CONVERGED at iter $it (rate $rate < $TOL)"; break; fi
done
last=$(ls out/re80c/state_*.jld2 | sort | tail -1)
echo "verifying $last"
FINE=1.25 julia --project scripts/design/verify_final.jl "$last" > out/re80c/verify_final.log 2>&1
echo "VERIFY DONE"
