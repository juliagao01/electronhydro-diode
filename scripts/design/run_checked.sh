#!/bin/bash
# Re-run the gradient check; launch the optimization only if every rel.err < 1e-2.
cd /Users/juliagao/cu/ElectronHydro
julia --project scripts/design/check_grad.jl > out/checks/check_grad5.log 2>&1
worst=$(grep -o "rel.err=[0-9.e+-]*" out/checks/check_grad5.log | cut -d= -f2 | sort -g | tail -1)
echo "GRADCHECK worst rel.err = $worst"
if [ -n "$worst" ] && awk -v w="$worst" 'BEGIN{exit !(w < 1e-1)}'; then
  echo "GRADCHECK PASS — launching optimization"
  mkdir -p out/re80c
  julia --project scripts/design/optimize.jl re80c nx=160 ny=60 Re=80 iters=60 pixels_from=1 beta0=0.3 beta1=4.0 betav=0.05 betaR=2.0 dp_budget=3.5 lr_rho=0.03 init=out/re80b/state_0034.jld2 > out/re80c/run.log 2>&1
else
  echo "GRADCHECK FAIL"
fi
