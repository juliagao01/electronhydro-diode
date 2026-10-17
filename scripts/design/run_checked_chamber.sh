#!/bin/bash
# Gradient check for the chamber geometry; launch the chamber optimization only if it passes.
cd /Users/juliagao/cu/ElectronHydro
julia --project scripts/design/check_grad_chamber.jl > out/checks/check_grad_chamber.log 2>&1
worst=$(grep -o "rel.err=[0-9.e+-]*" out/checks/check_grad_chamber.log | cut -d= -f2 | sort -g | tail -1)
echo "GRADCHECK worst rel.err = $worst"
if [ -n "$worst" ] && awk -v w="$worst" 'BEGIN{exit !(w < 1e-1)}'; then
  echo "GRADCHECK PASS — launching chamber optimization"
  mkdir -p out/chamber1
  julia --project scripts/design/optimize.jl chamber1 geom=chamber nx=160 ny=80 Re=80 iters=60 pixels_from=1000 \
        betaR=2.0 dp_budget=-1.5 lr_p=0.004 > out/chamber1/run.log 2>&1
else
  echo "GRADCHECK FAIL"
fi
