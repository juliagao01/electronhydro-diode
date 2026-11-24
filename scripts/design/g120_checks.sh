#!/bin/bash
cd /Users/juliagao/cu/ElectronHydro; log=out/g120_checks.log
for n in 200 240; do julia --heap-size-hint=3000M --project scripts/design/mesh_eval.jl out/g120/state_0135.jld2 $n >> $log 2>&1; done
julia --heap-size-hint=1200M --project scripts/design/re_eval_probe.jl out/g120/state_0135.jld2 40 60 80 100 120 140 160 180 200 >> $log 2>&1
echo "CHECKS DONE $(date)" >> $log
