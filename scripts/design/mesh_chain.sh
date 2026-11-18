#!/bin/bash
# Finer-mesh check of the four I/ν = 60 designs; skips (design, mesh) pairs already in the log.
cd /Users/juliagao/cu/ElectronHydro
for t in probe60/state_0060 gsp1/state_0090 gsp2/state_0060 gsp3/state_0045; do
  for n in 160 200 240; do
    grep -q "out/$t.jld2  ${n}x" out/mesh_eval.log 2>/dev/null && continue
    julia --heap-size-hint=3000M --project scripts/design/mesh_eval.jl out/$t.jld2 $n >> out/mesh_eval.log 2>&1
  done
done
echo "MESH DONE $(date)" >> out/mesh_eval.log
