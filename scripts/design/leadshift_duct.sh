#!/bin/bash
# Mesh check of the two shifted-outlet designs with the outlet throat, then the downward leg again with the
# duct bound (tags ld60m10 ...).
cd /Users/juliagao/cu/ElectronHydro
for st in out/lo60m30/state_0075.jld2 out/lo60m20/state_0075.jld2; do
  julia --project=. --heap-size-hint=3000M scripts/design/mesh_eval.jl $st 200 240 >> out/leadshift_mesh.log 2>&1
done
DUCT=1 LEGS="-1" bash scripts/design/leadshift_chain.sh 60 out/gsp1/state_0090.jld2 ld60 23.56
