#!/bin/bash
cd /Users/juliagao/cu/ElectronHydro
J="julia --heap-size-hint=1200M --project"
echo "STAGE mockups"
$J scripts/design/clean_mockup.jl out/chamber80/state_0063.jld2 > out/clean/mockup.log 2>&1
echo "STAGE diagram"
$J scripts/design/diagram_chamber.jl out/clean/heavy_Re60.jld2 out/clean/heavy_diagram.png > out/clean/diagram.log 2>&1
echo "STAGE polish (heavy variant, nharm=4, I/nu=60, 15 steps)"
mkdir -p out/clean_polish
$J scripts/design/optimize.jl clean_polish geom=chamber nx=160 ny=80 nharm=4 Re=60 iters=15 pixels_from=1000 betaR=2.0 dp_budget=-1.3 lr_p=0.008 init=out/clean/heavy_Re60.jld2 > out/clean_polish/run.log 2>&1
last=$(ls out/clean_polish/state_*.jld2 | sort | tail -1)
$J scripts/design/diagram_chamber.jl "$last" out/clean_polish/diagram.png > out/clean_polish/diagram.log 2>&1
echo "CLEAN DONE"
