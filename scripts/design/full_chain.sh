#!/bin/bash
# Sequential pipeline (one Julia at a time): robustness tests, diagram, Tesla benchmark + lead-length test,
# chamber convergence loop, verification.
cd /Users/juliagao/cu/ElectronHydro
echo "STAGE robustness"
julia --heap-size-hint=1200M --project scripts/design/robustness.jl out/chamber1/state_0060.jld2 > out/chamber1/robustness.log 2>&1
julia --heap-size-hint=1200M --project scripts/design/robustness.jl out/re80c/state_0143.jld2 > out/re80c/robustness.log 2>&1
echo "STAGE diagram"
julia --heap-size-hint=1200M --project scripts/design/diagram_chamber.jl out/chamber1/state_0060.jld2 out/chamber1/diagram.png > out/chamber1/diagram.log 2>&1
echo "STAGE benchmark"
julia --heap-size-hint=1200M --project scripts/design/benchmark_tesla.jl > out/chamber1/benchmark.log 2>&1
echo "STAGE converge"
scripts/design/run_to_convergence_chamber.sh > out/chamber1/converge.log 2>&1
echo "CHAIN DONE"
