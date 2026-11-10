#!/bin/bash
# Replacement tail of gap_chain.sh for gap01: sparse cold scan (every 5th state, 50..90), then figures.
cd /Users/juliagao/cu/ElectronHydro
J="julia --heap-size-hint=1200M --project"; tag=gap01; log=out/$tag/chain.log
echo "STAGE sparse scan 50..90 step 5 (full scan stopped after state 7: too slow)" >> $log
$J scripts/design/branch_scan.jl $tag 50 90 5 > out/$tag/scan_sparse.log 2>&1
good=$(grep "cold Di=" out/$tag/scan_sparse.log | tail -1 | awk '{print $2}')
echo "last cold-reproducible state: $good" >> $log
st=$(printf "out/%s/state_%04d.jld2" $tag $good)
$J scripts/design/diagram_chamber.jl $st out/$tag/diagram.png > out/$tag/diagram.log 2>&1
$J scripts/design/obstacle_figure.jl $st out/$tag/obstacle_figure.png > out/$tag/figure.log 2>&1
$J scripts/design/flux_split.jl $st > out/$tag/flux.log 2>&1
echo "FINAL Di: $(grep "state *$good " out/$tag/scan_sparse.log)" >> $log
echo "$tag DONE $(date)" >> $log
