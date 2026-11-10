#!/bin/bash
# Finish stage for a run whose chain was stopped: sparse cold scan, last reproducible state, figures.
# Usage: finish_tag.sh <tag> <i0> <i1> <step>
cd /Users/juliagao/cu/ElectronHydro
J="julia --heap-size-hint=1200M --project"; tag=$1; log=out/$tag/chain.log
echo "STAGE sparse scan $2..$3 step $4" >> $log
$J scripts/design/branch_scan.jl $tag $2 $3 $4 > out/$tag/scan_sparse.log 2>&1
good=$(grep "cold Di=" out/$tag/scan_sparse.log | tail -1 | awk '{print $2}')
echo "last cold-reproducible state: $good" >> $log
st=$(printf "out/%s/state_%04d.jld2" $tag $good)
$J scripts/design/diagram_chamber.jl $st out/$tag/diagram.png > out/$tag/diagram.log 2>&1
$J scripts/design/obstacle_figure.jl $st out/$tag/obstacle_figure.png > out/$tag/figure.log 2>&1
$J scripts/design/flux_split.jl $st > out/$tag/flux.log 2>&1
echo "FINAL Di: $(grep "state *$good " out/$tag/scan_sparse.log)" >> $log
echo "$tag DONE $(date)" >> $log
