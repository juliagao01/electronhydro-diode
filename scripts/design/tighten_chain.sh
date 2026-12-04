#!/bin/bash
# Constrained re-optimization: minimum obstacle–wall clearance `gap`, two-harmonic obstacle, I/ν = 60,
# from the symmetric starting shape. Batches of 15 iterations with resume until the mean |ΔJ| over the
# last 10 iterations drops below 1e-3 (or 8 batches), then a cold branch scan, diagram and obstacle figure.
# Usage: [NX=160 mesh columns, rows = NX/2] [LR=0.008 Adam step] [NHARM=2 obstacle harmonics] [NCP=10 control points per wall] [LEADFIX=yin,yout hold the lead offsets at these values] [LEADSHIFT=1 also optimize the inlet/outlet lead offsets] [BETAG=w] [INIT=state.jld2] [OVERHANG=0.2] [RE=60] [STOP=1e-3 mean |ΔJ| threshold] [MAXB=9 batches] [PROBE=0 objective probes at this distance from the contacts, 0 = contacts] [RESUME=state.jld2] tighten_chain.sh <gap> [tag]   (gap_chain.sh with a settable penalty weight and start state)
cd /Users/juliagao/cu/ElectronHydro
gap=${1:-0.1}; tag=${2:-gap$(echo $gap | tr -d .)}; betag=${BETAG:-200}; dpb=${DPB:--1.3}; init=${INIT:+init=$INIT}; ov=${OVERHANG:-0.2}; re=${RE:-60}; stop=${STOP:-1e-3}; maxb=${MAXB:-9}; probe=${PROBE:-0}; ls=${LEADSHIFT:-0}; nh=${NHARM:-2}; ncp=${NCP:-10}; db=${DUCT:-0}; lf=${LEADFIX:+leadfix=$LEADFIX}
nx=${NX:-160}; lr=${LR:-0.008}; heap=1200M; [ $nx -gt 160 ] && heap=3000M
J="julia --heap-size-hint=$heap --project"
mkdir -p out/$tag
log=out/$tag/chain.log
echo "START $tag gap=$gap $(date)" >> $log
if [ -n "$RESUME" ]; then
  echo "resuming from $RESUME" >> $log
  $J scripts/design/optimize.jl $tag geom=chamber nx=$nx ny=$((nx/2)) nharm=$nh ncp=$ncp Re=$re iters=15 pixels_from=1000 betaR=2.0 lr_p=$lr gap=$gap betag=$betag overhang=$ov probe=$probe leadshift=$ls $lf ductbound=$db resume=$RESUME >> out/$tag/run.log 2>&1 || { echo "RESUME BATCH FAILED" >> $log; }
else
  $J scripts/design/optimize.jl $tag geom=chamber nx=$nx ny=$((nx/2)) nharm=$nh ncp=$ncp Re=$re iters=15 pixels_from=1000 betaR=2.0 dp_budget=$dpb lr_p=$lr gap=$gap betag=$betag overhang=$ov probe=$probe leadshift=$ls $lf ductbound=$db $init > out/$tag/run.log 2>&1 || { echo "BATCH 1 FAILED" >> $log; }
fi
for b in $(seq 2 $maxb); do
  last=$(ls out/$tag/state_*.jld2 2>/dev/null | sort | tail -1); [ -z "$last" ] && break
  rate=$(tail -n 11 out/$tag/history.csv | awk -F, 'NR>1{d=$2-prev; if(d<0)d=-d; s+=d; n++} {prev=$2} END{if(n>0) printf "%.3e", s/n; else print 1}')
  echo "BATCH $((b-1)) done: last=$last mean|ΔJ|=$rate $(date)" >> $log
  awk -v r="$rate" -v t="$stop" 'BEGIN{exit !(r < t)}' && { echo "CONVERGED at $last" >> $log; break; }
  $J scripts/design/optimize.jl $tag geom=chamber nx=$nx ny=$((nx/2)) nharm=$nh ncp=$ncp Re=$re iters=15 pixels_from=1000 betaR=2.0 lr_p=$lr gap=$gap betag=$betag overhang=$ov probe=$probe leadshift=$ls $lf ductbound=$db resume=$last >> out/$tag/run.log 2>&1 || { echo "BATCH $b FAILED" >> $log; break; }
done
last=$(ls out/$tag/state_*.jld2 | sort | tail -1); n=$(echo $last | sed -E 's/.*state_0*([0-9]+).jld2/\1/')
echo "STAGE sparse scan (every 5th state over the last 40) to $n" >> $log
i0=$(( n > 40 ? n - 40 : 5 )); $J scripts/design/branch_scan.jl $tag $i0 $n 5 > out/$tag/scan.log 2>&1
# last cold-reproducible state (scan prints "cold Di=" for successes, "FAILED" otherwise)
good=$(grep "cold Di=" out/$tag/scan.log | tail -1 | awk '{print $2}')
echo "last cold-reproducible state: $good" >> $log
st=$(printf "out/%s/state_%04d.jld2" $tag $good)
$J scripts/design/diagram_chamber.jl $st out/$tag/diagram.png > out/$tag/diagram.log 2>&1
$J scripts/design/obstacle_figure.jl $st out/$tag/obstacle_figure.png > out/$tag/figure.log 2>&1
$J scripts/design/flux_split.jl $st > out/$tag/flux.log 2>&1
echo "FINAL Di: $(grep "state *$good " out/$tag/scan.log)" >> $log
echo "$tag DONE $(date)" >> $log
