#!/bin/bash
# Optimal shape and maximum mid-lead D against current: continuation from gsp1 (I/ν = 60) downward to 10
# and upward to 100, each run warm-started from the previous optimum (mid-lead objective, clearance 0.1, no overhang).
# Existing end points: gsp1 (60) and g120 (120). Tags rc010 ... rc100; log out/re_curve.log.
cd /Users/juliagao/cu/ElectronHydro
log=out/re_curve.log; echo "START $(date)" >> $log
leg() { # <start state> <Re> ...
  start=$1; shift
  for re in "$@"; do
    tag=$(printf "rc%03d" $re)
    if ! grep -q "DONE" out/$tag/chain.log 2>/dev/null; then
      INIT=$start BETAG=2000 OVERHANG=0 RE=$re STOP=2e-4 MAXB=12 PROBE=0.5 bash scripts/design/tighten_chain.sh 0.1 $tag
    fi
    good=$(grep "last cold-reproducible state" out/$tag/chain.log | tail -1 | awk '{print $NF}')
    echo "$tag: $(grep 'FINAL Di' out/$tag/chain.log | tail -1) $(grep -h "it=$good\]" out/$tag/run.log | tail -1 | grep -o 'Dprobe=[0-9.]*') $(date)" >> $log
    [[ "$good" =~ ^[0-9]+$ ]] || { echo "$tag has no cold-reproducible state; leg stopped" >> $log; return; }
    start=$(printf "out/%s/state_%04d.jld2" $tag $good)
  done
}
leg out/gsp1/state_0090.jld2 80 100
leg out/gsp1/state_0090.jld2 50 40 30 20 10
echo "DONE $(date)" >> $log
