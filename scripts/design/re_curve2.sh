#!/bin/bash
# Second pass of the current sweep: approach I/ν = 100 and 80 from above (from g120, the I/ν = 120 design),
# because the fixed g120 shape already beats the from-below result at 100. Waits for re_curve.sh to finish.
# Tags rd100, rd080; results appended to out/re_curve.log.
cd /Users/juliagao/cu/ElectronHydro
log=out/re_curve.log
while ! grep -q "^DONE" $log; do sleep 120; done
start=$1
for re in 100 80; do tag=$(printf "rd%03d" $re)
  if ! grep -q "DONE" out/$tag/chain.log 2>/dev/null; then
    INIT=$start BETAG=2000 OVERHANG=0 RE=$re STOP=2e-4 MAXB=12 PROBE=0.5 bash scripts/design/tighten_chain.sh 0.1 $tag
  fi
  good=$(grep "last cold-reproducible state" out/$tag/chain.log | tail -1 | awk '{print $NF}')
  echo "$tag: $(grep 'FINAL Di' out/$tag/chain.log | tail -1) $(grep -h "it=$good\]" out/$tag/run.log | tail -1 | grep -o 'Dprobe=[0-9.]*') $(date)" >> $log
  [[ "$good" =~ ^[0-9]+$ ]] || { echo "$tag has no cold-reproducible state; stopped" >> $log; break; }
  start=$(printf "out/%s/state_%04d.jld2" $tag $good)
done
echo "DONE2 $(date)" >> $log
