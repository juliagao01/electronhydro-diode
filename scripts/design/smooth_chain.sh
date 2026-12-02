#!/bin/bash
# Deliberately simple shapes: few wall control points and a one-harmonic obstacle, from the default start,
# I/ν = 60, mid-lead objective, clearance 0.1, forward budget 23.56 (same as the lead-offset runs).
# Tags sm<ncp>h<nharm>.
cd /Users/juliagao/cu/ElectronHydro
log=out/smooth.log; echo "START $(date)" >> $log
for cfg in "4 1" "3 1" "6 1"; do set -- $cfg; tag=sm${1}h${2}
  if ! grep -q "DONE" out/$tag/chain.log 2>/dev/null; then
    NCP=$1 NHARM=$2 DPB=23.56 BETAG=2000 OVERHANG=0 RE=60 STOP=2e-4 MAXB=12 PROBE=0.5 bash scripts/design/tighten_chain.sh 0.1 $tag
  fi
  good=$(grep "last cold-reproducible state" out/$tag/chain.log | tail -1 | awk '{print $NF}')
  echo "$tag: $(grep 'FINAL Di' out/$tag/chain.log | tail -1) $(grep -h "it=$good\]" out/$tag/run.log | tail -1 | grep -o 'Dprobe=[0-9.]*') $(date)" >> $log
done
echo "DONE $(date)" >> $log
