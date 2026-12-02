#!/bin/bash
# Global search with the outlet lead offset as a search variable from the start (OFFSET=1 in global_search.jl),
# then fine-mesh polish of the top 3 candidates at their offsets. Waits for fromscratch_offset.sh.
# Log: out/global_offset.log
cd /Users/juliagao/cu/ElectronHydro
until grep -q "^DONE" out/fromscratch.log 2>/dev/null; do sleep 120; done
log=out/global_offset.log; echo "START $(date)" >> $log
OFFSET=1 /usr/bin/time -l julia --heap-size-hint=1200M --project scripts/design/global_search.jl gso60 40 12 60 1 23.56 > out/gso60.stdout 2>&1
echo "gso60: $(grep -E 'GEN' out/gso60/search.log | tail -1) peak RSS bytes: $(grep 'maximum resident' out/gso60.stdout | awk '{print $1}') $(date)" >> $log
for k in 1 2 3; do
  f=$(printf "out/gso60/top%02d.jld2" $k); [ -f $f ] || continue
  off=$(grep "  #$k " out/gso60/search.log | tail -1 | sed -E 's/.*offset=(-?[0-9.]+).*/\1/')
  INIT=$f LEADFIX=0,$off DUCT=1 DPB=23.56 BETAG=2000 OVERHANG=0 RE=60 STOP=2e-4 MAXB=12 PROBE=0.5 bash scripts/design/tighten_chain.sh 0.1 gsop$k
  st=$(printf "out/gsop%s/state_%04d.jld2" $k $(grep "cold-reproducible" out/gsop$k/chain.log | tail -1 | awk '{print $NF}'))
  echo "gsop$k offset=$off: $(grep FINAL out/gsop$k/chain.log | tail -1) $(julia --heap-size-hint=1200M --project scripts/design/re_eval_probe.jl $st 60 | tail -1)" >> $log
done
echo "DONE $(date)" >> $log
