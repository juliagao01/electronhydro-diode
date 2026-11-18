#!/bin/bash
# Rigor pass: (1) continue gs60 to 24 generations, (2) two more seeds (gs61, gs62), polishing the top two of each.
cd /Users/juliagao/cu/ElectronHydro
log=out/global_chain2.log; echo "CHAIN2 START $(date)" >> $log
polish() { # <search tag> <rank> <run tag>
  f=$(printf "out/%s/top%02d.jld2" $1 $2); [ -f $f ] || return
  [ -f out/$3/chain.log ] && grep -q "DONE" out/$3/chain.log || \
    INIT=$f BETAG=2000 OVERHANG=0 RE=60 DPB=30.72 STOP=2e-4 MAXB=12 PROBE=0.5 bash scripts/design/tighten_chain.sh 0.1 $3
  echo "$3: $(grep 'FINAL Di' out/$3/chain.log | tail -1) $(grep -h 'it=' out/$3/run.log | tail -1 | grep -o 'Dprobe=[0-9.]*') $(date)" >> $log
}
search() { # <tag> <gens> <seed>
  grep -q "SEARCH DONE" out/$1/search.log 2>/dev/null && [ "$4" != force ] && return
  julia --heap-size-hint=1200M --project scripts/design/global_search.jl $1 40 $2 60 $3 30.72 >> out/$1.stdout 2>&1
  echo "$1: $(grep -E 'GEN' out/$1/search.log | tail -1) $(date)" >> $log
}
grep -q "GEN 24" out/gs60/search.log || search gs60 24 1 force
grep "GEN 24" out/gs60/search.log | grep -q "score=0.1275" || { polish gs60 1 gsq1; polish gs60 2 gsq2; }
search gs61 12 2; polish gs61 1 gs61p1; polish gs61 2 gs61p2
search gs62 12 3; polish gs62 1 gs62p1; polish gs62 2 gs62p2
echo "CHAIN2 DONE $(date)" >> $log
