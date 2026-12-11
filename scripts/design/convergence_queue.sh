#!/bin/bash
# Convergence campaign: optimizer stop, parameter count, mesh
cd /Users/juliagao/cu/ElectronHydro; mkdir -p out/conv; log=out/conv/queue.log
export BETAG=2000 OVERHANG=0 PROBE=0.5
final() { printf "out/%s/state_%04d.jld2" $1 $(grep "last cold-reproducible state" out/$1/chain.log | tail -1 | awk '{print $NF}'); }
opt() {
  tag=$1; echo "RUN $tag start $(date)" >> $log
  STOP=2e-4 MAXB=20 bash scripts/design/tighten_chain.sh 0.1 $tag
  last=$(ls out/$tag/state_*.jld2 | sort | tail -1)
  INIT= RESUME=$last LR=0.003 STOP=5e-5 MAXB=8 bash scripts/design/tighten_chain.sh 0.1 $tag
  st=$(final $tag); echo "RUN $tag final $st $(date)" >> $log
  for n in $(cat out/conv/meshes.txt); do
    h=1200M; [ $n -gt 160 ] && h=3000M
    julia --heap-size-hint=$h --project scripts/design/mesh_eval.jl $st $n 2>&1 | grep -v "^\[\|^┌\|^└\|^│" >> $log
  done
}
refine() {
  julia --heap-size-hint=1200M --project scripts/design/refine_state.jl $1 $2 $3 $4 2>&1 | grep "^refined" >> $log
}
echo "START $(date)" >> $log
RESUME=out/fs60p50/state_0180.jld2 RE=60 LEADFIX=0,0.5 DUCT=1 opt cv60p47
RESUME=out/g120/state_0135.jld2 RE=120 opt cv120p47
refine $(final cv60p47) 4 19 out/conv/cv60p87_init.jld2
INIT=out/conv/cv60p87_init.jld2 NHARM=4 NCP=19 DPB=23.56 RE=60 LEADFIX=0,0.5 DUCT=1 opt cv60p87
refine $(final cv120p47) 4 19 out/conv/cv120p87_init.jld2
INIT=out/conv/cv120p87_init.jld2 NHARM=4 NCP=19 DPB=56.97 RE=120 opt cv120p87
INIT=$(final cv60p47) NX=240 DPB=23.56 RE=60 LEADFIX=0,0.5 DUCT=1 opt cv60m240
INIT=$(final cv120p47) NX=240 DPB=56.97 RE=120 opt cv120m240
NHARM=1 NCP=4 DPB=23.56 RE=60 LEADFIX=0,0.5 DUCT=1 opt lad21
prev=lad21
for step in "2 7 lad35" "3 13 lad61" "4 25 lad111"; do
  set -- $step
  refine $(final $prev) $1 $2 out/conv/$3_init.jld2
  INIT=out/conv/$3_init.jld2 NHARM=$1 NCP=$2 DPB=23.56 RE=60 LEADFIX=0,0.5 DUCT=1 opt $3
  prev=$3
done
refine $(final cv60p87) 6 37 out/conv/cv60p163_init.jld2
INIT=out/conv/cv60p163_init.jld2 NHARM=6 NCP=37 DPB=23.56 RE=60 LEADFIX=0,0.5 DUCT=1 opt cv60p163
refine $(final cv120p87) 6 37 out/conv/cv120p163_init.jld2
INIT=out/conv/cv120p163_init.jld2 NHARM=6 NCP=37 DPB=56.97 RE=120 opt cv120p163
echo "DONE $(date)" >> $log
