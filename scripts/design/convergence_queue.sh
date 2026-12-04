#!/bin/bash
# Convergence campaign (2026-12-04). One Julia process at a time; log out/conv/queue.log (ends with DONE).
#  1. optimizer convergence: continue the 47-parameter designs (fs60p50 at I/nu = 60, g120 at 120) to a tight
#     stop (2e-4 at step 0.008, then 5e-5 at step 0.003)
#  2. parameter count: refine the converged design (refine_state.jl) to 87 parameters and re-optimize; an
#     independent nested ladder 21 -> 35 -> 61 -> 111 parameters from the default start at I/nu = 60; then 163
#  3. mesh: every final design re-solved on the meshes listed in out/conv/meshes.txt; the 47-parameter designs
#     re-optimized on 240x120
cd /Users/juliagao/cu/ElectronHydro; mkdir -p out/conv; log=out/conv/queue.log
export BETAG=2000 OVERHANG=0 PROBE=0.5
final() { printf "out/%s/state_%04d.jld2" $1 $(grep "last cold-reproducible state" out/$1/chain.log | tail -1 | awk '{print $NF}'); }
opt() { # <tag>  (settings through the environment; INIT or RESUME for the start)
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
refine() { # <state> <nharm> <ncp> <out>
  julia --heap-size-hint=1200M --project scripts/design/refine_state.jl $1 $2 $3 $4 2>&1 | grep "^refined" >> $log
}
echo "START $(date)" >> $log
# --- 47 parameters, tight stop
RESUME=out/fs60p50/state_0180.jld2 RE=60 LEADFIX=0,0.5 DUCT=1 opt cv60p47
RESUME=out/g120/state_0135.jld2 RE=120 opt cv120p47
# --- 87 parameters (4 harmonics, 19 control points per wall), nested start
refine $(final cv60p47) 4 19 out/conv/cv60p87_init.jld2
INIT=out/conv/cv60p87_init.jld2 NHARM=4 NCP=19 DPB=23.56 RE=60 LEADFIX=0,0.5 DUCT=1 opt cv60p87
refine $(final cv120p47) 4 19 out/conv/cv120p87_init.jld2
INIT=out/conv/cv120p87_init.jld2 NHARM=4 NCP=19 DPB=56.97 RE=120 opt cv120p87
# --- 47 parameters re-optimized on the 240x120 mesh
INIT=$(final cv60p47) NX=240 DPB=23.56 RE=60 LEADFIX=0,0.5 DUCT=1 opt cv60m240
INIT=$(final cv120p47) NX=240 DPB=56.97 RE=120 opt cv120m240
# --- nested ladder from the default start, I/nu = 60, outlet +0.5
NHARM=1 NCP=4 DPB=23.56 RE=60 LEADFIX=0,0.5 DUCT=1 opt lad21
prev=lad21
for step in "2 7 lad35" "3 13 lad61" "4 25 lad111"; do
  set -- $step
  refine $(final $prev) $1 $2 out/conv/$3_init.jld2
  INIT=out/conv/$3_init.jld2 NHARM=$1 NCP=$2 DPB=23.56 RE=60 LEADFIX=0,0.5 DUCT=1 opt $3
  prev=$3
done
# --- 163 parameters (6 harmonics, 37 control points per wall)
refine $(final cv60p87) 6 37 out/conv/cv60p163_init.jld2
INIT=out/conv/cv60p163_init.jld2 NHARM=6 NCP=37 DPB=23.56 RE=60 LEADFIX=0,0.5 DUCT=1 opt cv60p163
refine $(final cv120p87) 6 37 out/conv/cv120p163_init.jld2
INIT=out/conv/cv120p163_init.jld2 NHARM=6 NCP=37 DPB=56.97 RE=120 opt cv120p163
echo "DONE $(date)" >> $log
