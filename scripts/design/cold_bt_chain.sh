#!/bin/bash
# Cold-start + backtracking convergence from clean_n2 state 90, then smoothing evaluation.
cd /Users/juliagao/cu/ElectronHydro
J="julia --heap-size-hint=1200M --project"
until grep -q "FINAL2 DONE" out/clean_final/chain2.log; do sleep 20; done
mkdir -p out/clean_n2d
$J scripts/design/optimize.jl clean_n2d geom=chamber nx=160 ny=80 nharm=2 Re=60 iters=15 pixels_from=1000 betaR=2.0 dp_budget=-1.3 lr_p=0.004 coldstart=1 init=out/clean_n2/state_0090.jld2 > out/clean_n2d/run.log 2>&1 || echo "batch 0 FAILED"
for b in 1 2 3 4; do
  last=$(ls out/clean_n2d/state_*.jld2 | sort | tail -1)
  $J scripts/design/optimize.jl clean_n2d geom=chamber nx=160 ny=80 nharm=2 Re=60 iters=15 pixels_from=1000 betaR=2.0 lr_p=0.004 coldstart=1 resume=$last >> out/clean_n2d/run.log 2>&1 || { echo "batch $b FAILED"; break; }
  rate=$(tail -n 6 out/clean_n2d/history.csv | awk -F, 'NR>1{d=$2-prev; s+=(d<0?-d:d)} {prev=$2} END{printf "%.3e", s/(NR-1)}')
  it=$(tail -n 1 out/clean_n2d/history.csv | cut -d, -f1)
  echo "BATCH $b done at iter $it: mean |dJ|/iter over last 5 = $rate"
  if awk -v r="$rate" 'BEGIN{exit !(r < 4e-4)}'; then echo "CONVERGED at iter $it"; break; fi
done
last=$(ls out/clean_n2d/state_*.jld2 | sort | tail -1)
echo "STAGE smooth $last"
mkdir -p out/clean_final3
sed -e 's#out/clean_final2/#out/clean_final3/#g' -e 's#cold-start optimized#cold-start+backtracking#g' scripts/design/cold_converge_chain.sh > /dev/null
$J -e '
using ElectronHydro, JLD2, Printf, CairoMakie
using ElectronHydro: wall_offset
st = load(ARGS[1]); s = st["spec"]; p0 = st["p_next"]
smooth_walls(s, p, passes) = begin
    q = copy(p)
    for _ in 1:passes, k in 1:2
        o = wall_offset(s, k); n = s.ncp
        xs = [q[o+2i-1] for i in 1:n]; ys = [q[o+2i] for i in 1:n]
        for i in 2:n-1
            q[o+2i-1] = 0.25xs[i-1] + 0.5xs[i] + 0.25xs[i+1]; q[o+2i] = 0.25ys[i-1] + 0.5ys[i] + 0.25ys[i+1]
        end
    end
    q
end
for (label, passes) in (("converged", 0), ("smooth3", 3), ("smooth6", 6))
    q = smooth_walls(s, p0, passes)
    c = DesignCache(s)
    try
        ev = evaluate_design(c, q, zeros(length(c.xc)); need_grad=false)
        println(@sprintf("%-10s I/ν=%3.0f  Di=%.4f  Δp=(%.3f, %.3f)", label, s.Re, ev.info.Di, ev.info.Δpf, ev.info.Δpr))
        save("out/clean_final3/$(label).png", plot_design(c, ev.fields, ev.info; title="$label (n≤2, walls ×$passes, cold-start+backtracking)  I/ν=$(Int(s.Re))  Di=$(round(ev.info.Di; sigdigits=4))"))
        z = zeros(length(c.xc))
        jldsave("out/clean_final3/$(label).jld2"; p=q, ρ=z, J=0.0, info=ev.info, spec=s, p_next=q, ρ_next=z, budget=Inf,
                adam=(; pm=zeros(length(q)), pv=zeros(length(q)), ρm=z, ρv=z, t=0, ρt=0))
    catch err
        println(@sprintf("%-10s FAILED (%s)", label, first(sprint(showerror, err), 60)))
    end
    flush(stdout)
end' "$last" > out/clean_final3/eval.log 2>&1
$J scripts/design/diagram_chamber.jl out/clean_final3/smooth6.jld2 out/clean_final3/smooth6_diagram.png > out/clean_final3/diagram.log 2>&1
echo "FINAL3 DONE"
