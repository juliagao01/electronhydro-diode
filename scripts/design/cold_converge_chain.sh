#!/bin/bash
# After the smoothing stage: branch-scan clean_n2 (every 5th state), restart from the last cold-reproducible
# state with cold-start solves only, converge, then smooth + evaluate.
cd /Users/juliagao/cu/ElectronHydro
J="julia --heap-size-hint=1200M --project"
until grep -q "FINAL DONE" out/clean_final/chain.log; do sleep 20; done
mkdir -p out/clean_final/pass1 && cp out/clean_final/*.png out/clean_final/*.jld2 out/clean_final/eval.log out/clean_final/pass1/ 2>/dev/null
echo "STAGE branch scan"
$J -e '
using ElectronHydro, JLD2, Printf
c = nothing
for it in 45:5:105
    f = @sprintf("out/clean_n2/state_%04d.jld2", it); isfile(f) || continue
    st = load(f); global c = c === nothing ? DesignCache(st["spec"]) : c
    try
        ev = evaluate_design(c, st["p"], st["ρ"]; need_grad=false)
        println(@sprintf("state %3d  warm Di=%.4f  cold Di=%.4f", it, st["info"].Di, ev.info.Di))
    catch err
        println(@sprintf("state %3d  warm Di=%.4f  cold: FAILED", it, st["info"].Di))
    end
    flush(stdout)
end' > out/clean_n2/branch_scan.log 2>&1
good=$(grep "cold Di=" out/clean_n2/branch_scan.log | tail -1 | awk '{print $2}')
[ -z "$good" ] && { echo "no cold-reproducible state found"; exit 1; }
printf -v init "out/clean_n2/state_%04d.jld2" "$good"
echo "STAGE cold-start convergence from state $good"
mkdir -p out/clean_n2c
$J scripts/design/optimize.jl clean_n2c geom=chamber nx=160 ny=80 nharm=2 Re=60 iters=15 pixels_from=1000 betaR=2.0 dp_budget=-1.3 lr_p=0.006 coldstart=1 init=$init > out/clean_n2c/run.log 2>&1 || echo "batch 0 FAILED"
for b in 1 2 3 4 5 6; do
  last=$(ls out/clean_n2c/state_*.jld2 | sort | tail -1)
  $J scripts/design/optimize.jl clean_n2c geom=chamber nx=160 ny=80 nharm=2 Re=60 iters=15 pixels_from=1000 betaR=2.0 lr_p=0.006 coldstart=1 resume=$last >> out/clean_n2c/run.log 2>&1 || { echo "batch $b FAILED"; break; }
  rate=$(tail -n 6 out/clean_n2c/history.csv | awk -F, 'NR>1{d=$2-prev; s+=(d<0?-d:d)} {prev=$2} END{printf "%.3e", s/(NR-1)}')
  it=$(tail -n 1 out/clean_n2c/history.csv | cut -d, -f1)
  echo "BATCH $b done at iter $it: mean |dJ|/iter over last 5 = $rate"
  if awk -v r="$rate" 'BEGIN{exit !(r < 4e-4)}'; then echo "CONVERGED at iter $it"; break; fi
done
last=$(ls out/clean_n2c/state_*.jld2 | sort | tail -1)
echo "STAGE smooth $last"
mkdir -p out/clean_final2
sed -e 's#out/clean_final/#out/clean_final2/#g' scripts/design/smooth_converge_chain.sh | sed -n '/STAGE smooth/,$p' > /dev/null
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
for (label, passes) in (("converged", 0), ("smooth3", 3), ("smooth6", 6), ("smooth10", 10))
    q = smooth_walls(s, p0, passes)
    for Re in (60.0, 80.0)
        c = DesignCache(ElectronHydro.with(s; Re))
        try
            ev = evaluate_design(c, q, zeros(length(c.xc)); need_grad=false)
            println(@sprintf("%-10s I/ν=%3.0f  Di=%.4f  Δp=(%.3f, %.3f)", label, Re, ev.info.Di, ev.info.Δpf, ev.info.Δpr))
            save("out/clean_final2/$(label)_Re$(Int(Re)).png", plot_design(c, ev.fields, ev.info; title="$label (obstacle n≤2, walls smoothed ×$passes, cold-start optimized)  I/ν=$(Int(Re))  Di=$(round(ev.info.Di; sigdigits=4))"))
            z = zeros(length(c.xc))
            jldsave("out/clean_final2/$(label)_Re$(Int(Re)).jld2"; p=q, ρ=z, J=0.0, info=ev.info, spec=ElectronHydro.with(s; Re), p_next=q, ρ_next=z, budget=Inf,
                    adam=(; pm=zeros(length(q)), pv=zeros(length(q)), ρm=z, ρv=z, t=0, ρt=0))
        catch err
            println(@sprintf("%-10s I/ν=%3.0f  FAILED (%s)", label, Re, first(sprint(showerror, err), 60)))
        end
        flush(stdout)
    end
end' "$last" > out/clean_final2/eval.log 2>&1
$J scripts/design/diagram_chamber.jl out/clean_final2/smooth6_Re60.jld2 out/clean_final2/smooth6_diagram.png > out/clean_final2/diagram.log 2>&1
echo "FINAL2 DONE"
