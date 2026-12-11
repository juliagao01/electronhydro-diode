#!/bin/bash
# Smoothest obstacle: nharm=2 (ellipse-like) from the polished nharm=4 design; evaluate, polish 15 steps, render
# at 60 and 80
cd /Users/juliagao/cu/ElectronHydro
J="julia --heap-size-hint=1200M --project"
until grep -q "SMOOTH80 DONE" out/clean/smooth80.log 2>/dev/null; do sleep 10; done
$J -e '
using ElectronHydro, JLD2, Printf, CairoMakie
using ElectronHydro: nshape
st = load("out/clean_polish/state_0015.jld2"); s = st["spec"]; p = st["p_next"]
s2 = ElectronHydro.with(s; nharm=2, Re=60.0); q = zeros(nshape(s2))
q[1:3] = p[1:3]; for n in 1:2; q[3+n] = p[3+n]; q[3+2+n] = p[3+s.nharm+n]; end
q[3+4+1:end] = p[3+2*s.nharm+1:end]
c = DesignCache(s2); ev = evaluate_design(c, q, zeros(length(c.xc)); need_grad=false)
println(@sprintf("n≤2 start at I/ν=60: Di=%.4f  Δp=(%.3f, %.3f)", ev.info.Di, ev.info.Δpf, ev.info.Δpr))
save("out/clean/n2_start_Re60.png", plot_design(c, ev.fields, ev.info; title="obstacle n≤2 (start)  I/ν=60  Di=$(round(ev.info.Di; sigdigits=4))"))
z = zeros(length(c.xc)); jldsave("out/clean/n2_start.jld2"; p=q, ρ=z, J=0.0, info=ev.info, spec=s2, p_next=q, ρ_next=z, budget=Inf,
        adam=(; pm=zeros(length(q)), pv=zeros(length(q)), ρm=z, ρv=z, t=0, ρt=0))
' > out/clean/n2.log 2>&1
mkdir -p out/clean_n2
$J scripts/design/optimize.jl clean_n2 geom=chamber nx=160 ny=80 nharm=2 Re=60 iters=15 pixels_from=1000 betaR=2.0 dp_budget=-1.3 lr_p=0.008 init=out/clean/n2_start.jld2 > out/clean_n2/run.log 2>&1
last=$(ls out/clean_n2/state_*.jld2 | sort | tail -1)
$J scripts/design/diagram_chamber.jl "$last" out/clean_n2/diagram.png > out/clean_n2/diagram.log 2>&1
$J -e '
using ElectronHydro, JLD2, Printf, CairoMakie
st = load(ARGS[1]); s = ElectronHydro.with(st["spec"]; Re=80.0); p = st["p_next"]
c = DesignCache(s)
try
    ev = evaluate_design(c, p, zeros(length(c.xc)); need_grad=false)
    println(@sprintf("n≤2 polished at I/ν=80: Di=%.4f  Δp=(%.3f, %.3f)", ev.info.Di, ev.info.Δpf, ev.info.Δpr))
    save("out/clean_n2/smooth_Re80.png", plot_design(c, ev.fields, ev.info; title="obstacle n≤2, polished  I/ν=80  Di=$(round(ev.info.Di; sigdigits=4))"))
catch err
    println("n≤2 polished at I/ν=80: solve failed (", first(sprint(showerror, err), 60), ")")
end
' "$last" > out/clean_n2/re80.log 2>&1
echo "N2 DONE" >> out/clean_n2/run.log
