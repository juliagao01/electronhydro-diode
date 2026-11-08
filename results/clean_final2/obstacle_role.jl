# Is the wall-attached obstacle doing anything?  Re-solve the smoothed design (a) as is,
# (b) with the obstacle removed (R0 = -1 → empty set), (c) with the obstacle lowered so a
# second passage opens above it.  Usage: julia scripts/design/obstacle_role.jl <state.jld2>
using ElectronHydro, JLD2, Printf
st = load(ARGS[1]); s = st["spec"]; p0 = st["p"]; c = DesignCache(s)
ρ = zeros(length(c.xc))
function run(lab, p)
    ev = evaluate_design(c, p, ρ; need_grad=false)
    println(@sprintf("%-28s Δp_fwd=%.3f Δp_rev=%.3f  Di=%.4f", lab, ev.info.Δpf, ev.info.Δpr, ev.info.Di)); flush(stdout)
end
run("as optimized", p0)
p = copy(p0); p[3] = -1.0; p[4:7] .= 0.0; run("obstacle removed", p)
for dy in (0.1, 0.2, 0.3)
    p = copy(p0); p[2] -= dy; run(@sprintf("obstacle lowered by %.1f", dy), p)
end
