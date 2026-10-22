# Sanity benchmark: diodicity of Jack's Tesla valve geometry in the same solver (body-fitted mesh),
# and sensitivity of the optimized chamber to lead length (contact proximity).
using ElectronHydro, Printf, Gridap, JLD2
geo = joinpath(@__DIR__, "..", "..", "assets", "tesla_valve.geo")
println("--- Tesla valve (assets/tesla_valve.geo), Da=1:")
for Re in (40.0, 80.0, 100.0)
    model = build_model(geo; lc=0.02)
    f = solve_at(model; Re, Da=1.0, source="right", drain="left")
    r = solve_at(model; Re, Da=1.0, source="left", drain="right")
    println(@sprintf("Re=%5.1f  Δp(right→left)=%.4f  Δp(left→right)=%.4f  Di=%.4f", Re, f.params.delta_p, r.params.delta_p,
                     max(f.params.delta_p, r.params.delta_p) / min(f.params.delta_p, r.params.delta_p)))
    flush(stdout)
end
println("--- optimized chamber (state 60) with longer leads (same shape, box lengthened by 1 on each side):")
st = load(joinpath(@__DIR__, "..", "..", "out", "chamber1", "state_0060.jld2")); s = st["spec"]; p = copy(st["p"])
# shift the whole design right by 1 inside a box of length 6, leads become 2 long each
s2 = ElectronHydro.with(s; L=s.L + 2, xa=s.xa + 1, xb=s.xb + 1, design_x=(s.design_x[1] + 1, s.design_x[2] + 1),
                        n=(s.n[1] + round(Int, 2 * s.n[1] / s.L), s.n[2]))
p[1] += 1
for k in 1:2, i in 1:s.ncp
    p[ElectronHydro.wall_offset(s, k)+2i-1] += 1
end
c2 = DesignCache(s2)
ev = evaluate_design(c2, p, zeros(length(c2.xc)); need_grad=false)
println(@sprintf("long leads: Δp_fwd=%.4f Δp_rev=%.4f  Di=%.4f   (short leads: 8.8172 / 9.7046, Di=1.1006)", ev.info.Δpf, ev.info.Δpr, ev.info.Di))
