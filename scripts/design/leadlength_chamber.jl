# Contact-proximity test for a saved chamber design: same walls/obstacle in a box 2 longer (leads 2 instead of
# 1)
using ElectronHydro, JLD2, Printf
st = load(ARGS[1]); s = st["spec"]; p = copy(st["p"])
haskey(ENV, "RE") && (s = ElectronHydro.with(s; Re=parse(Float64, ENV["RE"])))
println("Re (I/ν) = ", s.Re)
e0 = evaluate_design(DesignCache(s), p, zeros(prod(s.n)); need_grad=false)
println(@sprintf("short leads (L=%.1f): Δp_fwd=%.4f Δp_rev=%.4f  diff=%.4f  Di=%.4f", s.L, e0.info.Δpf, e0.info.Δpr, e0.info.Δpr - e0.info.Δpf, e0.info.Di))
s2 = ElectronHydro.with(s; L=s.L + 2, xa=s.xa + 1, xb=s.xb + 1, design_x=(s.design_x[1] + 1, s.design_x[2] + 1),
                        n=(s.n[1] + round(Int, 2 * s.n[1] / s.L), s.n[2]))
p[1] += 1
for k in 1:2, i in 1:s.ncp
    p[ElectronHydro.wall_offset(s, k)+2i-1] += 1
end
e1 = evaluate_design(DesignCache(s2), p, zeros(prod(s2.n)); need_grad=false)
println(@sprintf("long leads  (L=%.1f): Δp_fwd=%.4f Δp_rev=%.4f  diff=%.4f  Di=%.4f", s2.L, e1.info.Δpf, e1.info.Δpr, e1.info.Δpr - e1.info.Δpf, e1.info.Di))
