# Contact-proximity test for the channel (v1) design: same design in a box twice as long (leads 2W instead of
# 1W)
using ElectronHydro, JLD2, Printf
using ElectronHydro: wall_offset
st = load(ARGS[1]); s = st["spec"]; p = copy(st["p"]); ρ = st["ρ"]
c = DesignCache(s)
ρb = Float64.(c.F * (ρ .* c.mask) .> 0.5)
e0 = evaluate_design(DesignCache(ElectronHydro.with(s; filter_cells=0.0)), p, ρb; need_grad=false)
println(@sprintf("short leads (L=%.1f): Δp_fwd=%.4f Δp_rev=%.4f  diff=%.4f  Di=%.4f", s.L, e0.info.Δpf, e0.info.Δpr, e0.info.Δpr - e0.info.Δpf, e0.info.Di))
shift = 1.0
nxs = round(Int, shift / (s.L / s.n[1]))
s2 = ElectronHydro.with(s; L=s.L + 2shift, n=(s.n[1] + 2nxs, s.n[2]), design_x=(s.design_x[1] + shift, s.design_x[2] + shift), filter_cells=0.0)
p[1] += shift
for k in 1:2
    o = wall_offset(s, k); p[o+1] += shift; p[o+2] += shift
end
c2 = DesignCache(s2)
ρ2 = zeros(length(c2.xc))
nx, ny = s.n
for j in 1:ny, i in 1:nx
    ρ2[(i + nxs) + (j - 1) * s2.n[1]] = ρb[i + (j - 1) * nx]
end
e1 = evaluate_design(c2, p, ρ2; need_grad=false)
println(@sprintf("long leads  (L=%.1f): Δp_fwd=%.4f Δp_rev=%.4f  diff=%.4f  Di=%.4f", s2.L, e1.info.Δpf, e1.info.Δpr, e1.info.Δpr - e1.info.Δpf, e1.info.Di))
