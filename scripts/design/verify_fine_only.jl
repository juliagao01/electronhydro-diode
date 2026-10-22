# Finer-mesh re-solve of a saved design only (for when the full verify_final OOMs).
using ElectronHydro, JLD2, Printf
st = load(ARGS[1]); s0 = st["spec"]; p = st["p"]; ρ = st["ρ"]
FF = parse(Float64, get(ENV, "FINE", "1.25"))
nf = (round(Int, FF * s0.n[1]), round(Int, FF * s0.n[2]))
sf = ElectronHydro.with(s0; n=nf, filter_cells=0.0)
cf = DesignCache(sf)
hx, hy = ElectronHydro.hcell(s0); nx, ny = s0.n
idx(x, y) = clamp(floor(Int, x / hx) + 1, 1, nx) + (clamp(floor(Int, (y + ElectronHydro.Htot(s0) / 2) / hy) + 1, 1, ny) - 1) * nx
c0 = DesignCache(s0)
ρb = Float64.(c0.F * (ρ .* c0.mask) .> 0.5)
ρbf = [ρb[idx(cf.xc[i], cf.yc[i])] for i in eachindex(cf.xc)]
ev = evaluate_design(cf, p, ρbf; need_grad=false)
println(@sprintf("(c) finer mesh %s: Δp_fwd=%.4f Δp_rev=%.4f  Di=%.4f", string(nf), ev.info.Δpf, ev.info.Δpr, ev.info.Di))
