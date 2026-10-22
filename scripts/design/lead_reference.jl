# Δp of the leads alone (straight channel of lead width through the whole box), to separate the
# chamber's own diodicity from the reciprocal series resistance of the leads.
using ElectronHydro, Printf
s = ChamberSpec(n=(160, 80), Re=80.0, Hc=0.3, rmin=0.0)   # chamber height = lead width ⇒ straight channel
c = DesignCache(s)
p = default_shape(s; R0=-1.0, dy0=0.8)              # obstacle radius ≈ 0 AND centre inside the solid band
ev = evaluate_design(c, p, zeros(length(c.xc)); need_grad=false)
println(@sprintf("leads-only straight channel: Δp_fwd=%.4f Δp_rev=%.4f", ev.info.Δpf, ev.info.Δpr))
