# Four-terminal pressure drop: solve both drive directions and report the pressure drop between
# probe cross-sections inside the leads (mean of p over the lead width at x = xs and x = xd), next
# to the contact-to-contact drop the optimizer uses (multiplier on the source face, drain at zero).
# The leads' own Poiseuille drop is reciprocal, so probing inside them raises D = Δp_rev / Δp_fwd.
# Usage: julia scripts/design/probe_dp.jl <state.jld2> [x_left=0.5] [x_right=3.5]
using ElectronHydro, JLD2, Printf, Statistics
using Gridap: Point
st = load(ARGS[1]); s = st["spec"]; p = st["p"]; ρ = st["ρ"]
c = DesignCache(s)
χ = geom_density(s, p, c.xc, c.yc)      # pixels are all off in these runs
rf = ElectronHydro.solve_density(c, χ, "left", "right", nothing)
rr = ElectronHydro.solve_density(c, χ, "right", "left", nothing)
w2 = s.W / 2
section_mean(ph, x) = mean(ph(Point(x, y)) for y in range(-0.8w2, 0.8w2; length=17))
println(@sprintf("contacts (x = 0 and %g):      Δp_fwd=%.3f Δp_rev=%.3f  D=%.4f", s.L, rf.params.delta_p, rr.params.delta_p, rr.params.delta_p / rf.params.delta_p))
for (xl, xr) in ((0.5, 3.5), (0.25, 3.75), (0.75, 3.25), (1.0, 3.0))
    length(ARGS) >= 3 && (xl, xr) == (0.5, 3.5) && ((xl, xr) = (parse(Float64, ARGS[2]), parse(Float64, ARGS[3])))
    dpf = section_mean(rf.ph, xl) - section_mean(rf.ph, xr)
    dpr = section_mean(rr.ph, xr) - section_mean(rr.ph, xl)
    println(@sprintf("probes at x = %.2f and %.2f:    Δp_fwd=%.3f Δp_rev=%.3f  D=%.4f", xl, xr, dpf, dpr, dpr / dpf))
end
