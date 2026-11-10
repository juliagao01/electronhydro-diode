# Check the clearance penalty: value, FD gradient vs ForwardDiff, and that it is zero when satisfied.
using ElectronHydro, Printf, ForwardDiff, LinearAlgebra
s = ChamberSpec(n=(80, 40), nharm=2, ncp=10, Re=30.0)
p = default_shape(s)
println("default shape: min clearance = ", round(minimum(obstacle_clearance(s, p)); digits=4), "  penalty(gap=0.1) = ", gap_penalty(s, p, 0.1))
p[2] = 0.45                              # push the obstacle up toward the wall at y = 0.7 (R0 = 0.25 → clearance ≈ 0)
println("raised obstacle: min clearance = ", round(minimum(obstacle_clearance(s, p)); digits=4))
gap = 0.2
g = ForwardDiff.gradient(pp -> gap_penalty(s, pp, gap), p)
for (k, nm) in ((1, "x0"), (2, "y0"), (3, "R0"), (4, "a1"), (6, "b1"), (ElectronHydro.wall_offset(s, 1) + 2*5, "upper y5"))
    h = 1e-6; pp = copy(p); pp[k] += h; pm = copy(p); pm[k] -= h
    fd = (gap_penalty(s, pp, gap) - gap_penalty(s, pm, gap)) / (2h)
    println(@sprintf("%-9s AD=% .6e  FD=% .6e  rel=%.1e", nm, g[k], fd, abs(g[k] - fd) / max(abs(fd), 1e-14)))
end
c = DesignCache(s)
ev = evaluate_design(c, p, zeros(length(c.xc)); gap, βg=200.0)
println(@sprintf("evaluate_design: J=%.5f Di=%.4f Pgap=%.3e clear=%.4f |gp|=%.3e", ev.J, ev.info.Di, ev.info.Pgap, ev.info.clear, norm(ev.gp)))
