# Gradient check with the two lead-offset parameters (inlet and outlet shifted vertically), mid-lead probe
# objective, chamber geometry on a coarse grid. Offsets chosen off the cell grid on purpose.
using ElectronHydro, LinearAlgebra, Printf
using ElectronHydro: wall_offset
ElectronHydro.LEADSHIFT[] = true; ElectronHydro.OVERHANG[] = 0.0
s = ChamberSpec(n=(80, 40), nharm=2, ncp=10, Re=30.0)
c = DesignCache(s)
p = default_shape(s); n = length(p)
p[n-1] = 0.137; p[n] = -0.213
o1 = wall_offset(s, 1); p[o1+2*4] += 0.1; o2 = wall_offset(s, 2); p[o2+2*3] -= 0.08
ρ = zeros(length(c.xc))
kw = (; βR=0.5, dp_budget=0.5, probe=0.5)
ev = evaluate_design(c, p, ρ; kw...)
println(@sprintf("J=%.8f  Δp=(%.6f, %.6f)  Di=%.6f  Dprobe=%.6f  res=(%.1e,%.1e)", ev.J, ev.info.Δpf, ev.info.Δpr, ev.info.Di, ev.info.Dp, ev.info.resf, ev.info.resr))
p0 = default_shape(s); p0[n-1] = 0.0; p0[n] = 0.0
ElectronHydro.LEADSHIFT[] = false; pold = default_shape(s); ElectronHydro.LEADSHIFT[] = true
e0 = evaluate_design(c, p0, ρ; kw..., need_grad=false); e1 = evaluate_design(c, pold, ρ; kw..., need_grad=false)
println(@sprintf("zero offsets against the old 47-parameter vector: J %.10f %.10f", e0.J, e1.J))
for (k, nm) in ((n - 1, "inlet y"), (n, "outlet y"), (1, "x0"), (2, "y0"), (o1 + 2, "upper y1"), (o2 + 2 * 10, "lower y10"))
    h = 1e-4
    pp = copy(p); pp[k] += h; Jp = evaluate_design(c, pp, ρ; kw..., need_grad=false).J
    pm = copy(p); pm[k] -= h; Jm = evaluate_design(c, pm, ρ; kw..., need_grad=false).J
    fd = (Jp - Jm) / (2h)
    println(@sprintf("%-10s adjoint=% .6e  FD=% .6e  rel.err=%.2e", nm, ev.gp[k], fd, abs(ev.gp[k] - fd) / max(abs(fd), 1e-12))); flush(stdout)
end
