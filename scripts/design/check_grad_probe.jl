# Gradient check of the four-terminal (mid-lead probe) objective for the chamber geometry (coarse grid).
using ElectronHydro, LinearAlgebra, Printf, Random
using ElectronHydro: wall_offset
s = ChamberSpec(n=(80, 40), nharm=6, ncp=8, Re=30.0)
c = DesignCache(s)
println("cells=$(length(c.xc)) h=$(ElectronHydro.hcell(s)) nshape=$(ElectronHydro.nshape(s)) I=$(c.I)")
p = default_shape(s)
p[3+2] = 0.03; p[3+s.nharm+2] = 0.04
o1 = wall_offset(s, 1); p[o1+2*4] += 0.1; p[o1+2*5-1] += 0.1        # nudge an upper-wall point up and right
o2 = wall_offset(s, 2); p[o2+2*3] -= 0.08
ρ = zeros(length(c.xc))
t = @elapsed ev = evaluate_design(c, p, ρ; βR=0.5, dp_budget=0.5, probe=0.5)
println(@sprintf("eval+grad %.1fs  J=%.8f  Δp=(%.6f, %.6f)  Di=%.6f  res=(%.1e,%.1e)", t, ev.J, ev.info.Δpf, ev.info.Δpr, ev.info.Di, ev.info.resf, ev.info.resr))
println(@sprintf("probe drops: fwd=%.6f rev=%.6f  Dprobe=%.6f", ev.info.Δpfp, ev.info.Δprp, ev.info.Dp))
println("--- FD check")
names = Dict(1 => "x0", 2 => "y0", 3 => "R0", 5 => "a2", o1+2*4 => "upper y4", o1+2*5-1 => "upper x5",
             o1+2*1 => "upper y1", o2+2*3 => "lower y3", o2+2*8-1 => "lower x8")
for (k, nm) in sort(collect(names))
    h = 1e-4
    pp = copy(p); pp[k] += h; Jp = evaluate_design(c, pp, ρ; βR=0.5, dp_budget=0.5, probe=0.5, need_grad=false).J
    pm = copy(p); pm[k] -= h; Jm = evaluate_design(c, pm, ρ; βR=0.5, dp_budget=0.5, probe=0.5, need_grad=false).J
    fd = (Jp - Jm) / (2h)
    println(@sprintf("%-10s adjoint=% .6e  FD=% .6e  rel.err=%.2e", nm, ev.gp[k], fd, abs(ev.gp[k] - fd) / max(abs(fd), 1e-12)))
    flush(stdout)
end
# save a picture of the starting geometry
