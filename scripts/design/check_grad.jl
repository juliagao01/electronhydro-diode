# Verification before any optimization:
#   1. mass balance + Newton residuals of a density-penalized solve
#   2. Stokes-limit reciprocity: Di → 1 as Re → 0 (Onsager)
#   3. adjoint gradient vs central finite differences, shape params and pixels
using ElectronHydro, LinearAlgebra, Printf
using ElectronHydro: wall_offset

EPS = parse(Float64, get(ENV, "EPS", "0.5"))
s = DesignSpec(n=(60, 30), nharm=6, Re=30.0, eps_cells=EPS)
println("eps_cells=$EPS")
c = DesignCache(s)
println("cells=$(length(c.xc))  h=$(ElectronHydro.hcell(s))  I=$(c.I) γ=$(c.γ)")
p = default_shape(s)
p[3+2] = 0.03              # a2
p[3+s.nharm+2] = 0.04      # b2
p[wall_offset(s, 1)+4+s.ncp+2] = 0.08   # deeper top bite at control point 3 (middle)
ρ = zeros(length(c.xc))
# a few gray pixels downstream of the obstacle, inside the design region
pix = findall(i -> abs(c.xc[i] - (p[1] + 0.45)) < 0.06 && abs(c.yc[i] - p[2]) < 0.06, 1:length(c.xc))
ρ[pix] .= 0.5
β, βv = 1.0, 0.1
βR, dpb = 0.5, 0.5          # forward-resistance hinge active (Δp_fwd ≈ 1.2 > 0.5)

t = @elapsed ev = evaluate_design(c, p, ρ; β, βv, βR, dp_budget=dpb)
println(@sprintf("eval+grad %.1fs  J=%.8f  Δp=(%.6f, %.6f)  Di=%.6f", t, ev.J, ev.info.Δpf, ev.info.Δpr, ev.info.Di))
println("Newton residuals: ", ev.info.resf, " ", ev.info.resr)
println("mass balance fwd (source,drain)=", ev.info.massf, "  rev=", ev.info.massr, "  I=", c.I)

println("\n--- reciprocity: Re → 0 should give Di → 1")
for Re in (0.02, 0.5, 30.0)
    s0 = DesignSpec(n=(60, 30), nharm=6, Re=Re)
    c0 = DesignCache(s0)
    e0 = evaluate_design(c0, p, ρ; β, βv, need_grad=false)
    println(@sprintf("Re=%6.2f  Δp_fwd=%.8f Δp_rev=%.8f  Di-1=%.3e", Re, e0.info.Δpf, e0.info.Δpr, e0.info.Di - 1))
end

println("\n--- finite-difference check, shape parameters")
names = Dict(1 => "x0", 2 => "y0", 3 => "R0", 5 => "a2", 3+s.nharm+2 => "b2",
             wall_offset(s, 1)+1 => "top xa", wall_offset(s, 1)+4 => "top gap w2",
             wall_offset(s, 1)+4+s.ncp+2 => "top d3", wall_offset(s, 2)+4+s.ncp+3 => "bot d4")
for (k, nm) in sort(collect(names))
    h = 1e-4
    pp = copy(p); pp[k] += h; Jp = evaluate_design(c, pp, ρ; β, βv, βR, dp_budget=dpb, need_grad=false).J
    pm = copy(p); pm[k] -= h; Jm = evaluate_design(c, pm, ρ; β, βv, βR, dp_budget=dpb, need_grad=false).J
    fd = (Jp - Jm) / (2h)
    println(@sprintf("%-12s adjoint=% .6e  FD=% .6e  rel.err=%.2e", nm, ev.gp[k], fd, abs(ev.gp[k] - fd) / max(abs(fd), 1e-12)))
end

println("\n--- finite-difference check, pixels")
for i in (pix[1], pix[end ÷ 2], pix[end])
    h = 1e-3
    rp = copy(ρ); rp[i] += h; Jp = evaluate_design(c, p, rp; β, βv, βR, dp_budget=dpb, need_grad=false).J
    rm = copy(ρ); rm[i] -= h; Jm = evaluate_design(c, p, rm; β, βv, βR, dp_budget=dpb, need_grad=false).J
    fd = (Jp - Jm) / (2h)
    println(@sprintf("pixel %5d (x=%.2f,y=%.2f) adjoint=% .6e  FD=% .6e  rel.err=%.2e", i, c.xc[i], c.yc[i], ev.gρ[i], fd, abs(ev.gρ[i] - fd) / max(abs(fd), 1e-12)))
end
flush(stdout)
