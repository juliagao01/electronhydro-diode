# Directional-derivative step scan at a given eps_cells and Newton ftol.
# If the adjoint is right, FD(h) should plateau on dot(g, d) as h shrinks until noise takes over.
using ElectronHydro, LinearAlgebra, Printf, Random
using ElectronHydro: wall_offset
EPS = parse(Float64, get(ENV, "EPS", "0.5")); FTOL = parse(Float64, get(ENV, "FTOL", "1e-10"))
s = DesignSpec(n=(60, 30), nharm=6, Re=30.0, eps_cells=EPS)
c = DesignCache(s)
p = default_shape(s); p[3+2] = 0.03; p[3+s.nharm+2] = 0.04; p[wall_offset(s, 1)+4+s.ncp+2] = 0.08
ρ = zeros(length(c.xc))
pix = findall(i -> abs(c.xc[i] - (p[1] + 0.45)) < 0.06 && abs(c.yc[i] - p[2]) < 0.06, 1:length(c.xc))
ρ[pix] .= 0.5
β, βv = 1.0, 0.1
ev = evaluate_design(c, p, ρ; β, βv, ftol=FTOL)
println("eps=$EPS ftol=$FTOL  J=$(ev.J) res=$((ev.info.resf, ev.info.resr))")
Random.seed!(1)
dp = randn(length(p)); dp ./= norm(dp)
dρ = zeros(length(ρ)); dρ[pix] .= randn(length(pix)); dρ ./= norm(dρ)
for (name, x, d, g, hs) in (("shape", p, dp, ev.gp, (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5)),
                            ("pixels", ρ, dρ, ev.gρ, (1e-1, 3e-2, 1e-2, 3e-3, 1e-3)))
    gd = dot(g, d)
    println("--- $name: adjoint directional derivative = $gd")
    for h in hs
        xp = copy(x) .+ h .* d; xm = copy(x) .- h .* d
        ep = name == "shape" ? evaluate_design(c, xp, ρ; β, βv, need_grad=false, ftol=FTOL) :
                               evaluate_design(c, p, xp; β, βv, need_grad=false, ftol=FTOL)
        em = name == "shape" ? evaluate_design(c, xm, ρ; β, βv, need_grad=false, ftol=FTOL) :
                               evaluate_design(c, p, xm; β, βv, need_grad=false, ftol=FTOL)
        fd = (ep.J - em.J) / (2h)
        println(@sprintf("  h=%.0e  FD=% .6e  rel.err=%.2e  res+=(%.1e,%.1e) res-=(%.1e,%.1e)", h, fd, abs(fd - gd) / abs(gd),
                         ep.info.resf, ep.info.resr, em.info.resf, em.info.resr))
        flush(stdout)
    end
end
