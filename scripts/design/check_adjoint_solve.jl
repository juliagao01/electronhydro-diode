# Is the adjoint LINEAR SOLVE accurate? Compare three ways of getting dΔp/dρ along a
# pixel direction: (a) adjoint via sparse(transpose(K))\e, (b) adjoint via lu(K)'\e,
# (c) tangent K\b (no transpose), (d) finite differences.
using ElectronHydro, LinearAlgebra, SparseArrays, Printf, Random, Gridap
using ElectronHydro: wall_offset, brinkman, brinkman_prime, heaviside, geom_density, solve_density
EPS = parse(Float64, get(ENV, "EPS", "0.5"))
s = DesignSpec(n=(60, 30), nharm=6, Re=30.0, eps_cells=EPS)
c = DesignCache(s)
p = default_shape(s); p[3+2] = 0.03; p[3+s.nharm+2] = 0.04; p[wall_offset(s, 1)+4+s.ncp+2] = 0.08
ρ = zeros(length(c.xc))
pix = findall(i -> abs(c.xc[i] - (p[1] + 0.45)) < 0.06 && abs(c.yc[i] - p[2]) < 0.06, 1:length(c.xc))
ρ[pix] .= 0.5
# density chain (same as evaluate_design)
χgeom = geom_density(s, p, c.xc, c.yc)
ρf = c.F * (ρ .* c.mask); η = s.proj_eta
Hlo, Hhi = heaviside(-0.5, η), heaviside(0.5, η)
χpix = (heaviside.(ρf .- 0.5, η) .- Hlo) ./ (Hhi - Hlo)
dχpix = (1 .- tanh.((ρf .- 0.5) ./ η) .^ 2) ./ (2η) ./ (Hhi - Hlo)
χ = 1 .- (1 .- χgeom) .* (1 .- χpix)
Random.seed!(2)
dρ = zeros(length(ρ)); dρ[pix] .= randn(length(pix)); dρ ./= norm(dρ)
dχ = (1 .- χgeom) .* dχpix .* (c.F * (dρ .* c.mask))

r = solve_density(c, χ, "left", "right", nothing; ftol=1e-13)
K = Gridap.Algebra.jacobian(r.op, r.xh)
x = get_free_dof_values(r.xh)
n = length(x)
println("eps=$EPS  N=$n  nnz=$(nnz(K))  Δp=$(r.params.delta_p)  resnorm=$(r.resnorm)")
e = zeros(n); e[end] = 1.0
uh = r.uh
dα = CellField(brinkman_prime.(χ, s.alpha_max, s.q), c.Ω)
sens(ψ) = begin
    ψu = FEFunction(r.X, ψ)[1]
    g = -collect(Gridap.CellData.get_array(∫(dα * (ψu ⋅ uh)) * c.dΩ))
    dot(g, dχ)
end
ψa = sparse(transpose(K)) \ e
println(@sprintf("(a) sparse(transpose(K))\\e : ‖Kᵀψ−e‖=%.2e  dΔp=% .8e", norm(transpose(K) * ψa - e), sens(ψa)))
Fk = lu(K)
ψb = Fk' \ e
println(@sprintf("(b) lu(K)'\\e              : ‖Kᵀψ−e‖=%.2e  dΔp=% .8e", norm(transpose(K) * ψb - e), sens(ψb)))
# one step of iterative refinement on (a)
ψc = ψa + sparse(transpose(K)) \ (e - transpose(K) * ψa)
println(@sprintf("(a') refined               : ‖Kᵀψ−e‖=%.2e  dΔp=% .8e", norm(transpose(K) * ψc - e), sens(ψc)))
# (c) tangent: K δx = −∂R/∂χ·dχ ;  ∂R/∂χ·dχ = ∫ (α'(χ) dχ) (v·u)
dαd = CellField(brinkman_prime.(χ, s.alpha_max, s.q) .* dχ, c.Ω)
b = assemble_vector(((v, q, μ),) -> ∫(dαd * (v ⋅ uh)) * c.dΩ, r.Y)
δx = Fk \ (-b)
println(@sprintf("(c) tangent K\\b            : ‖Kδx+b‖=%.2e  dΔp=% .8e", norm(K * δx + b), δx[end]))
# (d) finite differences on Δp_fwd along dρ
for h in (1e-2, 1e-3)
    fd = (evaluate_design(c, p, ρ .+ h .* dρ; need_grad=false, ftol=1e-13).info.Δpf -
          evaluate_design(c, p, ρ .- h .* dρ; need_grad=false, ftol=1e-13).info.Δpf) / (2h)
    println(@sprintf("(d) FD h=%.0e              : dΔp=% .8e", h, fd))
end
# conditioning hint: smallest/largest |diag| of U
U = Fk.U
println(@sprintf("lu(K): min|U_ii|=%.2e  max|U_ii|=%.2e", minimum(abs.(diag(U))), maximum(abs.(diag(U)))))
flush(stdout)
