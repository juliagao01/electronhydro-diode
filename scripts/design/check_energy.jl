# Where does the spurious Δp of the density-band channel come from?
# Energy identity: λ·I = ∫ν|∇u|² + ∫γ|u|² + ∫α|u|² + ½∮|u|²(u·n). Split ∫α|u|² by χ bins,
# and report the mean pressure in x-slabs to see whether the drop is per-length or at the faces.
using ElectronHydro, Printf, Gridap, Statistics
using ElectronHydro: brinkman, hcell

L, W, m = 4.0, 1.0, 0.25
Re, ν, Da = 50.0, 0.01, 1.0
I = Re * ν * W; γ = ν / Da

function budget(; αmax, q, eps_cells, n=(160, 60), label)
    s = DesignSpec(; L, W, margin=m, n, Re, ν, Da, alpha_max=αmax, q, eps_cells, nharm=4)
    c = DesignCache(s)
    p = default_shape(s; bite=0.0); p[3] = 0.0           # bands only (obstacle floored to rmin)
    χ = geom_density(s, p, c.xc, c.yc)
    α = brinkman.(χ, αmax, q)
    αcf = CellField(α, c.Ω)
    r = solve_incompressible(c.model; I, γ, source="left", drain="right", ν, alpha=αcf, width=W)
    uh, ph = r.uh, r.ph
    Dvis = collect(Gridap.CellData.get_array(∫(ν * (∇(uh) ⊙ ∇(uh))) * c.dΩ))
    Du2 = collect(Gridap.CellData.get_array(∫(uh ⋅ uh) * c.dΩ))
    Dγ = γ .* Du2
    Dα = α .* Du2
    λI = r.params.delta_p * I
    println("== $label: Δp=$(round(r.params.delta_p; sigdigits=5))  λI=$(round(λI; sigdigits=4))  " *
            "∫ν|∇u|²=$(round(sum(Dvis); sigdigits=4))  ∫γu²=$(round(sum(Dγ); sigdigits=4))  ∫αu²=$(round(sum(Dα); sigdigits=4))")
    edges = [0.0, 0.02, 0.1, 0.3, 0.5, 0.7, 0.9, 0.98, 1.0001]
    for k in 1:length(edges)-1
        sel = (χ .>= edges[k]) .& (χ .< edges[k+1])
        any(sel) || continue
        println(@sprintf("   χ∈[%.2f,%.2f): cells=%5d  ∫αu²=%.4f  ∫ν|∇u|²=%.4f  mean|u|=%.3f  α=%.0f", edges[k], edges[k+1], count(sel),
                         sum(Dα[sel]), sum(Dvis[sel]), mean(sqrt.(Du2[sel] ./ c.area[sel])), mean(α[sel])))
    end
    # mean pressure in the fluid core (|y|<0.4) per x-slab
    pc = collect(Gridap.CellData.get_array(∫(ph) * c.dΩ)) ./ c.area
    core = abs.(c.yc) .< 0.4
    xs = 0.25:0.5:3.75
    println("   core mean p(x): ", join([@sprintf("%.2f→%.3f", x, mean(pc[core .& (abs.(c.xc .- x) .< 0.25)])) for x in xs], "  "))
    flush(stdout)
end

budget(; αmax=5e3, q=0.1, eps_cells=1.0, label="αmax=5e3 q=0.1 ε=1 cell")
budget(; αmax=5e3, q=0.1, eps_cells=0.4, label="αmax=5e3 q=0.1 ε=0.4 cell")
budget(; αmax=5e3, q=0.01, eps_cells=0.4, label="αmax=5e3 q=0.01 ε=0.4 cell")
budget(; αmax=1e3, q=0.01, eps_cells=0.4, label="αmax=1e3 q=0.01 ε=0.4 cell")
budget(; αmax=5e3, q=0.1, eps_cells=1.0, n=(320, 120), label="αmax=5e3 q=0.1 ε=1 cell, h/2")
