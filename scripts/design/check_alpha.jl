# How much of Δp is spurious interface dissipation? Compare an empty channel with
# true Dirichlet walls against the margin-band density channel for several α_max, q.
using ElectronHydro, Printf, Gridap
using ElectronHydro: hcell

L, W, m = 4.0, 1.0, 0.25
Re, ν, Da = 50.0, 0.01, 1.0
I = Re * ν * W; γ = ν / Da

# (a) reference: Dirichlet walls at ±W/2, no density at all
let
    s = DesignSpec(; L, W, margin=0.0, n=(80, 20), Re, ν, Da)
    model = channel_model(s)
    r = solve_incompressible(model; I, γ, source="left", drain="right", ν, width=W)
    println(@sprintf("reference Dirichlet channel (80x20, h=0.05): Δp=%.5f  (Poiseuille+drag estimate %.4f)", r.params.delta_p, 12ν*(I/W)/W^2*L + γ*(I/W)*L))
    s2 = DesignSpec(; L, W, margin=0.0, n=(160, 40), Re, ν, Da)
    r2 = solve_incompressible(channel_model(s2); I, γ, source="left", drain="right", ν, width=W)
    println(@sprintf("reference Dirichlet channel (160x40, h=0.025): Δp=%.5f", r2.params.delta_p))
end

# (b) margin-band density channel, with and without the default obstacle
for (αmax, q) in ((5e3, 0.1), (1e3, 0.1), (300, 0.1), (100, 0.1), (300, 0.01), (100, 0.01), (30, 0.1))
    s = DesignSpec(; L, W, margin=m, n=(160, 60), Re, ν, Da, alpha_max=αmax, q, nharm=4)
    c = DesignCache(s)
    p = default_shape(s; bite=0.0)
    ρ = zeros(length(c.xc))
    # empty: push obstacle radius to the floor
    pe = copy(p); pe[3] = 0.0
    ee = evaluate_design(c, pe, ρ; need_grad=false)
    eo = evaluate_design(c, p, ρ; need_grad=false)
    println(@sprintf("αmax=%7.0f q=%.2f | empty bands: Δp=%.4f Di-1=%.2e | circle: Δp=(%.4f, %.4f) Di-1=%.3e",
                     αmax, q, ee.info.Δpf, ee.info.Di-1, eo.info.Δpf, eo.info.Δpr, eo.info.Di-1))
    flush(stdout)
end
