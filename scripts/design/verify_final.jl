# Honesty checks on a final design state:
#   (a) as optimized (filtered + projected pixels)
#   (b) pixels snapped to binary (ρ>0.5 → 1 else 0), no filter softening of the snap
#   (c) same designs on a finer mesh (mesh-convergence of Di)
#   (d) Re sweep of the binarized design (rectification curve)
# usage: julia --project scripts/design/verify_final.jl out/re80c/state_0060.jld2
using ElectronHydro, JLD2, Printf, CairoMakie
using ElectronHydro: heaviside
st = load(ARGS[1]); s0 = st["spec"]; p = st["p"]; ρ = st["ρ"]
println("state: ", ARGS[1], "  spec n=", s0.n, " Re=", s0.Re)

function run(s, p, ρ; label)
    c = DesignCache(s)
    ev = evaluate_design(c, p, ρ; need_grad=false)
    println(@sprintf("%-42s Δp_fwd=%.4f Δp_rev=%.4f  Di=%.4f  gray=%.3f", label, ev.info.Δpf, ev.info.Δpr, ev.info.Di, ev.info.gray))
    flush(stdout)
    c, ev
end

c0, ev_a = run(s0, p, ρ; label="(a) as optimized")
# binarize the *projected* pixel field: snap ρ so that filter+projection gives ≈ 0/1
ρb = Float64.(c0.F * (ρ .* c0.mask) .> 0.5)
c0, ev_b = run(s0, p, ρb; label="(b) pixels binarized (same mesh)")
fig = plot_design(c0, ev_b.fields, ev_b.info; title="binarized pixels  Di=$(round(ev_b.info.Di; sigdigits=4))  Re=$(s0.Re)")
save(replace(ARGS[1], ".jld2" => "_binarized.png"), fig)

# (d) Re sweep on the coarse mesh, binarized design
println("--- Re sweep (binarized design, mesh $(s0.n)):")
for Re in (5.0, 20.0, 40.0, 60.0, 80.0, 100.0)
    sr = DesignSpec(; L=s0.L, W=s0.W, margin=s0.margin, n=s0.n, nharm=s0.nharm, ncp=s0.ncp, Re, Da=s0.Da,
                     ν=s0.ν, alpha_max=s0.alpha_max, q=s0.q, eps_cells=s0.eps_cells, filter_cells=s0.filter_cells,
                     design_x=s0.design_x, rmin=s0.rmin, proj_eta=s0.proj_eta)
    try
        run(sr, p, ρb; label=@sprintf("    Re=%5.1f", Re))
    catch err
        println("    Re=$Re: solve failed ($(sprint(showerror, err))[1:60])")
    end
end

# finer mesh (1.5× in each direction): pixels resampled by nearest cell
FF = parse(Float64, get(ENV, "FINE", "1.25"))
nf = (round(Int, FF * s0.n[1]), round(Int, FF * s0.n[2]))
sf = DesignSpec(; L=s0.L, W=s0.W, margin=s0.margin, n=nf, nharm=s0.nharm, ncp=s0.ncp, Re=s0.Re, Da=s0.Da,
                 ν=s0.ν, alpha_max=s0.alpha_max, q=s0.q, eps_cells=s0.eps_cells, filter_cells=s0.filter_cells,
                 design_x=s0.design_x, rmin=s0.rmin, proj_eta=s0.proj_eta)
cf = DesignCache(sf)
hx, hy = ElectronHydro.hcell(s0)
nx, ny = s0.n
idx(x, y) = clamp(floor(Int, x / hx) + 1, 1, nx) + (clamp(floor(Int, (y + ElectronHydro.Htot(s0) / 2) / hy) + 1, 1, ny) - 1) * nx
ρbf = [ρb[idx(cf.xc[i], cf.yc[i])] for i in eachindex(cf.xc)]
cf, ev_c = run(sf, p, ρbf; label="(c) binarized, finer mesh $(nf)")
fig = plot_design(cf, ev_c.fields, ev_c.info; title="binarized, fine mesh  Di=$(round(ev_c.info.Di; sigdigits=4))  Re=$(s0.Re)")
save(replace(ARGS[1], ".jld2" => "_binarized_fine.png"), fig)

