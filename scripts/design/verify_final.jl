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
sb = ElectronHydro.with(s0; filter_cells=0.0)        # identity filter ⇒ χpix ∈ {0,1} exactly
cb, ev_b = run(sb, p, ρb; label="(b) pixels binarized, no filter (same mesh)")
fig = plot_design(cb, ev_b.fields, ev_b.info; title="binarized pixels  Di=$(round(ev_b.info.Di; sigdigits=4))  Re=$(s0.Re)")
save(replace(ARGS[1], ".jld2" => "_binarized.png"), fig)

# (d) Re sweep on the coarse mesh, binarized design
println("--- Re sweep (binarized design, mesh $(s0.n)):")
for Re in (5.0, 20.0, 40.0, 60.0, 80.0, 100.0)
    sr = ElectronHydro.with(s0; Re, filter_cells=0.0)
    try
        run(sr, p, ρb; label=@sprintf("    Re=%5.1f", Re))
    catch err
        println("    Re=$Re: solve failed ($(first(sprint(showerror, err), 60)))")
    end
end

# finer mesh (1.5× in each direction): pixels resampled by nearest cell
FF = parse(Float64, get(ENV, "FINE", "1.25"))
FF > 0 || exit(0)                                   # FINE=0: skip the fine-mesh step
nf = (round(Int, FF * s0.n[1]), round(Int, FF * s0.n[2]))
sf = ElectronHydro.with(s0; n=nf, filter_cells=0.0)
cf = DesignCache(sf)
hx, hy = ElectronHydro.hcell(s0)
nx, ny = s0.n
idx(x, y) = clamp(floor(Int, x / hx) + 1, 1, nx) + (clamp(floor(Int, (y + ElectronHydro.Htot(s0) / 2) / hy) + 1, 1, ny) - 1) * nx
ρbf = [ρb[idx(cf.xc[i], cf.yc[i])] for i in eachindex(cf.xc)]
cf, ev_c = run(sf, p, ρbf; label="(c) binarized, finer mesh $(nf)")
fig = plot_design(cf, ev_c.fields, ev_c.info; title="binarized, fine mesh  Di=$(round(ev_c.info.Di; sigdigits=4))  Re=$(s0.Re)")
save(replace(ARGS[1], ".jld2" => "_binarized_fine.png"), fig)

