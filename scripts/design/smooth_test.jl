# Direct test of whether the sharp features of an optimized chamber design carry its D: smooth the saved
# shape in graded steps, with NO re-optimization, and re-solve cold at each step.
#   walls:    1-2-1 filter on the wall control points (the pinned lead lips act as fixed neighbors), k passes
#   obstacle: Fourier harmonics scaled by a factor (0 = plain circle of the same R0)
# Usage: [LIGHT=1 lighter set of cases] julia scripts/design/smooth_test.jl <state.jld2> <outdir>
using ElectronHydro, JLD2, Printf, CairoMakie
using ElectronHydro: wall_offset, fluid_polygon, obstacle_radius, obstacle_clearance, lead_offsets
ElectronHydro.OVERHANG[] = 0.0
st = load(ARGS[1]); s = st["spec"]; p0 = st["p"]; outdir = ARGS[2]; mkpath(outdir)
c = DesignCache(s)

function smooth_walls(p, passes)
    q = copy(p); ya, yb = lead_offsets(s, p)
    for _ in 1:passes, k in 1:2
        sgn = k == 1 ? 1.0 : -1.0
        o = wall_offset(s, k); n = s.ncp
        xs = [s.xa; [q[o+2i-1] for i in 1:n]; s.xb]
        ys = [ya + sgn * s.W / 2; [q[o+2i] for i in 1:n]; yb + sgn * s.W / 2]
        for i in 1:n
            q[o+2i-1] = 0.25xs[i] + 0.5xs[i+1] + 0.25xs[i+2]
            q[o+2i] = 0.25ys[i] + 0.5ys[i+1] + 0.25ys[i+2]
        end
    end
    q
end
scale_harm(p, f) = (q = copy(p); q[4:3+2s.nharm] .*= f; q)

cases = get(ENV, "LIGHT", "0") == "1" ?
        [("as optimized", p0),                                  # light set: at most 2 passes, harmonics kept at 50% or more
         ("walls smoothed x1", smooth_walls(p0, 1)),
         ("walls smoothed x2", smooth_walls(p0, 2)),
         ("obstacle bumps x0.75", scale_harm(p0, 0.75)),
         ("obstacle bumps halved", scale_harm(p0, 0.5)),
         ("walls x1, bumps x0.75", scale_harm(smooth_walls(p0, 1), 0.75)),
         ("walls x1, bumps halved", scale_harm(smooth_walls(p0, 1), 0.5)),
         ("walls x2, bumps x0.75", scale_harm(smooth_walls(p0, 2), 0.75)),
         ("walls x2, bumps halved", scale_harm(smooth_walls(p0, 2), 0.5))] :
        [("as optimized", p0),
         ("walls smoothed x1", smooth_walls(p0, 1)),
         ("walls smoothed x2", smooth_walls(p0, 2)),
         ("walls smoothed x4", smooth_walls(p0, 4)),
         ("walls smoothed x8", smooth_walls(p0, 8)),
         ("obstacle bumps halved", scale_harm(p0, 0.5)),
         ("obstacle a plain circle", scale_harm(p0, 0.0)),
         ("walls x4, bumps halved", scale_harm(smooth_walls(p0, 4), 0.5)),
         ("walls x8, plain circle", scale_harm(smooth_walls(p0, 8), 0.0))]

println("design: ", ARGS[1], "   I/ν = ", s.Re); flush(stdout)
res = []
for (name, p) in cases
    clr = minimum(obstacle_clearance(s, p))
    try
        i = evaluate_design(c, p, zeros(length(c.xc)); need_grad=false, probe=0.5).info
        println(@sprintf("%-26s Δp_fwd=%.3f Δp_rev=%.3f D=%.4f  mid-lead: fwd=%.3f rev=%.3f D=%.4f  clearance=%.3f",
                         name, i.Δpf, i.Δpr, i.Di, i.Δpfp, i.Δprp, i.Dp, clr))
        push!(res, (name, p, i.Dp, i.Di))
    catch err
        println(@sprintf("%-26s no steady solution (%s)  clearance=%.3f", name, first(sprint(showerror, err), 60), clr))
        push!(res, (name, p, NaN, NaN))
    end
    flush(stdout)
end
jldsave(joinpath(outdir, "variants.jld2"); names=[r[1] for r in res], ps=[r[2] for r in res],
        Dp=[r[3] for r in res], Dc=[r[4] for r in res], spec=s)

fig = Figure(size=(1300, 250 * cld(length(res), 3) + 60))
Label(fig[0, 1:3], "Smoothing test at I/ν = $(Int(s.Re)), no re-optimization. D = Δp reverse / Δp forward, mid-lead probes (contacts in parentheses)", fontsize=17)
H = s.Hbox / 2
for (k, (name, p, Dp, Dc)) in enumerate(res)
    r, col = fldmod1(k, 3)
    t = isnan(Dp) ? "$name: no steady solution" : "$name: D = $(round(Dp; digits=3)) ($(round(Dc; digits=3)))"
    a = Axis(fig[r, col], aspect=DataAspect(), title=t, limits=(0.6, s.L - 0.6, -H, H))
    hidedecorations!(a)
    poly!(a, Point2f[(0, -H), (s.L, -H), (s.L, H), (0, H)], color=:gray55)
    poly!(a, Point2f[(x, y) for (x, y) in fluid_polygon(s, p)], color=:white, strokecolor=:black, strokewidth=1)
    θ = range(0, 2π; length=200)
    poly!(a, Point2f[(p[1] + obstacle_radius(s, p, t) * cos(t), p[2] + obstacle_radius(s, p, t) * sin(t)) for t in θ],
          color=:gray55, strokecolor=:black, strokewidth=1)
    if k > 1   # original outline for comparison
        lines!(a, Point2f[(x, y) for (x, y) in fluid_polygon(s, p0)], color=(:firebrick3, 0.6), linewidth=0.8, linestyle=:dash)
    end
end
save(joinpath(outdir, "smooth_test.png"), fig; px_per_unit=1.5)
println("saved ", joinpath(outdir, "smooth_test.png"))
