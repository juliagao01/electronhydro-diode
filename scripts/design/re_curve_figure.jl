# Figure for the current sweep: maximum mid-lead D against I/ν (each point re-optimized at that current),
# the fixed g120 shape for comparison, and the optimized shape at each current.
# Usage: julia scripts/design/re_curve_figure.jl <table.csv> <out.png>
# table.csv rows: Re,state,Dprobe,Dcontact  (one row per current; the best run at that current)
using ElectronHydro, JLD2, CairoMakie, DelimitedFiles
using ElectronHydro: fluid_polygon, obstacle_radius

T = readdlm(ARGS[1], ','; skipstart=1)
Re = Float64.(T[:, 1]); files = String.(T[:, 2]); Dp = Float64.(T[:, 3]); Dc = Float64.(T[:, 4])
# fixed g120 shape evaluated at each current (docs: "Checks of g120")
fx = [40, 60, 80, 100, 120]; fDp = [1.080, 1.226, 1.385, 1.537, 1.669]

n = length(Re); ncol = 4; nrow = cld(n, ncol)
fig = Figure(size=(1300, 520 + 250nrow))
ax = Axis(fig[1, 1:ncol], xlabel="I/ν", ylabel="D = Δp reverse / Δp forward", title="Maximum D against current",
          xticks=0:20:120)
scatterlines!(ax, Re, Dp; color=:black, markersize=13, linewidth=2.5, label="re-optimized at each current, mid-lead probes")
scatterlines!(ax, Re, Dc; color=:gray50, markersize=10, linewidth=1.5, linestyle=:dash, label="same designs, at the contacts")
scatterlines!(ax, fx, fDp; color=:firebrick3, marker=:utriangle, markersize=11, linewidth=1.5, linestyle=:dot,
              label="I/ν = 120 design held fixed, mid-lead probes")
hlines!(ax, [1.0]; color=:gray70, linewidth=1)
axislegend(ax; position=:lt)
rowsize!(fig.layout, 1, 420)
for (k, f) in enumerate(files)
    st = load(f); s = st["spec"]; p = st["p"]
    r, c = fldmod1(k, ncol)
    a = Axis(fig[1+r, c], aspect=DataAspect(), title="I/ν = $(Int(Re[k])),  D = $(round(Dp[k]; digits=3))",
             limits=(0.6, s.L - 0.6, -s.Hbox / 2, s.Hbox / 2))
    hidedecorations!(a)
    H = s.Hbox / 2
    poly!(a, Point2f[(0, -H), (s.L, -H), (s.L, H), (0, H)], color=:gray55)
    poly!(a, Point2f[(x, y) for (x, y) in fluid_polygon(s, p)], color=:white, strokecolor=:black, strokewidth=1)
    θ = range(0, 2π; length=200)
    poly!(a, Point2f[(p[1] + obstacle_radius(s, p, t) * cos(t), p[2] + obstacle_radius(s, p, t) * sin(t)) for t in θ],
          color=:gray55, strokecolor=:black, strokewidth=1)
end
save(ARGS[2], fig; px_per_unit=1.5)
println("saved ", ARGS[2])
