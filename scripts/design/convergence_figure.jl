# Summary figure of the convergence campaign (numbers from out/conv/queue.log, see docs).
using CairoMakie
fig = Figure(size=(1300, 520))
Label(fig[0, 1:2], "Convergence of D = Δp reverse / Δp forward (mid-lead probes)", fontsize=18)
a = Axis(fig[1, 1], xlabel="number of shape parameters", ylabel="D of the optimized design", title="Optimum against parameter count (optimized on 160×80)",
         xscale=log2, xticks=([21, 35, 47, 61, 87, 111, 163], string.([21, 35, 47, 61, 87, 111, 163])), limits=(nothing, (1.25, 2.15)))
scatterlines!(a, [47, 87, 163], [1.677, 1.812, 1.885]; color=:firebrick3, markersize=13, linewidth=2.5, label="I/ν = 120, no lead offset")
scatterlines!(a, [21, 35, 61], [1.304, 1.439, 1.467]; color=:black, markersize=13, linewidth=2.5, label="I/ν = 60, outlet +0.5, ladder from the plain start")
scatter!(a, [47], [1.425]; color=:black, marker=:utriangle, markersize=15, label="I/ν = 60, outlet +0.5, separate run")
scatter!(a, [87, 111, 163], [1.421, 1.391, 1.388]; color=:gray60, marker=:xcross, markersize=14, label="I/ν = 60, start disturbed by the wall bound (not a fair test)")
axislegend(a; position=:lt, labelsize=11)
b = Axis(fig[1, 2], xlabel="mesh columns (rows = half)", ylabel="D of one fixed design", title="One design re-solved on four meshes", xticks=[80, 120, 160, 240], limits=(nothing, (1.2, 2.25)))
nx = [80, 120, 160, 240]
scatterlines!(b, nx, [1.4799, 1.7605, 1.8854, 1.9278]; color=:firebrick3, markersize=11, linewidth=2, label="I/ν = 120, 163 parameters")
scatterlines!(b, nx, [1.4246, 1.6161, 1.6768, 1.6843]; color=:firebrick3, markersize=11, linewidth=2, linestyle=:dash, label="I/ν = 120, 47 parameters")
scatterlines!(b, nx, [1.3254, 1.4245, 1.4670, 1.4739]; color=:black, markersize=11, linewidth=2, label="I/ν = 60, 61 parameters")
scatterlines!(b, nx, [1.2801, 1.3833, 1.4249, 1.4253]; color=:black, markersize=11, linewidth=2, linestyle=:dash, label="I/ν = 60, 47 parameters")
axislegend(b; position=:lt, labelsize=11)
save(ARGS[1], fig; px_per_unit=1.5); println("saved ", ARGS[1])
