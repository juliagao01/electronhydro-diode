# Mesh the Tesla valve, run one current-biased solve, print the resistance, and
# save two figures. Edit the numbers at the top and run:
#   julia --project scripts/run.jl

using ElectronHydro
using CairoMakie: save
using Gridap: Point

Re = 100.0 # the drive, essentially the current
Da = 1.0 # the material γ = ν/Da
source, drain = "right", "left"

# probe points for measured resistance
probes = Dict("right" => Point(0.84, 0.0),
              "left"  => Point(-0.10, -0.18485))

# solve
geo = joinpath(@__DIR__, "..", "assets", "tesla_valve.geo")
result = solve(geo; Re, Da, source, drain,
               probe_source=probes[source], probe_drain=probes[drain])
p = result.params
println("$(source)→$(drain): Re=$Re Da=$Da → " *
        "R=$(round(p.R_measured; sigdigits=4)) measured, " *
        "$(round(p.R_nominal; sigdigits=4)) nominal")

# figures
outdir = joinpath(@__DIR__, "..", "out", "Re$(Re)_Da$(Da)_$(source)-$(drain)")
mkpath(outdir)
save(joinpath(outdir, "current_magnitude.png"),
     plot_current_magnitude(result.model, result.uh))
save(joinpath(outdir, "streamlines.png"), plot_streamlines(result.model, result.uh))
println("figures in $outdir/")
