# Annotated diagram of the chamber parametrization: leads, B-spline walls with control polygons,
# Fourier obstacle: for the starting shape and for a saved optimized state.
using ElectronHydro, JLD2, CairoMakie
using ElectronHydro: wall_offset, fluid_polygon, obstacle_radius, bspline_sample

st = load(ARGS[1]); s = st["spec"]; popt = st["p"]
p0 = default_shape(s)

function ctrl_pts(s, p, k)
    o = wall_offset(s, k); sgn = k == 1 ? 1.0 : -1.0
    ya, yb = ElectronHydro.lead_offsets(s, p)
    Q = [(s.xa, ya + sgn * s.W / 2)]
    for i in 1:s.ncp
        push!(Q, (p[o+2i-1], p[o+2i]))
    end
    push!(Q, (s.xb, yb + sgn * s.W / 2))
    Q
end
function obstacle_curve(s, p)
    θ = range(0, 2π; length=200)
    [(p[1] + obstacle_radius(s, p, t) * cos(t), p[2] + obstacle_radius(s, p, t) * sin(t)) for t in θ]
end

function panel!(ax, s, p; annotate=false)
    H = s.Hbox / 2
    poly!(ax, Point2f[(0, -H), (s.L, -H), (s.L, H), (0, H)], color=(:gray55, 1.0))      # solid
    fp = fluid_polygon(s, p)
    poly!(ax, Point2f[(x, y) for (x, y) in fp], color=:white, strokecolor=:black, strokewidth=1.2)
    oc = obstacle_curve(s, p)
    poly!(ax, Point2f[(x, y) for (x, y) in oc], color=(:gray55, 1.0), strokecolor=:black, strokewidth=1.2)
    for (k, col) in ((1, :royalblue3), (2, :firebrick3))
        Q = ctrl_pts(s, p, k)
        lines!(ax, first.(Q), last.(Q); color=(col, 0.6), linestyle=:dash, linewidth=1.2)
        scatter!(ax, first.(Q[2:end-1]), last.(Q[2:end-1]); color=col, markersize=9)
        scatter!(ax, [Q[1][1], Q[end][1]], [Q[1][2], Q[end][2]]; color=col, marker=:rect, markersize=11,
                 strokecolor=:black, strokewidth=1)
        curve = bspline_sample(Q, 300)
        lines!(ax, first.(curve), last.(curve); color=col, linewidth=2.5)
    end
    arrows!(ax, [0.15], [0.0], [0.5], [0.0]; color=:black, linewidth=2, arrowsize=14)
    arrows!(ax, [3.35], [0.0], [0.5], [0.0]; color=:black, linewidth=2, arrowsize=14)
    if annotate
        text!(ax, 0.5, 0.28; text="inlet lead\nwidth W = 0.3\n(fixed)", align=(:center, :bottom), fontsize=13)
        text!(ax, 3.5, 0.28; text="outlet lead\n(fixed)", align=(:center, :bottom), fontsize=13)
        text!(ax, 2.0, 0.88; text="upper wall: clamped cubic B-spline,\n$(s.ncp) free control points (x,y)  ●   endpoints pinned at the lead lips  ■",
              align=(:center, :bottom), fontsize=13, color=:royalblue3)
        text!(ax, 2.0, -0.88; text="lower wall: same, mirrored", align=(:center, :top), fontsize=13, color=:firebrick3)
        text!(ax, p[1], p[2] - 0.32; text="obstacle: r(θ) = R₀ + Σₙ aₙcos nθ + bₙsin nθ,  n ≤ $(s.nharm)\ncenter (x₀,y₀) free",
              align=(:center, :top), fontsize=13)
        text!(ax, 0.05, -0.95; text="box $(s.L)×$(s.Hbox), pixel grid $(s.n[1])×$(s.n[2]) (h = $(round(s.L/s.n[1]; digits=3)))\nfluid = polygon enclosed by the two walls + leads;\nsolid realised as Brinkman drag α(χ)u",
              align=(:left, :bottom), fontsize=11)
        text!(ax, 0.2, 0.08; text="I", fontsize=14, align=(:left, :bottom))
    end
end

fig = Figure(size=(1400, 1500))
Label(fig[0, 1], "Chamber parametrization: $(ElectronHydro.nshape(s)) parameters = 3 + 2·$(s.nharm) (obstacle) + 2·2·$(s.ncp) (walls)", fontsize=18, tellwidth=false)
ax1 = Axis(fig[1, 1], aspect=DataAspect(), title="starting shape", xlabel="x", ylabel="y", limits=(0, s.L, -s.Hbox/2 - 0.3, s.Hbox/2 + 0.3))
panel!(ax1, s, p0; annotate=true)
m = match(r"state_(\d+)", ARGS[1])
label = m === nothing ? splitext(basename(ARGS[1]))[1] : "state $(m.captures[1])"
ax2 = Axis(fig[2, 1], aspect=DataAspect(), title="optimized ($label, I/ν = $(s.Re), Di = $(round(st["info"].Di; sigdigits=4)))",
           xlabel="x", ylabel="y", limits=(0, s.L, -s.Hbox/2 - 0.3, s.Hbox/2 + 0.3))
panel!(ax2, s, popt)
save(ARGS[2], fig)
println("saved ", ARGS[2])
