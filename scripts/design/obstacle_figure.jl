# Annotated figure answering "where is the obstacle?": geometry with the Fourier obstacle in its own
# color, and the forward / reverse current-density fields with streamlines and the measured flux split.
# Usage: julia scripts/design/obstacle_figure.jl <state.jld2> <out.png>
using ElectronHydro, JLD2, Printf, CairoMakie, Gridap
using ElectronHydro: fluid_polygon, obstacle_radius
st = load(ARGS[1]); s = st["spec"]; p = st["p"]; c = DesignCache(s)
χ = geom_density(s, p, c.xc, c.yc)
nx, ny = s.n; hx, hy = ElectronHydro.hcell(s)
xs = range(c.xc[1], c.xc[nx]; length=nx); ys = range(c.yc[1], c.yc[1+(ny-1)*nx]; length=ny)
g(v) = reshape(v, nx, ny)
cellavg(r, e) = collect(Gridap.CellData.get_array(∫(r.uh ⋅ e) * c.dΩ)) ./ c.area
rf = ElectronHydro.solve_density(c, χ, "left", "right", nothing)
rr = ElectronHydro.solve_density(c, χ, "right", "left", nothing)
# four-terminal D: mean pressure over the lead cross-sections at mid-lead (x = 0.5 and L - 0.5)
using Statistics; using Gridap: Point
yl = Float64.(ElectronHydro.lead_offsets(s, p))      # lead centerline offsets (zeros for states without them)
section_mean(ph, x) = (y0 = x < s.L / 2 ? yl[1] : yl[2]; mean(ph(Point(x, y0 + y)) for y in range(-0.4s.W, 0.4s.W; length=17)))
xl, xr = 0.5, s.L - 0.5
Dprobe = (section_mean(rr.ph, xr) - section_mean(rr.ph, xl)) / (section_mean(rf.ph, xl) - section_mean(rf.ph, xr))
ex, ey = VectorValue(1.0, 0.0), VectorValue(0.0, 1.0)
uf = (g(cellavg(rf, ex)), g(cellavg(rf, ey))); ur = (g(cellavg(rr, ex)), g(cellavg(rr, ey)))
spd(u) = sqrt.(u[1] .^ 2 .+ u[2] .^ 2)
jmax = max(maximum(spd(uf)), maximum(spd(ur)))
# flux split on the column through the obstacle center
ic = clamp(round(Int, (p[1] - c.xc[1]) / hx) + 1, 1, nx)
fluid = g(χ)[ic, :] .< 0.5
jo = clamp(round(Int, (p[2] - ys[1]) / hy) + 1, 1, ny)
jtop = jo; while jtop < ny && !fluid[jtop+1]; global jtop += 1; end
jbot = jo; while jbot > 1 && !fluid[jbot-1]; global jbot -= 1; end
function split(u)
    col = u[1][ic, :]
    Iup = sum(col[jtop+1:end] .* fluid[jtop+1:end]) * hy; Ilo = sum(col[1:jbot-1] .* fluid[1:jbot-1]) * hy
    100Iup / (Iup + Ilo), 100Ilo / (Iup + Ilo)
end
sf, sr = split(uf), split(ur)
# geometry
θ = range(0, 2π; length=400)
oc = Point2f[(p[1] + obstacle_radius(s, p, t) * cos(t), p[2] + obstacle_radius(s, p, t) * sin(t)) for t in θ]
fp = Point2f[(x, y) for (x, y) in fluid_polygon(s, p)]
H = s.Hbox / 2
lims = (0, s.L, -H - 0.1, H + 0.1)
fig = Figure(size=(1100, 1250))
Label(fig[0, 1:2], @sprintf("%s, I/ν = %g:  D = Δp reverse / Δp forward = %.3f at the contacts, %.3f between mid-lead probes (x = %g, %g)", splitext(basename(ARGS[1]))[1], s.Re, rr.params.delta_p / rf.params.delta_p, Dprobe, xl, xr), fontsize=18, tellwidth=false)
ax1 = Axis(fig[1, 1:2], aspect=DataAspect(), title="geometry: walls (gray) and the Fourier obstacle (orange)", limits=lims)
poly!(ax1, Point2f[(0, -H), (s.L, -H), (s.L, H), (0, H)], color=:gray55)
poly!(ax1, fp, color=:white, strokecolor=:black, strokewidth=1.2)
poly!(ax1, oc, color=(:darkorange, 0.9), strokecolor=:black, strokewidth=1.2)
vlines!(ax1, [c.xc[ic]], color=:red, linestyle=:dash, linewidth=1.5)
clr = minimum(obstacle_clearance(s, p))
note = clr < 0.03 ? @sprintf("It touches the upper wall (clearance %.2f): one channel.", clr) :
                    @sprintf("Minimum clearance to the walls: %.3f (lead width %.2f).", clr, s.W)
text!(ax1, 1.1, -0.35; text=@sprintf("obstacle (orange): center (%.2f, %.2f), R₀ = %.2f.\n%s", p[1], p[2], p[3], note), fontsize=12, align=(:left, :top))
text!(ax1, c.xc[ic] + 0.04, H - 0.05; text="flux measured on this column", color=:red, fontsize=11, align=(:left, :top))
arrows!(ax1, [0.3, 3.4], [0.0, 0.0], [0.35, 0.35], [0.0, 0.0], color=:black, linewidth=2, arrowsize=14)
text!(ax1, 0.48, 0.07; text="I (forward)", fontsize=12, align=(:center, :bottom))
for (row, (u, lab, dp, sp)) in enumerate(((uf, "forward (left → right)", rf.params.delta_p, sf),
                                           (ur, "reverse (right → left)", rr.params.delta_p, sr)))
    ax = Axis(fig[row+1, 1], aspect=DataAspect(), limits=lims,
              title=@sprintf("|j| %s   current below the obstacle: %.0f%%, above: %.0f%%", lab, sp[2], sp[1]))
    hm = heatmap!(ax, xs, ys, spd(u); colormap=:viridis, colorrange=(0, jmax))
    contour!(ax, xs, ys, g(χ); levels=[0.5], color=:white, linewidth=1.0)
    # streamlines from an interpolated field
    look(A) = (x, y) -> begin
        i = clamp(round(Int, (x - xs[1]) / hx) + 1, 1, nx); j = clamp(round(Int, (y - ys[1]) / hy) + 1, 1, ny)
        g(χ)[i, j] < 0.5 ? A[i, j] : 0.0
    end
    fx = look(u[1]); fy = look(u[2])
    streamplot!(ax, (x, y) -> Point2f(fx(x, y), fy(x, y)), xs[1] .. xs[end], ys[1] .. ys[end];
                color=_ -> (:white, 0.55), linewidth=0.8, arrow_size=6, gridsize=(40, 20), density=0.8)
    lines!(ax, oc, color=:darkorange, linewidth=2)
    Colorbar(fig[row+1, 2], hm, label="|j|")
end
save(ARGS[2], fig); println("wrote ", ARGS[2])
