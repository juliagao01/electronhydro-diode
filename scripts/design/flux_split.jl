# Where does the current go around the obstacle?  Integrate u_x on the pixel column through the
# obstacle centre and split the flux into the gap above and the gap below the obstacle, for both
# bias directions.  Usage: julia scripts/design/flux_split.jl <state.jld2> [Re]
using ElectronHydro, JLD2, Printf, Gridap
file = ARGS[1]; Re = length(ARGS) > 1 ? parse(Float64, ARGS[2]) : nothing
st = load(file); s = st["spec"]; s = Re === nothing ? s : ElectronHydro.with(s; Re)
p = st["p"]; c = DesignCache(s)
χ = geom_density(s, p, c.xc, c.yc)
nx, ny = s.n; hx, hy = ElectronHydro.hcell(s)
x0, y0 = p[1], p[2]
ic = clamp(round(Int, (x0 - c.xc[1]) / hx) + 1, 1, nx)
col = [ic + (j - 1) * nx for j in 1:ny]
ux(r) = collect(Gridap.CellData.get_array(∫(r.uh ⋅ VectorValue(1.0, 0.0)) * c.dΩ)) ./ c.area
fluid = χ[col] .< 0.5
ys = c.yc[col]
# obstacle = the solid run containing y0; above/below = fluid on each side of it
jo = clamp(round(Int, (y0 - ys[1]) / hy) + 1, 1, ny)
jtop = jo; while jtop < ny && !fluid[jtop+1]; global jtop += 1; end
jbot = jo; while jbot > 1 && !fluid[jbot-1]; global jbot -= 1; end
println(@sprintf("column x=%.3f  obstacle solid y∈[%.3f, %.3f]", c.xc[ic], ys[jbot]-hy/2, ys[jtop]+hy/2))
up_gap = count(fluid[jtop+1:end]) * hy; lo_gap = count(fluid[1:jbot-1]) * hy
println(@sprintf("fluid gap above obstacle = %.3f, below = %.3f  (lead width W = %.2f)", up_gap, lo_gap, s.W))
for (src, drn, lab) in (("left","right","forward"), ("right","left","reverse"))
    r = ElectronHydro.solve_density(c, χ, src, drn, nothing)
    u = ux(r)[col]
    Iup = sum(u[jtop+1:end] .* fluid[jtop+1:end]) * hy
    Ilo = sum(u[1:jbot-1] .* fluid[1:jbot-1]) * hy
    Itot = Iup + Ilo
    println(@sprintf("%s: Δp=%.3f  I_above=%+.4f (%.0f%%)  I_below=%+.4f (%.0f%%)  total=%+.4f (I=%.3f)",
            lab, r.params.delta_p, Iup, 100Iup/Itot, Ilo, 100Ilo/Itot, Itot, c.I))
end
