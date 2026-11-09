# Flatten the small hook in the upper wall at the outlet: the last two free upper control points
# overshoot the lead lip (x > xb) and poke a cusp into the outlet. Move them back onto a straight run
# at the wall bound so the clamped B-spline descends smoothly onto the lip, then re-solve cold.
# Usage: julia scripts/design/smooth_corner.jl <in.jld2> <out.jld2>
using ElectronHydro, JLD2, Printf
st = load(ARGS[1]); s = st["spec"]; p = copy(st["p"])
nh, ncp = s.nharm, s.ncp
o = 3 + 2nh                       # upper wall: interleaved (x,y) pairs at o+1:o+2ncp
up = reshape(view(p, o+1:o+2ncp), 2, ncp); ux = view(up, 1, :); uy = view(up, 2, :)
println("upper wall before: x=", round.(ux; digits=3), " y=", round.(uy; digits=3))
ybound = s.W / 2 + 0.05
ux[ncp-1] = ux[ncp-2] + 0.05; ux[ncp] = ux[ncp-1] + 0.05     # keep the PAVA spacing (2hx = 0.05)
uy[ncp-1] = ybound; uy[ncp] = ybound
lo, hi = shape_bounds(s); ElectronHydro.project_shape!(p, s, lo, hi)
println("upper wall after:  x=", round.(ux; digits=3), " y=", round.(uy; digits=3))
c = DesignCache(s)
ev = evaluate_design(c, p, zeros(length(c.xc)); need_grad=false)
println(@sprintf("I/ν=%g  Δp_fwd=%.3f Δp_rev=%.3f  Di=%.4f", s.Re, ev.info.Δpf, ev.info.Δpr, ev.info.Di))
jldsave(ARGS[2]; p, ρ=zeros(length(c.xc)), J=-log(ev.info.Di), info=ev.info, spec=s)
