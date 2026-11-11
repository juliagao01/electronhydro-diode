# Widen the passage above the obstacle: move the upper-wall dome control points radially away from the
# obstacle center by δ (neighbors shift sideways to keep spacing), project onto the bounds, save.
# Usage: julia scripts/design/widen_top.jl <in.jld2> <out.jld2> <δ> [first=5] [last=8]
using ElectronHydro, JLD2, Printf
st = load(ARGS[1]); s = st["spec"]; p = copy(st["p"]); δ = parse(Float64, ARGS[3])
i1 = length(ARGS) > 3 ? parse(Int, ARGS[4]) : 5; i2 = length(ARGS) > 4 ? parse(Int, ARGS[5]) : 8
o = ElectronHydro.wall_offset(s, 1); w = reshape(view(p, o+1:o+2s.ncp), 2, s.ncp)
x0, y0 = p[1], p[2]
for i in i1:i2
    d = [w[1, i] - x0, w[2, i] - y0]; d ./= hypot(d...)
    w[:, i] .+= δ .* d
end
for i in 1:i1-1; w[1, i] = max(s.xa, w[1, i] - δ * (i / (i1 - 1))); end
for i in i2+1:s.ncp-1; w[1, i] = min(s.xb, w[1, i] + δ); end
lo, hi = shape_bounds(s); ElectronHydro.project_shape!(p, s, lo, hi)
println("upper wall: ", round.(p[o+1:o+2s.ncp]; digits=3))
c = DesignCache(s); ev = evaluate_design(c, p, zeros(length(c.xc)); need_grad=false)
println(@sprintf("δ=%.2f  I/ν=%g  Δp_fwd=%.3f Δp_rev=%.3f  D=%.4f", δ, s.Re, ev.info.Δpf, ev.info.Δpr, ev.info.Di))
jldsave(ARGS[2]; p, ρ=zeros(length(c.xc)), J=-log(ev.info.Di), info=ev.info, spec=s)
