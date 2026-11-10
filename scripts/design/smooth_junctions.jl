# Smooth the wall corners where the chamber meets the leads. Wall control points may overhang the
# lead junctions (x < xa or x > xb), which makes the clamped B-spline loop past the lip and return to
# it at a sharp angle. For each wall end, fold every overhanging control point (plus any neighbor that
# no longer leaves room at the 2hx = 0.05 spacing) onto the straight segment from the next interior
# control point to the lip, then re-solve. The upper outlet corner was already handled by
# smooth_corner.jl; this treats all four junction corners with one rule.
# The fold follows y = y_lip + (y_i - y_lip) * t^γ with t the normalized distance from the lip, so γ = 1
# is a straight ramp and γ < 1 hugs the original wall longer (keeps more of the passage under the
# obstacle open) before turning into the lip.
# Usage: julia scripts/design/smooth_junctions.jl <in.jld2> <out.jld2> [γ=0.5]
using ElectronHydro, JLD2, Printf
st = load(ARGS[1]); s = st["spec"]; p = copy(st["p"])
ncp, w2, δ = s.ncp, s.W / 2, 0.05
γ = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 0.5
for k in 1:2
    o = ElectronHydro.wall_offset(s, k)
    w = reshape(view(p, o+1:o+2ncp), 2, ncp)
    sgn = k == 1 ? 1.0 : -1.0
    name = k == 1 ? "upper" : "lower"
    println(name, " before: x=", round.(w[1, :]; digits=3), " y=", round.(w[2, :]; digits=3))
    for (xl, dir) in ((s.xa, +1), (s.xb, -1))          # inlet lip (fold rightward), outlet lip (fold leftward)
        idx(j) = dir == 1 ? j : ncp + 1 - j            # j-th control point counting from this end
        m = 0
        while m < ncp - 2
            over = dir == 1 ? w[1, idx(m+1)] < xl + δ : w[1, idx(m+1)] > xl - δ   # overhangs or sits on the lip
            inner = w[1, idx(m+1)]                        # x of the next interior point if we stop here
            room = dir == 1 ? inner >= xl + δ * (m + 1) : inner <= xl - δ * (m + 1)
            (over || !room) ? (m += 1) : break
        end
        m == 0 && continue
        xi, yi = w[1, idx(m+1)], w[2, idx(m+1)]       # next interior point: fold onto the line (lip) -> (xi, yi)
        for j in 1:m
            x = xl + dir * δ * j
            w[1, idx(j)] = x
            w[2, idx(j)] = sgn * w2 + (yi - sgn * w2) * ((x - xl) / (xi - xl))^γ
        end
        println("  ", name, dir == 1 ? " inlet" : " outlet", ": folded ", m, " control point(s)")
    end
    println(name, " after:  x=", round.(w[1, :]; digits=3), " y=", round.(w[2, :]; digits=3))
end
lo, hi = shape_bounds(s); ElectronHydro.project_shape!(p, s, lo, hi)
c = DesignCache(s)
ev = evaluate_design(c, p, zeros(length(c.xc)); need_grad=false)
println(@sprintf("I/ν=%g  Δp_fwd=%.3f Δp_rev=%.3f  Di=%.4f  clearance=%.3f", s.Re, ev.info.Δpf, ev.info.Δpr, ev.info.Di, minimum(obstacle_clearance(s, p))))
jldsave(ARGS[2]; p, ρ=zeros(length(c.xc)), J=-log(ev.info.Di), info=ev.info, spec=s)
