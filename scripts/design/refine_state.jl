# Carry a saved chamber design into a richer parameterization (more wall control points, more obstacle
# harmonics) so an optimization with more parameters can start from the converged smaller one.
#   walls:    least-squares fit of the new control points to the old spline (lips fixed). Exact when the new
#             knot intervals halve the old ones: ncp -> 2*ncp - 1 (4 -> 7 -> 13 -> 25, 10 -> 19 -> 37).
#   obstacle: extra harmonics start at zero.
# Usage: julia scripts/design/refine_state.jl <state.jld2> <nharm> <ncp> <out.jld2>
using ElectronHydro, JLD2, Printf, LinearAlgebra
using ElectronHydro: wall_offset, lead_offsets, bspline_sample, nbase
st = load(ARGS[1]); s = st["spec"]; p = st["p"]
nh = parse(Int, ARGS[2]); ncp = parse(Int, ARGS[3])
s2 = ElectronHydro.with(s; nharm=nh, ncp=ncp)
hasoff = length(p) == nbase(s) + 2
ya, yb = lead_offsets(s, p)
q = zeros(nbase(s2) + (hasoff ? 2 : 0))
q[1:3] .= p[1:3]
for n in 1:min(nh, s.nharm)
    q[3+n] = p[3+n]; q[3+nh+n] = p[3+s.nharm+n]
end
hasoff && (q[end-1:end] .= p[end-1:end])

m = 801
basis(K) = hcat([first.(bspline_sample([(i == k ? 1.0 : 0.0, 0.0) for i in 1:K], m)) for k in 1:K]...)
B = basis(ncp + 2)
maxres = 0.0
for k in 1:2
    sgn = k == 1 ? 1.0 : -1.0
    o = wall_offset(s, k); o2 = wall_offset(s2, k)
    Q = [(s.xa, ya + sgn * s.W / 2); [(p[o+2i-1], p[o+2i]) for i in 1:s.ncp]; (s.xb, yb + sgn * s.W / 2)]
    C = bspline_sample(Q, m)
    for (d, lipa, lipb) in ((1, s.xa, s.xb), (2, ya + sgn * s.W / 2, yb + sgn * s.W / 2))
        rhs = getindex.(C, d) .- B[:, 1] .* lipa .- B[:, end] .* lipb
        x = B[:, 2:end-1] \ rhs
        global maxres = max(maxres, maximum(abs, B[:, 2:end-1] * x .- rhs))
        for i in 1:ncp
            q[o2+2i-(2-d)] = x[i]
        end
    end
end
println(@sprintf("refined %s: nharm %d -> %d, ncp %d -> %d, parameters %d -> %d, max wall fit error %.2e",
                 ARGS[1], s.nharm, nh, s.ncp, ncp, nbase(s), nbase(s2), maxres))
jldsave(ARGS[4]; spec=s2, p=q, ρ=st["ρ"])
println("saved ", ARGS[4])
