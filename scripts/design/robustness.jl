# Robustness to smoothing: re-evaluate a saved design after (1) dropping obstacle Fourier harmonics
# above nkeep, (2) additionally smoothing wall control points / bite depths with a 1-2-1 filter.
using ElectronHydro, JLD2, Printf
using ElectronHydro: wall_offset, nshape
st = load(ARGS[1]); s = st["spec"]; p0 = st["p"]; ρ0 = st["ρ"]
haskey(ENV, "RE") && (s = ElectronHydro.with(s; Re=parse(Float64, ENV["RE"])))   # optional current override
println("Re (I/ν) = ", s.Re)
c = DesignCache(s)
ρb = ρ0 .* c.mask                                   # keep pixels as in the saved state (binarize for v1)
if any(ρb .> 0)
    ρb = Float64.(c.F * ρb .> 0.5)
end
function smooth_walls(s::ChamberSpec, p, passes)
    q = copy(p)
    for _ in 1:passes, k in 1:2
        o = wall_offset(s, k); n = s.ncp
        xs = [q[o+2i-1] for i in 1:n]; ys = [q[o+2i] for i in 1:n]
        for i in 2:n-1
            q[o+2i-1] = 0.25xs[i-1] + 0.5xs[i] + 0.25xs[i+1]
            q[o+2i] = 0.25ys[i-1] + 0.5ys[i] + 0.25ys[i+1]
        end
    end
    q
end
function smooth_walls(s::DesignSpec, p, passes)
    q = copy(p)
    for _ in 1:passes, k in 1:2
        o = wall_offset(s, k); n = s.ncp
        d = [q[o+3+n+i] for i in 1:n]
        for i in 2:n-1
            q[o+3+n+i] = 0.25d[i-1] + 0.5d[i] + 0.25d[i+1]
        end
    end
    q
end
function drop_harmonics(s, p, nkeep)
    q = copy(p)
    for n in nkeep+1:s.nharm
        q[3+n] = 0.0; q[3+s.nharm+n] = 0.0
    end
    q
end
cases = [("as saved", p0),
         ("harmonics n≤4 only", drop_harmonics(s, p0, 4)),
         ("harmonics n≤2 only", drop_harmonics(s, p0, 2)),
         ("circle (no harmonics)", drop_harmonics(s, p0, 0)),
         ("n≤4 + walls smoothed ×1", smooth_walls(s, drop_harmonics(s, p0, 4), 1)),
         ("n≤4 + walls smoothed ×3", smooth_walls(s, drop_harmonics(s, p0, 4), 3)),
         ("circle + walls smoothed ×3", smooth_walls(s, drop_harmonics(s, p0, 0), 3))]
println("design: ", ARGS[1])
for (name, p) in cases
    try
        ev = evaluate_design(c, p, ρb; need_grad=false)
        println(@sprintf("%-28s Δp_fwd=%.4f Δp_rev=%.4f  Di=%.4f", name, ev.info.Δpf, ev.info.Δpr, ev.info.Di))
    catch err
        println(@sprintf("%-28s solve FAILED (%s)", name, first(sprint(showerror, err), 60)))
    end
    flush(stdout)
end
