# Solve a saved design at other currents and report D at the contacts and between mid-lead probes.
# Usage: julia scripts/design/re_eval.jl <state.jld2> <Re> [<Re> ...]
using ElectronHydro, JLD2, Printf, Statistics
using Gridap: Point
st = load(ARGS[1]); p = st["p"]
for a in ARGS[2:end]
    Re = parse(Float64, a)
    s = ElectronHydro.with(st["spec"]; Re)
    c = DesignCache(s)
    χ = geom_density(s, p, c.xc, c.yc)
    rf = rr = nothing
    try
        rf = ElectronHydro.solve_density(c, χ, "left", "right", nothing)
        rr = ElectronHydro.solve_density(c, χ, "right", "left", nothing)
    catch err
        msg = sprint(showerror, err)
        println(@sprintf("I/ν=%g  no steady solution: %s", Re, msg[1:min(end, 80)]))
        continue
    end
    sm(ph, x) = mean(ph(Point(x, y)) for y in range(-0.4s.W, 0.4s.W; length=17))
    Dp = (sm(rr.ph, s.L - 0.5) - sm(rr.ph, 0.5)) / (sm(rf.ph, 0.5) - sm(rf.ph, s.L - 0.5))
    println(@sprintf("I/ν=%g  contacts: Δp_fwd=%.3f Δp_rev=%.3f D=%.4f   mid-lead probes: D=%.4f",
                     Re, rf.params.delta_p, rr.params.delta_p, rr.params.delta_p / rf.params.delta_p, Dp))
end
