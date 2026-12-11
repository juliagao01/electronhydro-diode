# Tesla valve benchmark with Re defined on its channel width d = 0.12 (L_re = 0.12), like the chamber's lead-
# width Re
using ElectronHydro, Printf
geo = joinpath(@__DIR__, "..", "..", "assets", "tesla_valve.geo")
model = build_model(geo; lc=0.015)
println("--- Tesla valve, Re on channel width d=0.12, Da=1:")
for Re in (10.0, 20.0, 40.0, 60.0, 80.0, 100.0)
    try
        f = solve_at(model; Re, Da=1.0, source="right", drain="left", L_re=0.12)
        r = solve_at(model; Re, Da=1.0, source="left", drain="right", L_re=0.12)
        println(@sprintf("Re_d=%5.1f  Δp(R→L)=%.4f  Δp(L→R)=%.4f  Di=%.4f", Re, f.params.delta_p, r.params.delta_p,
                         max(f.params.delta_p, r.params.delta_p) / min(f.params.delta_p, r.params.delta_p)))
    catch err
        println(@sprintf("Re_d=%5.1f  solve failed: %s", Re, first(sprint(showerror, err), 80)))
    end
    flush(stdout)
end
