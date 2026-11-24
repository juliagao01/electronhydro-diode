# Cold solves of a saved chamber design at other currents: contact and mid-lead D as in the probe objective.
# Usage: julia scripts/design/re_eval_probe.jl <state.jld2> <Re> [<Re> ...]
using ElectronHydro, JLD2, Printf
ElectronHydro.OVERHANG[] = 0.0
st = load(ARGS[1]); p = st["p"]
for a in ARGS[2:end]
    Re = parse(Float64, a); s = ElectronHydro.with(st["spec"]; Re); c = DesignCache(s)
    try
        i = evaluate_design(c, p, zeros(length(c.xc)); need_grad=false, probe=0.5).info
        println(@sprintf("%s  I/ν=%g  Δp_fwd=%.3f Δp_rev=%.3f D=%.4f  mid-lead: fwd=%.3f rev=%.3f D=%.4f",
                         ARGS[1], Re, i.Δpf, i.Δpr, i.Di, i.Δpfp, i.Δprp, i.Dp))
    catch err
        println("$(ARGS[1])  I/ν=$Re  no steady solution: ", first(sprint(showerror, err), 80))
    end
    flush(stdout)
end
