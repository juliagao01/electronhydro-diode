# Evaluate a saved chamber design on other meshes (cold solves): contact and mid-lead D, as in the objective.
# Usage: julia scripts/design/mesh_eval.jl <state.jld2> <nx> [<nx> ...]     (ny = nx/2)
using ElectronHydro, JLD2, Printf
ElectronHydro.OVERHANG[] = 0.0
st = load(ARGS[1]); p = st["p"]
for a in ARGS[2:end]
    nx = parse(Int, a); s = ElectronHydro.with(st["spec"]; n=(nx, nx ÷ 2)); c = DesignCache(s); t0 = time()
    try
        i = evaluate_design(c, p, zeros(length(c.xc)); need_grad=false, probe=0.5).info
        println(@sprintf("%s  %dx%d  Δp_fwd=%.3f Δp_rev=%.3f D=%.4f  mid-lead: fwd=%.3f rev=%.3f D=%.4f  %.0fs",
                         ARGS[1], nx, nx ÷ 2, i.Δpf, i.Δpr, i.Di, i.Δpfp, i.Δprp, i.Dp, time() - t0))
    catch err
        println("$(ARGS[1])  $nx  failed: ", first(sprint(showerror, err), 100))
    end
    flush(stdout)
end
