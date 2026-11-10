# Cold-start re-solve of a range of saved states to locate where the steady reverse solution becomes
# non-unique / fails (chamber at I/ν = 80).
using ElectronHydro, JLD2, Printf
tag = ARGS[1]; i0 = parse(Int, ARGS[2]); i1 = parse(Int, ARGS[3]); step = length(ARGS) > 3 ? parse(Int, ARGS[4]) : 1
c = nothing
for it in i0:step:i1
    f = @sprintf("out/%s/state_%04d.jld2", tag, it)
    isfile(f) || continue
    st = load(f); s = st["spec"]
    global c = c === nothing ? DesignCache(s) : c
    try
        ev = evaluate_design(c, st["p"], st["ρ"]; need_grad=false)
        println(@sprintf("state %3d  warm-run Di=%.4f  cold Di=%.4f  Δp=(%.3f, %.3f)", it, st["info"].Di, ev.info.Di, ev.info.Δpf, ev.info.Δpr))
    catch err
        println(@sprintf("state %3d  warm-run Di=%.4f  cold: FAILED (%s)", it, st["info"].Di, first(sprint(showerror, err), 70)))
    end
    flush(stdout)
end
