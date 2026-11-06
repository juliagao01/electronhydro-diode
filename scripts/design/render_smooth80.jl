# Render the fabricable (polished, nharm=4) design at I/ν = 80 — the "smooth" counterpart of state 63.
using ElectronHydro, JLD2, Printf, CairoMakie
st = load("out/clean_polish/state_0015.jld2"); s = ElectronHydro.with(st["spec"]; Re=80.0); p = st["p_next"]
c = DesignCache(s)
ev = evaluate_design(c, p, zeros(length(c.xc)); need_grad=false)
println(@sprintf("smooth design at I/ν=80: Δp_fwd=%.3f Δp_rev=%.3f  Di=%.4f", ev.info.Δpf, ev.info.Δpr, ev.info.Di))
save("out/clean/smooth_Re80.png", plot_design(c, ev.fields, ev.info; title="fabricable chamber (n≤4, smoothed walls)  I/ν=80  Di=$(round(ev.info.Di; sigdigits=4))"))
