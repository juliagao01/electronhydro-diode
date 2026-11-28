# Projected-Adam shape + topology optimization of diodicity.
#   julia --project scripts/design/optimize.jl <tag> [key=value ...]
# keys: nx ny nharm Re Da iters lr_p lr_rho pixels_from beta0 beta1 betav resume=<state.jld2> plot_every
#       gap=<min obstacle–wall clearance> betag=<its penalty weight, default 200>
#       leadshift=1 <also optimize the vertical offsets of the inlet and outlet leads (chamber only)>
#       overhang=<how far wall control points may pass the lead junctions in x, default 0.2; 0 = smooth junctions>
using ElectronHydro, JLD2, Printf, LinearAlgebra

args = Dict{String,String}()
tag = length(ARGS) >= 1 ? ARGS[1] : "run"
for a in ARGS[2:end]
    k, v = split(a, "=", limit=2); args[String(k)] = String(v)
end
getf(k, d) = parse(Float64, get(args, k, string(d)))
geti(k, d) = parse(Int, get(args, k, string(d)))

s = get(args, "geom", "channel") == "chamber" ?
    ChamberSpec(n=(geti("nx", 160), geti("ny", 80)), nharm=geti("nharm", 8), ncp=geti("ncp", 10),
                Re=getf("Re", 80.0), Da=getf("Da", 1.0)) :
    DesignSpec(n=(geti("nx", 120), geti("ny", 60)), nharm=geti("nharm", 12),
               Re=getf("Re", 50.0), Da=getf("Da", 1.0))
ElectronHydro.OVERHANG[] = getf("overhang", 0.2)
ElectronHydro.LEADSHIFT[] = geti("leadshift", 0) == 1 || haskey(args, "leadfix")   # two extra parameters: inlet and outlet lead offsets in y
# leadfix=<inlet>,<outlet>: hold the lead offsets at these values (use multiples of the cell height)
ElectronHydro.DUCTBOUND[] = geti("ductbound", 0) == 1   # with leadfix: walls may not cut into the straight duct between the leads
haskey(args, "leadfix") && (ElectronHydro.LEADFIX[] = Tuple(parse.(Float64, split(args["leadfix"], ","))))
# shape vectors saved without lead offsets are padded with zeros when leadshift=1
fit(q) = length(q) == length(p) ? q : length(q) == length(p) - 2 ? vcat(q, 0.0, 0.0) : error("shape length $(length(q)) does not fit $(length(p))")
c = DesignCache(s)
outdir = joinpath("out", tag)
println("spec: ", s, " overhang=", ElectronHydro.OVERHANG[]); println("cells=$(length(c.xc)) h=$(ElectronHydro.hcell(s)) nshape=$(ElectronHydro.nshape(s)) I=$(c.I) γ=$(c.γ)")

p = default_shape(s)
ρ = zeros(length(c.xc))
start = 1
adam_state = nothing
p_prev = nothing; ρ_prev = nothing
dp_budget = getf("dp_budget", Inf)
if haskey(args, "resume")
    st = load(args["resume"])
    if haskey(st, "p_next")                   # new-style checkpoint: continue from the post-step state
        p .= fit(st["p_next"]); ρ .= st["ρ_next"]
        p_prev = fit(copy(st["p"])); ρ_prev = copy(st["ρ"])     # the evaluated design solved: backtrack target
        st["budget"] > 0 && !isinf(st["budget"]) && (dp_budget = st["budget"]; println("budget restored: $dp_budget"))
    else                                      # old-style: p is pre-step; the resumed iteration redoes that step
        p .= fit(st["p"]); ρ .= st["ρ"]
    end
    haskey(st, "adam") && (adam_state = st["adam"]; println("Adam moments restored (t=$(adam_state.t))"))
    st["spec"].Re == s.Re && st["spec"].Da == s.Da || @warn "resuming with a different Re/Da than the checkpoint" st["spec"].Re s.Re
    start = parse(Int, match(r"state_(\d+)", args["resume"]).captures[1]) + 1
    println("resumed from $(args["resume"]) at iteration $start")
elseif haskey(args, "init")
    st = load(args["init"])         # take a shape from another run (e.g. coarse → fine), restart Adam
    p .= fit(st["p"])
    length(st["ρ"]) == length(ρ) && (ρ .= st["ρ"])
    println("initialised from $(args["init"])")
end

ElectronHydro.LEADFIX[] === nothing || (p[end-1:end] .= ElectronHydro.LEADFIX[]; p_prev === nothing || (p_prev[end-1:end] .= ElectronHydro.LEADFIX[]))
iters = geti("iters", 60)
β0, β1 = getf("beta0", 0.0), getf("beta1", 2.0)
pixels_from = geti("pixels_from", 1)
# binarity continuation: β ramps linearly from β0 to β1 over the pixel phase
βsched(it) = it < pixels_from ? 0.0 : β0 + (β1 - β0) * clamp((it - pixels_from) / max(iters - 1, 1), 0, 1)

hist = adam_optimize!(c, p, ρ; iters, lr_p=getf("lr_p", 0.004), lr_ρ=getf("lr_rho", 0.05),
                      β=βsched, βv=getf("betav", 0.05), pixels_from, outdir,
                      plot_every=geti("plot_every", 1), tag, start_iter=start,
                      βR=getf("betaR", 0.0), dp_budget,
                      harmonic_scaling=geti("harmonic_scaling", 1) == 1, adam_state,
                      coldstart=geti("coldstart", 0) == 1,
                      gap=getf("gap", 0.0), βg=getf("betag", 200.0), p_prev, ρ_prev,
                      probe=getf("probe", 0.0))
println("done. best J=$(minimum(hist[:, 2])) at iter $(Int(hist[argmin(hist[:, 2]), 1]))")
flush(stdout)
