# Random feasible starting design: every shape parameter uniform within its bounds, projected, obstacle
# shrunk until the clearance is met, and both directions must have a steady solution.
# Usage: julia scripts/design/random_init.jl <out.jld2> <seed> [Re=60] [gap=0.1] [overhang=0]
using ElectronHydro, JLD2, Printf, Random
seed = parse(Int, ARGS[2]); Re = length(ARGS) > 2 ? parse(Float64, ARGS[3]) : 60.0
gap = length(ARGS) > 3 ? parse(Float64, ARGS[4]) : 0.1
ElectronHydro.OVERHANG[] = length(ARGS) > 4 ? parse(Float64, ARGS[5]) : 0.0
s = ChamberSpec(n=(160, 80), nharm=2, ncp=10, Re=Re, Da=1.0); c = DesignCache(s)
lo, hi = shape_bounds(s); rng = MersenneTwister(seed)
for attempt in 1:50
    p = lo .+ rand(rng, length(lo)) .* (hi .- lo)
    ElectronHydro.project_shape!(p, s, lo, hi)
    while minimum(obstacle_clearance(s, p)) < gap + 0.01 && p[3] > lo[3] + 1e-6
        p[3] = max(lo[3], 0.9p[3])
    end
    clr = minimum(obstacle_clearance(s, p))
    clr < gap && continue
    try
        ev = evaluate_design(c, p, zeros(length(c.xc)); need_grad=false)
        println(@sprintf("seed %d attempt %d: Δp_fwd=%.3f Δp_rev=%.3f D=%.4f clearance=%.3f center=(%.2f, %.2f) R0=%.2f",
                         seed, attempt, ev.info.Δpf, ev.info.Δpr, ev.info.Di, clr, p[1], p[2], p[3]))
        jldsave(ARGS[1]; p, ρ=zeros(length(c.xc)), J=-log(ev.info.Di), info=ev.info, spec=s)
        exit(0)
    catch err
        println("seed $seed attempt $attempt: no steady solution, resampling")
    end
end
error("no feasible random design found")
