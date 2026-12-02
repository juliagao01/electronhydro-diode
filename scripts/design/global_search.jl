# Coarse global search (differential evolution) over a reduced description of the chamber design, to look
# for basins the gradient optimizer cannot reach. Objective: four-terminal D between mid-lead probes,
# with the usual hinge on the contact Δp_fwd and the clearance enforced by shrinking the obstacle.
# Genes (17): obstacle x0, y0, R0, a1, a2, b1, b2; five upper-wall heights and five lower-wall depths at
# x = 1.1, 1.55, 2.0, 2.45, 2.9 (linear interpolation onto the 10 evenly spaced control points per wall).
# Every candidate is solved cold on an 80×40 mesh, so a score is a cold-reproducible steady result.
# Usage: julia scripts/design/global_search.jl <tag> [pop=40] [gens=12] [Re=60] [seed=1] [budget=30.72]
using ElectronHydro, JLD2, Printf, Random, LinearAlgebra
tag = ARGS[1]; arg(i, d) = length(ARGS) >= i ? parse(Float64, ARGS[i]) : d
NP, NG, Re, seed, budget = Int(arg(2, 40)), Int(arg(3, 12)), arg(4, 60.0), Int(arg(5, 1)), arg(6, 30.72)
gap, probe, βR = 0.1, 0.5, 2.0
ElectronHydro.OVERHANG[] = 0.0
s = ChamberSpec(n=(80, 40), nharm=2, ncp=10, Re=Re, Da=1.0); c = DesignCache(s)
lo, hi = shape_bounds(s)
glo = vcat(lo[1:7], fill(0.2, 5), fill(-0.95, 5)); ghi = vcat(hi[1:7], fill(0.95, 5), fill(-0.2, 5))
# OFFSET=1 (env): gene 18 is the outlet lead offset (inlet at 0; only the relative offset matters), snapped to
# whole coarse cells (0.05, also whole fine cells), with the walls kept outside the duct joining the leads.
const USEOFF = get(ENV, "OFFSET", "0") == "1"
USEOFF && (push!(glo, -0.5); push!(ghi, 0.5))
const NGENE = length(glo)
offset_of(g) = USEOFF ? 0.05 * round(g[18] / 0.05) : 0.0
xn = [1.1, 1.55, 2.0, 2.45, 2.9]
interp(h, x) = (i = clamp(searchsortedlast(xn, x), 1, 4); t = (x - xn[i]) / (xn[i+1] - xn[i]); (1 - t) * h[i] + t * h[i+1])
"genes → full shape vector (projected, obstacle shrunk to meet the clearance); nothing if infeasible"
function shape(g)
    lo, hi = Main.lo, Main.hi
    if USEOFF
        ElectronHydro.LEADSHIFT[] = true; ElectronHydro.LEADFIX[] = (0.0, offset_of(g)); ElectronHydro.DUCTBOUND[] = true
        lo, hi = shape_bounds(s)
    end
    p = zeros(length(lo)); p[1:7] .= g[1:7]
    USEOFF && (p[end] = offset_of(g))
    for k in 1:2
        o = ElectronHydro.wall_offset(s, k); h = g[7+5(k-1)+1:7+5k]
        for i in 1:s.ncp
            x = s.xa + (s.xb - s.xa) * (i - 0.5) / s.ncp
            p[o+2i-1] = x; p[o+2i] = interp(h, x)
        end
    end
    ElectronHydro.project_shape!(p, s, lo, hi)
    while minimum(obstacle_clearance(s, p)) < gap && p[3] > lo[3] + 1e-6
        p[3] = max(lo[3], 0.93p[3])
    end
    minimum(obstacle_clearance(s, p)) < gap ? nothing : p
end
"score to maximize: log D_probe − βR·hinge²; −Inf when infeasible or no steady solution"
function score(g)
    p = shape(g); p === nothing && return (-Inf, nothing, nothing)
    try
        ev = evaluate_design(c, p, zeros(length(c.xc)); need_grad=false, probe)
        hR = max(0.0, log(ev.info.Δpf) - log(budget))
        (log(ev.info.Dp) - βR * hR^2, p, ev.info)
    catch err
        say("  no result: " * first(sprint(showerror, err), 120)); (-Inf, p, nothing)
    end
end
outdir = "out/$tag"; mkpath(outdir); ck = "$outdir/population.jld2"; logio = open("$outdir/search.log", "a")
say(x) = (println(x); println(logio, x); flush(logio); flush(stdout))
rng = MersenneTwister(seed)
if isfile(ck)
    st = load(ck); G, F, P, gen0, nev = st["G"], st["F"], st["P"], st["gen"], st["nev"]; rng = st["rng"]
    say("resumed at generation $gen0")
else
    G = [glo .+ rand(rng, NGENE) .* (ghi .- glo) for _ in 1:NP]; F = fill(-Inf, NP); P = Vector{Any}(nothing, NP); gen0 = 0; nev = 0
    for i in 1:NP
        F[i], P[i], info = score(G[i]); global nev += 1
        info === nothing || say(@sprintf("gen 0 cand %2d  score=% .4f  D_probe=%.4f  D_contact=%.4f  Δp_fwd=%.2f", i, F[i], info.Dp, info.Di, info.Δpf))
    end
    jldsave(ck; G, F, P, gen=0, nev, rng, spec=s)
end
for gen in gen0+1:NG
    t0 = time()
    for i in 1:NP                                   # DE/rand/1/bin, F = 0.6, CR = 0.8
        r = randperm(rng, NP); r = r[r .!= i][1:3]
        v = clamp.(G[r[1]] .+ 0.6 .* (G[r[2]] .- G[r[3]]), glo, ghi)
        jr = rand(rng, 1:NGENE); u = [(rand(rng) < 0.8 || j == jr) ? v[j] : G[i][j] for j in 1:NGENE]
        f, p, info = score(u); global nev += 1
        if f > F[i]
            G[i] = u; F[i] = f; P[i] = p
        end
    end
    b = argmax(F)
    say(@sprintf("GEN %2d  best score=%.4f (D≈%.4f)  median=%.4f  feasible=%d/%d  evals=%d  %.0fs", gen, F[b], exp(F[b]), sort(F)[NP÷2], count(isfinite, F), NP, nev, time() - t0))
    jldsave(ck; G, F, P, gen, nev, rng, spec=s)
end
ord = sortperm(F; rev=true)
say("FINAL ranking (score, obstacle x0 y0 R0):")
for (k, i) in enumerate(ord[1:min(10, NP)])
    isfinite(F[i]) || break
    say(@sprintf("  #%d  score=%.4f  D≈%.4f  x0=%.2f y0=%.2f R0=%.2f  offset=%.2f", k, F[i], exp(F[i]), P[i][1], P[i][2], P[i][3], offset_of(G[i])))
    jldsave(@sprintf("%s/top%02d.jld2", outdir, k); p=P[i], ρ=zeros(prod((160, 80))), J=-F[i], spec=ElectronHydro.with(s; n=(160, 80)), genes=G[i], offset=offset_of(G[i]))
end
say("SEARCH DONE")
