# Cleaned ("fabricable") mockups of a saved chamber design: drop high obstacle harmonics, smooth the wall
# control points, re-evaluate at two currents, save states + frames.
using ElectronHydro, JLD2, Printf, CairoMakie
using ElectronHydro: wall_offset, nshape
st = load(ARGS[1]); s = st["spec"]; p63 = st["p"]
smooth_walls(s, p, passes) = begin
    q = copy(p)
    for _ in 1:passes, k in 1:2
        o = wall_offset(s, k); n = s.ncp
        xs = [q[o+2i-1] for i in 1:n]; ys = [q[o+2i] for i in 1:n]
        for i in 2:n-1
            q[o+2i-1] = 0.25xs[i-1] + 0.5xs[i] + 0.25xs[i+1]; q[o+2i] = 0.25ys[i-1] + 0.5ys[i] + 0.25ys[i+1]
        end
    end
    q
end
"""Repack p for a spec with fewer harmonics (drops aₙ,bₙ for n>N)."""
function repack(s, p, N)
    s2 = ElectronHydro.with(s; nharm=N)
    q = zeros(nshape(s2))
    q[1:3] = p[1:3]
    for n in 1:N
        q[3+n] = p[3+n]; q[3+N+n] = p[3+s.nharm+n]
    end
    q[3+2N+1:end] = p[3+2s.nharm+1:end]
    s2, q
end
variants = [("light", 6, 1), ("heavy", 4, 3)]
mkpath("out/clean")
for (name, N, passes) in variants
    s2, q = repack(s, smooth_walls(s, p63, passes), N)
    for Re in (60.0,)
        s3 = ElectronHydro.with(s2; Re)
        c = DesignCache(s3)
        try
            ev = evaluate_design(c, q, zeros(length(c.xc)); need_grad=false)
            println(@sprintf("%-6s n≤%d walls×%d  I/ν=%3.0f  Δp_fwd=%.3f Δp_rev=%.3f  diff=%.3f  Di=%.4f", name, N, passes, Re, ev.info.Δpf, ev.info.Δpr, ev.info.Δpr - ev.info.Δpf, ev.info.Di))
            save("out/clean/$(name)_Re$(Int(Re)).png", plot_design(c, ev.fields, ev.info; title="clean ($name: n≤$N, walls smoothed ×$passes)  I/ν=$(Int(Re))  Di=$(round(ev.info.Di; sigdigits=4))"))
            jldsave("out/clean/$(name)_Re$(Int(Re)).jld2"; p=q, ρ=zeros(length(c.xc)), J=0.0, info=ev.info, spec=s3, p_next=q, ρ_next=zeros(length(c.xc)), budget=Inf,
                    adam=(; pm=zeros(length(q)), pv=zeros(length(q)), ρm=zeros(length(c.xc)), ρv=zeros(length(c.xc)), t=0, ρt=0))
        catch err
            println(@sprintf("%-6s n≤%d walls×%d  I/ν=%3.0f  FAILED (%s)", name, N, passes, Re, first(sprint(showerror, err), 60)))
        end
        flush(stdout)
    end
end
