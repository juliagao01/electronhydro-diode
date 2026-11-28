# Shape + topology optimization of a channel device on a fixed Cartesian pixel grid.
#
#   geometry (Fourier obstacle + two cubic-spline wall cut-outs) ──┐ smoothed
#   free per-pixel density (filtered, then tanh-projected)        ──┴─ Heaviside ─→ χ_c ∈ [0,1] per cell
#
# Solid is realised as a Brinkman drag α(χ)·u in the incompressible Navier–Stokes
# solve of Solver.jl (Borrvall–Petersson interpolation). Objective: diodicity,
#     J = log Δp_fwd − log Δp_rev        at the same |I| in both directions,
# plus a binarity penalty β·⟨χ(1−χ)⟩ and a volume penalty on the pixel field.
# Gradient: exact discrete adjoint of the Newton-converged Gridap system,
# chained through the projection (ForwardDiff for the shape parameters,
# analytic + filter-transpose for the pixels). Optimizer: projected Adam.

# ------------------------------------------------------------------ spec

abstract type AbstractDesignSpec end

Base.@kwdef struct DesignSpec <: AbstractDesignSpec
    L::Float64 = 4.0            # channel length (x ∈ [0, L]); left/right faces are the contacts
    W::Float64 = 1.0            # nominal channel width between the nominal walls
    margin::Float64 = 0.25      # solid band beyond each nominal wall, where cut-outs are carved
    n::Tuple{Int,Int} = (160, 60)
    nharm::Int = 8              # Fourier harmonics of the obstacle radius r(θ) (h≈0.02 resolves ≲8)
    ncp::Int = 5                # spline control points per wall cut-out
    Re::Float64 = 50.0          # Re = u_mean·W/ν = I/ν (width cancels in 2D)
    Da::Float64 = 1.0           # γ = ν/Da
    ν::Float64 = 0.01
    alpha_max::Float64 = 5e3    # Brinkman drag of full solid
    q::Float64 = 0.1            # Borrvall–Petersson convexity parameter
    eps_cells::Float64 = 0.5    # Heaviside smearing width, in cells (1.0 overshoots wall dissipation ~35%)
    filter_cells::Float64 = 2.0 # pixel density filter radius, in cells
    proj_eta::Float64 = 0.2     # tanh projection sharpness of the filtered pixel field
    design_x::Tuple{Float64,Float64} = (1.0, 3.0)   # design region: pixels, obstacle and cut-outs live here (clean 1W leads)
    rmin::Float64 = 0.03        # floor on the obstacle radius
end

"""Copy of a @kwdef spec with some fields replaced, e.g. `with(s; n=(200,75), Re=40.0)`."""
function with(s::AbstractDesignSpec; kw...)
    T = typeof(s)
    bad = setdiff(keys(kw), fieldnames(T))
    isempty(bad) || error("with: unknown field(s) $(collect(bad)) for $T")
    T(; (f => get(kw, f, getfield(s, f)) for f in fieldnames(T))...)
end

Htot(s::AbstractDesignSpec) = s.W + 2s.margin
hcell(s::AbstractDesignSpec) = (s.L / s.n[1], Htot(s) / s.n[2])
nshape(s::DesignSpec) = 3 + 2s.nharm + 2 * (3 + 2s.ncp)
wall_offset(s::DesignSpec, k) = 3 + 2s.nharm + (k - 1) * (3 + 2s.ncp)

# Shape-parameter vector layout
#   1 x0, 2 y0, 3 R0, 4:3+N aₙ, 4+N:3+2N bₙ,
#   then for each wall k=1 (top), 2 (bottom), at offset o = wall_offset(s,k):
#   o+1 xa, o+2 xb (cut-out window), o+3 … o+3+ncp gap logits (ncp+1 of them),
#   o+4+ncp … o+3+2ncp depths dᵢ ≥ 0 (into the wall).

"""Starting shape: a slightly offset circle, shallow symmetric bites mid-channel."""
function default_shape(s::DesignSpec; x0=s.L/2 + 0.15, y0=0.05, R0=0.25, bite=0.04)
    p = zeros(nshape(s))
    p[1], p[2], p[3] = x0, y0, R0
    for k in 1:2
        o = wall_offset(s, k)
        p[o+1] = s.L/2 - 0.5
        p[o+2] = s.L/2 + 0.5
        p[o+3:o+3+s.ncp] .= 0.0
        p[o+4+s.ncp:o+3+2s.ncp] .= bite
    end
    p
end

"""Box bounds (lo, hi) per shape parameter; the xa<xb+gap ordering is enforced in `project_shape!`."""
function shape_bounds(s::DesignSpec)
    hx, hy = hcell(s)
    lo = fill(-Inf, nshape(s)); hi = fill(Inf, nshape(s))
    xa, xb = s.design_x
    lo[1], hi[1] = xa + 0.2, xb - 0.2
    lo[2], hi[2] = -0.35 * s.W, 0.35 * s.W
    lo[3], hi[3] = 0.08, 0.42 * s.W
    for n in 1:s.nharm                       # per-harmonic bound ~0.12/n keeps r(θ) > 0 and resolvable
        hi[3+n] = hi[3+s.nharm+n] = 0.12 / n
        lo[3+n] = lo[3+s.nharm+n] = -0.12 / n
    end
    for k in 1:2
        o = wall_offset(s, k)
        lo[o+1], hi[o+1] = xa, xb
        lo[o+2], hi[o+2] = xa, xb
        lo[o+3:o+3+s.ncp] .= -1.5; hi[o+3:o+3+s.ncp] .= 1.5
        lo[o+4+s.ncp:o+3+2s.ncp] .= 0.0; hi[o+4+s.ncp:o+3+2s.ncp] .= s.margin - 2hy
    end
    lo, hi
end

function project_shape!(p, s::DesignSpec, lo, hi; min_window=0.4)
    p .= clamp.(p, lo, hi)
    for k in 1:2
        o = wall_offset(s, k)
        if p[o+2] - p[o+1] < min_window
            mid = 0.5 * (p[o+1] + p[o+2])
            p[o+1] = mid - min_window / 2; p[o+2] = mid + min_window / 2
        end
        if p[o+1] < lo[o+1]                       # shift the window back into its box
            δ = lo[o+1] - p[o+1]; p[o+1] += δ; p[o+2] += δ
        elseif p[o+2] > hi[o+2]
            δ = p[o+2] - hi[o+2]; p[o+1] -= δ; p[o+2] -= δ
        end
    end
    p
end

# ------------------------------------------------------------------ mesh

"""
    channel_model(s) -> model

Cartesian pixel grid on [0,L]×[−Htot/2, Htot/2], tagged "walls" (top, bottom and
the four corners: no-slip), "left" and "right" (the contacts, left free).
"""
function channel_model(s::AbstractDesignSpec)
    H = Htot(s)
    model = CartesianDiscreteModel((0.0, s.L, -H / 2, H / 2), s.n)
    labels = get_face_labeling(model)
    add_tag_from_tags!(labels, "walls", [1, 2, 3, 4, 5, 6])
    add_tag_from_tags!(labels, "left", [7])
    add_tag_from_tags!(labels, "right", [8])
    model
end

"""Cell centres (xc, yc) in cell order. For the Cartesian model x runs fastest."""
function cell_centers(model)
    coords = get_cell_coordinates(Triangulation(model))
    xc = Float64[]; yc = Float64[]
    for c in coords
        m = sum(c) / length(c)
        push!(xc, m[1]); push!(yc, m[2])
    end
    xc, yc
end

# ------------------------------------------------------------------ geometry → density

softplus(z) = z > 0 ? z + log1p(exp(-z)) : log1p(exp(z))
smoothfloor(r, rmin; k=50.0) = rmin + softplus(k * (r - rmin)) / k
heaviside(φ, ε) = 0.5 * (1 + tanh(φ / ε))

"""Natural cubic spline second derivatives M at the knots (xs sorted)."""
function natural_spline_coeffs(xs::AbstractVector, ys::AbstractVector)
    T = promote_type(eltype(xs), eltype(ys))
    m = length(xs)
    n = m - 2
    M = zeros(T, m)
    n >= 1 || return M
    h = [xs[i+1] - xs[i] for i in 1:m-1]
    a = zeros(T, n); b = zeros(T, n); c = zeros(T, n); d = zeros(T, n)
    for i in 1:n
        a[i] = h[i]
        b[i] = 2 * (h[i] + h[i+1])
        c[i] = h[i+1]
        d[i] = 6 * ((ys[i+2] - ys[i+1]) / h[i+1] - (ys[i+1] - ys[i]) / h[i])
    end
    for i in 2:n                      # Thomas algorithm
        w = a[i] / b[i-1]
        b[i] -= w * c[i-1]
        d[i] -= w * d[i-1]
    end
    M[n+1] = d[n] / b[n]
    for i in n-1:-1:1
        M[i+1] = (d[i] - c[i] * M[i+2]) / b[i]
    end
    M
end

"""Evaluate the natural cubic spline; zero outside the knot window (endpoint values are 0)."""
function spline_eval(xs, ys, M, x)
    T = promote_type(eltype(xs), eltype(ys), typeof(x))
    (x <= xs[1] || x >= xs[end]) && return zero(T)
    i = searchsortedlast(xs, x)
    i = clamp(i, 1, length(xs) - 1)
    h = xs[i+1] - xs[i]
    t1 = xs[i+1] - x; t2 = x - xs[i]
    M[i] * t1^3 / (6h) + M[i+1] * t2^3 / (6h) +
    (ys[i] - M[i] * h^2 / 6) * t1 / h + (ys[i+1] - M[i+1] * h^2 / 6) * t2 / h
end

"""Knots and spline coefficients of wall k's cut-out depth profile d(x) ≥ 0."""
function wall_spline(s::DesignSpec, p::AbstractVector{T}, k) where {T}
    K = s.ncp
    o = wall_offset(s, k)
    xa, xb = p[o+1], p[o+2]
    w = @view p[o+3:o+3+K]
    d = @view p[o+4+K:o+3+2K]
    gaps = exp.(w)
    t = cumsum(gaps) ./ sum(gaps)        # t[K+1] == 1
    λ = 0.3                              # blend with uniform knots: spacing ≥ λ·(xb−xa)/(K+1)
    t = (1 - λ) .* t .+ λ .* ((1:K+1) ./ (K + 1))
    xs = Vector{T}(undef, K + 2); ys = Vector{T}(undef, K + 2)
    xs[1] = xa; ys[1] = zero(T)
    for i in 1:K
        xs[i+1] = xa + (xb - xa) * t[i]; ys[i+1] = d[i]
    end
    xs[K+2] = xb; ys[K+2] = zero(T)
    M = natural_spline_coeffs(xs, ys)
    xs, ys, M
end

"""Obstacle radius r(θ) = R0 + Σ aₙ cos nθ + bₙ sin nθ, floored at rmin."""
function obstacle_radius(s::AbstractDesignSpec, p, θ)
    N = s.nharm
    r = p[3]
    for n in 1:N
        r += p[3+n] * cos(n * θ) + p[3+N+n] * sin(n * θ)
    end
    smoothfloor(r, s.rmin)
end

"""
    geom_density(s, p, xc, yc) -> χ_geom

Cell densities (1 = solid) of the parametrized geometry: union of the Fourier
obstacle and the two wall bands minus their spline cut-outs. ForwardDiff-safe in `p`.
"""
function geom_density(s::DesignSpec, p::AbstractVector{T}, xc, yc) where {T}
    hx, hy = hcell(s)
    ε = s.eps_cells * sqrt(hx * hy)
    dmax = s.margin - 2hy
    x0, y0 = p[1], p[2]
    top = wall_spline(s, p, 1)
    bot = wall_spline(s, p, 2)
    χ = Vector{T}(undef, length(xc))
    @inbounds for c in eachindex(xc)
        x, y = xc[c], yc[c]
        dx, dy = x - x0, y - y0
        ρ2 = dx * dx + dy * dy
        if ρ2 == 0                      # centre cell: solid, and atan/sqrt have NaN partials there
            χ[c] = one(T); continue
        end
        θ = atan(dy, dx)
        ρ = sqrt(ρ2)
        r = obstacle_radius(s, p, θ)
        Hobs = heaviside(r - ρ, ε)
        dtop = clamp(spline_eval(top..., x), zero(T), T(dmax))
        dbot = clamp(spline_eval(bot..., x), zero(T), T(dmax))
        Htop = heaviside(y - (s.W / 2 + dtop), ε)
        Hbot = heaviside(-y - (s.W / 2 + dbot), ε)
        χ[c] = 1 - (1 - Hobs) * (1 - Htop) * (1 - Hbot)
    end
    χ
end

"""Union of the geometry density and the (filtered) pixel density."""
total_density(χgeom, χpix) = 1 .- (1 .- χgeom) .* (1 .- χpix)

# Brinkman interpolation (Borrvall–Petersson), χ = solid fraction.
brinkman(χ, αmax, q) = αmax * q * χ / (1 - χ + q)
brinkman_prime(χ, αmax, q) = αmax * q * (1 + q) / (1 - χ + q)^2

"""Conic density filter as a sparse matrix on the (nx, ny) cell grid (rows sum to 1)."""
function density_filter(s::AbstractDesignSpec)
    nx, ny = s.n
    hx, hy = hcell(s)
    R = s.filter_cells * sqrt(hx * hy)
    R > 0 || return spdiagm(0 => ones(nx * ny))           # no filtering (identity)
    kx = ceil(Int, R / hx); ky = ceil(Int, R / hy)
    I = Int[]; J = Int[]; V = Float64[]
    idx(i, j) = i + (j - 1) * nx
    for j in 1:ny, i in 1:nx
        wsum = 0.0
        row = Tuple{Int,Float64}[]
        for dj in -ky:ky, di in -kx:kx
            ii, jj = i + di, j + dj
            (1 <= ii <= nx && 1 <= jj <= ny) || continue
            w = R - sqrt((di * hx)^2 + (dj * hy)^2)
            w > 0 || continue
            push!(row, (idx(ii, jj), w)); wsum += w
        end
        for (col, w) in row
            push!(I, idx(i, j)); push!(J, col); push!(V, w / wsum)
        end
    end
    sparse(I, J, V, nx * ny, nx * ny)
end

# ------------------------------------------------------------------ evaluation

struct DesignCache
    s::AbstractDesignSpec
    model
    Ω
    dΩ
    xc::Vector{Float64}
    yc::Vector{Float64}
    area::Vector{Float64}
    F::SparseMatrixCSC{Float64,Int}
    mask::BitVector
    I::Float64
    γ::Float64
end

function DesignCache(s::AbstractDesignSpec)
    model = channel_model(s)
    Ω = Triangulation(model)
    dΩ = Measure(Ω, 4)
    xc, yc = cell_centers(model)
    nx, ny = s.n
    hx, hy = hcell(s)
    # sanity: cell ordering is x-fastest and matches reshape(v, nx, ny)
    @assert abs(xc[2] - xc[1] - hx) < 1e-12 "cell ordering is not x-fastest"
    @assert abs(xc[1+nx] - xc[1]) < 1e-12 && abs(yc[1+nx] - yc[1] - hy) < 1e-12
    area = collect(Gridap.CellData.get_array(∫(1.0) * dΩ))
    F = density_filter(s)
    mask = BitVector((xc .>= s.design_x[1]) .& (xc .<= s.design_x[2]))
    # Re on the inlet width W: Re = u_mean·W/ν = (I/W)·W/ν = I/ν — the width cancels, so I = Re·ν for
    # every geometry. (Until 2026-10-22 this read I = Re·ν·W, which is right only for W = 1: the chamber
    # runs tagged "Re = 80" were at I/ν = 24.)
    I = s.Re * s.ν
    γ = s.ν / s.Da
    DesignCache(s, model, Ω, dΩ, xc, yc, area, F, mask, I, γ)
end

"""One current-biased solve with density χ; returns the solve result (retrying from zero if the warm start fails)."""
function solve_density(c::DesignCache, χ, source, drain, x0; ftol=1e-10)
    s = c.s
    α = CellField(brinkman.(χ, s.alpha_max, s.q), c.Ω)
    kw = (; I=c.I, γ=c.γ, source, drain, ν=s.ν, alpha=α, width=s.W, ftol)
    # Gridap raises on Newton non-convergence, so a failed warm start is caught and retried cold.
    r = try
        solve_incompressible(c.model; kw..., x0)
    catch err
        (err isa ErrorException && occursin("did not converge", err.msg)) || rethrow()
        nothing
    end
    if r === nothing || !(r.resnorm < 1e-7)
        println("  [solve_density] warm start failed ($source→$drain); retrying cold")   # make restarts visible
        r = try
            solve_incompressible(c.model; kw..., x0=nothing, iterations=60)
        catch err
            (err isa ErrorException && occursin("did not converge", err.msg)) || rethrow()
            nothing
        end
        if r === nothing || !(r.resnorm < 1e-7)
            # Continuation in current: cold Newton at full I can wander in a nearly symmetric wide chamber
            # (sudden-expansion pitchfork). Ramp I from a quarter to full, warm-chaining the solutions;
            # this selects the branch continuously connected to low current.
            println("  [solve_density] cold start failed ($source→$drain); continuation in I")
            x = nothing
            for f in (0.25, 0.5, 0.75, 1.0)
                r = solve_incompressible(c.model; kw..., I=f * c.I, x0=x, iterations=60)
                r.resnorm < 1e-7 || error("Newton did not converge at I fraction $f: residual $(r.resnorm)")
                x = r.xh
            end
        end
    end
    r
end

"""dΔp/dχ_c by the discrete adjoint: −∫_c α'(χ) ψ_u·u, with Kᵀψ = e_λ."""
function adjoint_sensitivity(c::DesignCache, χ, r; e=nothing)
    # `e`: gradient of a linear observable eᵀx w.r.t. the free DOFs (default: the multiplier = contact Δp)
    s = c.s
    K = Gridap.Algebra.jacobian(r.op, r.xh)
    x = get_free_dof_values(r.xh)
    @assert abs(x[end] - r.params.delta_p) < 1e-10 "multiplier is not the last free DOF"
    if e === nothing
        e = zeros(length(x)); e[end] = 1.0
    end
    # The Jacobian is badly conditioned (Brinkman contrast ⇒ UMFPACK pivot growth ~1e13 at
    # sharp interfaces); a single LU solve of Kᵀψ=e can carry O(1) residual and a wrong
    # gradient. Iteratively refine with the same factorization until the residual is tiny.
    Kt = sparse(transpose(K))
    Ft = lu(Kt)
    ψ = Ft \ e
    res = e - Kt * ψ
    for it in 1:40
        norm(res) < 1e-11 && break
        ψ += Ft \ res
        res = e - Kt * ψ
    end
    if !(norm(res) < 1e-9)
        # refinement stagnated (seen once, 2026-11-27, residual 5e-8): factorize K itself, which pivots
        # differently, and solve the transposed system with that factorization
        println("  [adjoint] refinement stagnated at $(norm(res)); retrying with lu(K)'")
        Fk = lu(sparse(K))
        ψ = Fk' \ e
        res = e - Kt * ψ
        for it in 1:40
            norm(res) < 1e-11 && break
            ψ += Fk' \ res
            res = e - Kt * ψ
        end
    end
    norm(res) < 1e-9 || error("adjoint solve did not refine: ‖Kᵀψ−e‖ = $(norm(res))")
    ψh = FEFunction(r.X, ψ)
    ψu = ψh[1]
    dα = CellField(brinkman_prime.(χ, s.alpha_max, s.q), c.Ω)
    -collect(Gridap.CellData.get_array(∫(dα * (ψu ⋅ r.uh)) * c.dΩ))
end

"""
    probe_vector(c, r, d) -> e

Linear observable for a four-terminal pressure drop: eᵀx = ⟨p⟩(source-side probe) − ⟨p⟩(drain-side probe),
each ⟨p⟩ an area average over the lead cross-section (|y| < W/2) in the two cell columns around a
distance `d` from the contact. The strips are fixed cells in the leads, so e does not depend on the design.
"""
function probe_vector(c::DesignCache, r, d; yl=(0.0, 0.0))
    # yl: (left, right) lead centerline offsets. The strips follow the leads cell by cell and are not
    # differentiated: pressure is uniform across a straight lead, so the average does not depend on which
    # lead cells are sampled.
    s = c.s
    hx, _ = hcell(s)
    xs, xd = r.params.source == "left" ? (d, s.L - d) : (s.L - d, d)
    strip(x) = (abs.(c.xc .- x) .< hx * (1 + 1e-9)) .& (abs.(c.yc .- (x < s.L / 2 ? yl[1] : yl[2])) .< s.W / 2)
    ms, md = strip(xs), strip(xd)
    w = ms .* (1 / sum(c.area[ms])) .- md .* (1 / sum(c.area[md]))
    wf = CellField(w, c.Ω)
    assemble_vector(((v, q, μ),) -> ∫(wf * q) * c.dΩ, r.Y)
end

cell_speed(c::DesignCache, uh) = sqrt.(max.(collect(Gridap.CellData.get_array(∫(uh ⋅ uh) * c.dΩ)) ./ c.area, 0.0))

"""
    evaluate_design(c, p, ρ; β, βv, warm) -> (; J, gp, gρ, info, fields)

Objective J = log Δp_fwd − log Δp_rev + β⟨χ_pix(1−χ_pix)⟩ + βv⟨χ_pix⟩ and its
gradient w.r.t. the shape vector `p` and the raw pixel field `ρ`.
`warm` is a 2-vector of previous solutions (or nothing) used to warm-start Newton.
"""
function evaluate_design(c::DesignCache, p, ρ; β=0.0, βv=0.0, warm=Any[nothing, nothing],
                         need_grad=true, ftol=1e-10, βR=0.0, dp_budget=Inf, gap=0.0, βg=0.0, probe=0.0)
    # probe: if > 0 the objective is the four-terminal ratio between lead cross-sections a distance `probe`
    # from each contact (see `probe_vector`); the forward-resistance budget stays on the contact Δp_fwd.
    # gap/βg: minimum obstacle–wall clearance, enforced by the quadratic penalty βg·gap_penalty (chamber only)
    s = c.s
    χgeom = geom_density(s, p, c.xc, c.yc)
    ρm = ρ .* c.mask
    ρf = c.F * ρm
    # filter → normalized tanh projection: exactly 0 at ρf=0 and 1 at ρf=1
    # (an un-normalized tanh leaves a baseline χpix(0)=H(−½)≈0.007, i.e. a uniform drag
    #  α≈3 ≫ γ over the whole fluid — this was the 30× spurious Δp of the first run)
    η = s.proj_eta
    Hlo, Hhi = heaviside(-0.5, η), heaviside(0.5, η)
    χpix = (heaviside.(ρf .- 0.5, η) .- Hlo) ./ (Hhi - Hlo)
    dχpix = (1 .- tanh.((ρf .- 0.5) ./ η) .^ 2) ./ (2η) ./ (Hhi - Hlo)
    χ = total_density(χgeom, χpix)
    Ad = sum(c.area[c.mask])

    rf = solve_density(c, χ, "left", "right", warm[1]; ftol)
    rr = solve_density(c, χ, "right", "left", warm[2]; ftol)
    warm[1] = rf.xh; warm[2] = rr.xh
    Δpf, Δpr = rf.params.delta_p, rr.params.delta_p
    (Δpf > 0 && Δpr > 0) || error("non-positive pressure drop: fwd=$Δpf rev=$Δpr")

    # binarity penalty on the FILTERED field ρf (pre-projection): a projected field is ≈0 for
    # ρf<0.5, so a penalty on it would never see a faint "haze" of 1-10% densities, which the
    # Brinkman interpolation nevertheless turns into a drag 10-100× γ.
    Pbin = sum(c.area .* ρf .* (1 .- ρf)) / Ad
    Pvol = sum(c.area .* χpix) / Ad
    # forward-resistance budget: quadratic hinge on log(Δp_fwd / dp_budget) (0 when Δp_fwd ≤ budget)
    hR = max(0.0, log(Δpf) - log(dp_budget))
    Pgap = gap > 0 ? gap_penalty(s, p, gap) : 0.0
    yl = Float64.(lead_offsets(s, p))
    ef = probe > 0 ? probe_vector(c, rf, probe; yl) : nothing
    er = probe > 0 ? probe_vector(c, rr, probe; yl) : nothing
    Δpfp = probe > 0 ? dot(ef, get_free_dof_values(rf.xh)) : Δpf     # objective drops
    Δprp = probe > 0 ? dot(er, get_free_dof_values(rr.xh)) : Δpr
    (Δpfp > 0 && Δprp > 0) || error("non-positive probe pressure drop: fwd=$Δpfp rev=$Δprp")
    J = log(Δpfp) - log(Δprp) + β * Pbin + βv * Pvol + βR * hR^2 + βg * Pgap

    gp = zeros(length(p)); gρ = zeros(length(ρ))
    if need_grad
        gf = adjoint_sensitivity(c, χ, rf; e=ef)
        gr = adjoint_sensitivity(c, χ, rr; e=er)
        gχ = gf ./ Δpfp .- gr ./ Δprp
        if βR * hR > 0                      # budget term acts on the contact Δp_fwd
            gfc = probe > 0 ? adjoint_sensitivity(c, χ, rf) : gf
            gχ = gχ .+ (2βR * hR) .* gfc ./ Δpf
        end
        gpixf = (1 .- χgeom) .* gχ .+ βv .* c.area ./ Ad
        gρ = transpose(c.F) * (gpixf .* dχpix .+ β .* c.area .* (1 .- 2ρf) ./ Ad)
        gρ[.!c.mask] .= 0.0
        wg = gχ .* (1 .- χpix)
        gp = ForwardDiff.gradient(pp -> dot(wg, geom_density(s, pp, c.xc, c.yc)), p)
        gap > 0 && (gp .+= βg .* ForwardDiff.gradient(pp -> gap_penalty(s, pp, gap), p))
    end
    clear = s isa ChamberSpec ? minimum(obstacle_clearance(s, p)) : NaN

    gray = sum(c.area .* (χ .* (1 .- χ) .> 0.09)) / sum(c.area)   # fraction of cells with 0.1<χ<0.9
    info = (; Δpf, Δpr, Di=Δpr / Δpf, Δpfp, Δprp, Dp=Δprp / Δpfp, Pbin, Pvol, gray, hR, Pgap, clear,
            resf=rf.resnorm, resr=rr.resnorm,
            massf=(rf.params.source_current, rf.params.drain_current),
            massr=(rr.params.source_current, rr.params.drain_current))
    fields = (; χ, χgeom, χpix, jf=cell_speed(c, rf.uh), jr=cell_speed(c, rr.uh))
    (; J, gp, gρ, info, fields)
end

# ------------------------------------------------------------------ plotting

"""Three-panel figure: density χ, |j| forward, |j| reverse (χ=0.5 contour overlaid)."""
function plot_design(c::DesignCache, fields, info; title="")
    s = c.s
    nx, ny = s.n
    xs = range(c.xc[1], c.xc[nx]; length=nx)
    ys = range(c.yc[1], c.yc[1+(ny-1)*nx]; length=ny)
    g(v) = reshape(v, nx, ny)
    χ = g(fields.χ)
    fig = Figure(size=(1000, 1150))
    Label(fig[0, 1:2], title, fontsize=16, tellwidth=false)
    ax1 = Axis(fig[1, 1], aspect=DataAspect(), title="density χ (1 = solid)")
    hm1 = heatmap!(ax1, xs, ys, χ; colormap=:grays, colorrange=(0, 1))
    Colorbar(fig[1, 2], hm1)
    jmax = max(maximum(fields.jf), maximum(fields.jr))
    for (row, (jv, lab, dp)) in enumerate(((fields.jf, "|j|  left→right", info.Δpf),
                                            (fields.jr, "|j|  right→left", info.Δpr)))
        ax = Axis(fig[row+1, 1], aspect=DataAspect(),
                  title="$lab   Δp = $(round(dp; sigdigits=5))")
        hm = heatmap!(ax, xs, ys, g(jv); colormap=:viridis, colorrange=(0, jmax))
        contour!(ax, xs, ys, χ; levels=[0.5], color=:white, linewidth=1.2)
        Colorbar(fig[row+1, 2], hm)
    end
    fig
end

# ------------------------------------------------------------------ Adam

mutable struct AdamState
    m::Vector{Float64}
    v::Vector{Float64}
    t::Int
    lr::Float64
    β1::Float64
    β2::Float64
    ϵ::Float64
end
AdamState(n, lr; β1=0.9, β2=0.999, ϵ=1e-8) = AdamState(zeros(n), zeros(n), 0, lr, β1, β2, ϵ)

function adam_step!(x, g, st::AdamState; scale=1.0)
    st.t += 1
    @. st.m = st.β1 * st.m + (1 - st.β1) * g
    @. st.v = st.β2 * st.v + (1 - st.β2) * g^2
    bc1 = 1 - st.β1^st.t; bc2 = 1 - st.β2^st.t
    @. x -= st.lr * scale * (st.m / bc1) / (sqrt(st.v / bc2) + st.ϵ)
    x
end

"""Per-parameter Adam step scale: Fourier coefficient n moves at 1/n of the base rate, so
mesh-scale harmonics cannot run to their bounds in a few steps."""
function shape_lr_scale(s::AbstractDesignSpec)
    sc = ones(nshape(s))
    for n in 1:s.nharm
        sc[3+n] = sc[3+s.nharm+n] = 1 / n
    end
    sc
end

"""
    adam_optimize!(c, p, ρ; iters, lr_p, lr_ρ, β, βv, pixels_from, outdir, plot_every, tag)

Projected Adam on (p, ρ). `β` may be a number or a function of the iteration
(continuation). Pixels are frozen (ρ gradient ignored) before iteration
`pixels_from`. Writes `history.csv`, per-iteration `state_####.jld2` and
`frame_####.png` to `outdir`. Returns the history matrix.
"""
function adam_optimize!(c::DesignCache, p, ρ; iters=100, lr_p=0.004, lr_ρ=0.05,
                        β=0.0, βv=0.0, pixels_from=1, outdir="out/design",
                        plot_every=1, tag="", start_iter=1, warm=Any[nothing, nothing],
                        harmonic_scaling=true, βR=0.0, dp_budget=Inf, adam_state=nothing,
                        coldstart=false, max_backtrack=4, gap=0.0, βg=0.0,
                        p_prev=nothing, ρ_prev=nothing, probe=0.0)
    # p_prev/ρ_prev: a design known to solve (e.g. the checkpoint's evaluated design on resume), so the
    # first iteration of a resumed batch can backtrack instead of aborting on a Newton failure.
    # dp_budget: positive = absolute; negative = multiple of the first iteration's Δp_fwd (resolved once,
    # persisted in the checkpoints and restored on resume via a positive value)
    s = c.s
    mkpath(outdir)
    lo, hi = shape_bounds(s)
    project_shape!(p, s, lo, hi)
    ρ .= clamp.(ρ, 0, 1)
    ap = AdamState(length(p), lr_p)
    aρ = AdamState(length(ρ), lr_ρ)
    if adam_state !== nothing            # carry Adam's moments across a resume (no restart jolt)
        ap.m .= adam_state.pm; ap.v .= adam_state.pv; ap.t = adam_state.t
        aρ.m .= adam_state.ρm; aρ.v .= adam_state.ρv
        aρ.t = hasproperty(adam_state, :ρt) ? adam_state.ρt : adam_state.t
    end
    lr_scale = harmonic_scaling ? shape_lr_scale(s) : 1.0
    βf = β isa Number ? (_ -> β) : β
    hist = Float64[]
    histfile = joinpath(outdir, "history.csv")
    isfile(histfile) || open(histfile, "w") do io
        println(io, "iter,J,dp_fwd,dp_rev,Di,Pbin,Pvol,gray,beta,gnorm_p,gnorm_rho,seconds,clear")
    end
    budget = dp_budget                      # negative ⇒ multiple of the first iteration's Δp_fwd
    p_prev = p_prev === nothing ? nothing : copy(p_prev)   # previous accepted design, for backtracking
    ρ_prev = ρ_prev === nothing ? nothing : copy(ρ_prev)
    for it in start_iter:start_iter+iters-1
        t0 = time()
        βi = βf(it)
        coldstart && (warm[1] = nothing; warm[2] = nothing)   # only accept cold-reproducible solutions
        # Evaluate; if Newton fails (no steady solution for this design), backtrack: halve the last
        # step toward the previous design and retry, up to `max_backtrack` times.
        ev = nothing
        for bt in 0:max_backtrack
            try
                ev = evaluate_design(c, p, ρ; β=βi, βv, warm, βR, dp_budget=(budget < 0 ? Inf : budget), gap, βg, probe)
                break
            catch err
                (bt < max_backtrack && p_prev !== nothing) || rethrow()
                println("[$tag it=$it] solve failed; backtracking step ($(bt+1)/$max_backtrack)")
                p .= p_prev .+ 0.5 .* (p .- p_prev); ρ .= ρ_prev .+ 0.5 .* (ρ .- ρ_prev)
                coldstart && (warm[1] = nothing; warm[2] = nothing)
            end
        end
        if budget < 0
            budget = -budget * ev.info.Δpf
            println("[$tag] dp_budget set to $(round(budget; sigdigits=4)) = $(-dp_budget) × initial Δp_fwd")
        end
        it < pixels_from && (ev.gρ .= 0.0)
        dt = time() - t0
        line = (it, ev.J, ev.info.Δpf, ev.info.Δpr, ev.info.Di, ev.info.Pbin, ev.info.Pvol,
                ev.info.gray, βi, norm(ev.gp), norm(ev.gρ), dt, ev.info.clear)
        open(histfile, "a") do io
            println(io, join(line, ","))
        end
        println("[$tag it=$it] J=$(round(ev.J; sigdigits=6))  Di=$(round(ev.info.Di; sigdigits=6))  " *
                "Δp=($(round(ev.info.Δpf; sigdigits=5)), $(round(ev.info.Δpr; sigdigits=5)))  Dprobe=$(round(ev.info.Dp; sigdigits=6))  " *
                "gray=$(round(ev.info.gray; sigdigits=3)) clear=$(round(ev.info.clear; digits=3)) β=$βi |gp|=$(round(norm(ev.gp); sigdigits=3)) " *
                "|gρ|=$(round(norm(ev.gρ); sigdigits=3)) res=($(round(ev.info.resf; sigdigits=2)),$(round(ev.info.resr; sigdigits=2))) $(round(dt; digits=1))s")
        flush(stdout)
        p_eval = copy(p); ρ_eval = copy(ρ)                 # the design this row's J/info belong to
        p_prev = copy(p); ρ_prev = copy(ρ)
        if plot_every > 0 && (it % plot_every == 0 || it == start_iter)
            fig = plot_design(c, ev.fields, ev.info;
                              title="$tag  iter $it   J=$(round(ev.J; sigdigits=5))   Di=Δp_rev/Δp_fwd=$(round(ev.info.Di; sigdigits=5))   Re=$(s.Re) Da=$(s.Da)")
            save(joinpath(outdir, @sprintf("frame_%04d.png", it)), fig)
        end
        append!(hist, collect(Float64, line))
        # step
        adam_step!(p, ev.gp, ap; scale=lr_scale)
        project_shape!(p, s, lo, hi)
        if it >= pixels_from
            adam_step!(ρ, ev.gρ, aρ)
            ρ .= clamp.(ρ, 0, 1)
            ρ[.!c.mask] .= 0.0
        end
        # checkpoint: `p`/`ρ` = evaluated design (matches J/info); `p_next`/`ρ_next`/`adam` = state to
        # resume from at iteration it+1 (post-step, moments after this step); `budget` = resolved budget
        jldsave(joinpath(outdir, @sprintf("state_%04d.jld2", it)); p=p_eval, ρ=ρ_eval, J=ev.J, info=ev.info, spec=s,
                p_next=copy(p), ρ_next=copy(ρ), budget=budget, gap=gap,
                adam=(; pm=copy(ap.m), pv=copy(ap.v), ρm=copy(aρ.m), ρv=copy(aρ.v), t=ap.t, ρt=aρ.t))
    end
    reshape(hist, 13, :)'
end
