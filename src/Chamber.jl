# Geometry v2: a wide chamber fed by narrow inlet/outlet leads, with ALL chamber walls free.
#
#   ┌──────── upper B-spline wall ────────┐
#  ═╡ inlet lead      (obstacle)   outlet ╞═        flow left → right
#   └──────── lower B-spline wall ────────┘
#
# The fluid region is the closed polygon: upper wall (inlet lip → outlet lip, over the top),
# the outlet lead, the lower wall reversed, the inlet lead. Cells get the smoothed Heaviside
# of their signed distance to that polygon; the Fourier obstacle is unioned in. The leads
# outside the chamber are fixed solid except their openings. Everything else (cache,
# adjoint, Adam, plotting) is the v1 machinery via AbstractDesignSpec dispatch.

Base.@kwdef struct ChamberSpec <: AbstractDesignSpec
    L::Float64 = 4.0              # box length; contacts are the left/right faces
    Hbox::Float64 = 2.0           # box height
    W::Float64 = 0.3              # LEAD width; Re = I/ν is the Reynolds number on this width
    xa::Float64 = 1.0             # chamber nominal x-range [xa, xb]; leads are x<xa and x>xb
    xb::Float64 = 3.0
    Hc::Float64 = 1.4             # nominal chamber height (initial wall position ±Hc/2)
    n::Tuple{Int,Int} = (160, 80)
    nharm::Int = 8
    ncp::Int = 10                 # free control points per wall curve
    nsamp::Int = 240              # polyline samples per wall curve for the signed distance
    Re::Float64 = 80.0            # Re = u_lead·W/ν = I/ν
    Da::Float64 = 1.0
    ν::Float64 = 0.01
    alpha_max::Float64 = 5e3
    q::Float64 = 0.1
    eps_cells::Float64 = 0.5
    filter_cells::Float64 = 2.0
    proj_eta::Float64 = 0.2
    design_x::Tuple{Float64,Float64} = (1.0, 3.0)   # pixel region (chamber), used only if pixels are on
    rmin::Float64 = 0.03
end

Htot(s::ChamberSpec) = s.Hbox
"""If true the shape vector carries two extra trailing parameters: the vertical offsets of the inlet (left)
and outlet (right) lead centerlines (set by optimize.jl `leadshift=1`). Shape vectors without them are
still accepted everywhere and mean zero offsets, so every earlier state loads unchanged."""
const LEADSHIFT = Ref(false)
const LEADSHIFT_MAX = Ref(0.5)                                   # bound on |offset|
"""If set to (inlet, outlet), the lead offsets are held at these values (bounds lo = hi). Use whole
multiples of the cell height: a lead lying between grid lines has a slightly different effective width
in the Brinkman discretization, which changes D by about 1% with a period of one cell (2026-11-27), so
continuous optimization of the offsets chases a mesh artifact."""
const LEADFIX = Ref{Union{Nothing,Tuple{Float64,Float64}}}(nothing)
"""With LEADFIX: keep the wall control points outside the straight duct joining the two leads (optimize.jl `ductbound=1`)."""
const DUCTBOUND = Ref(false)
nbase(s::ChamberSpec) = 3 + 2s.nharm + 4s.ncp
nshape(s::ChamberSpec) = nbase(s) + (LEADSHIFT[] ? 2 : 0)
"""(inlet, outlet) lead centerline offsets carried by `p` (zeros if `p` has no lead parameters)."""
lead_offsets(s::ChamberSpec, p) = length(p) == nbase(s) + 2 ? (p[end-1], p[end]) : (zero(eltype(p)), zero(eltype(p)))
lead_offsets(s::AbstractDesignSpec, p) = (zero(eltype(p)), zero(eltype(p)))
wall_offset(s::ChamberSpec, k) = 3 + 2s.nharm + (k - 1) * 2s.ncp     # k=1 upper, k=2 lower
# layout: 1 x0, 2 y0, 3 R0, aₙ, bₙ, then upper wall (x₁,y₁,…,x_ncp,y_ncp), then lower wall.

"""Starting shape: rectangular chamber walls, obstacle a slightly offset circle."""
function default_shape(s::ChamberSpec; R0=0.25, dx0=0.15, dy0=0.05)
    p = zeros(nshape(s))
    p[1] = 0.5 * (s.xa + s.xb) + dx0; p[2] = dy0; p[3] = R0
    for k in 1:2
        sgn = k == 1 ? 1.0 : -1.0
        pts = rect_path(s.xa, s.xb, s.W / 2, s.Hc / 2, s.ncp)    # interior control points of the path
        o = wall_offset(s, k)
        for i in 1:s.ncp
            p[o+2i-1] = pts[i][1]; p[o+2i] = sgn * pts[i][2]
        end
    end
    p
end

"""`m` points spread along the path (xa,w2)→(xa,h2)→(xb,h2)→(xb,w2), excluding the two endpoints."""
function rect_path(xa, xb, w2, h2, m)
    len = 2(h2 - w2) + (xb - xa)
    pts = NTuple{2,Float64}[]
    for i in 1:m
        t = len * i / (m + 1)
        if t < h2 - w2
            push!(pts, (xa, w2 + t))
        elseif t < h2 - w2 + (xb - xa)
            push!(pts, (xa + (t - (h2 - w2)), h2))
        else
            push!(pts, (xb, h2 - (t - (h2 - w2) - (xb - xa))))
        end
    end
    pts
end

"""How far (in x) wall control points may sit past the lead junctions. 0.2 reproduces every run up to
2026-11-10; 0 forbids overhang, so the walls meet the lips smoothly (set by optimize.jl `overhang=`)."""
const OVERHANG = Ref(0.2)

function shape_bounds(s::ChamberSpec)
    hx, hy = hcell(s)
    lo = fill(-Inf, nshape(s)); hi = fill(Inf, nshape(s))
    lo[1], hi[1] = s.xa + 0.3, s.xb - 0.3
    lo[2], hi[2] = -0.3s.Hc, 0.3s.Hc
    lo[3], hi[3] = 0.08, 0.5
    for n in 1:s.nharm
        hi[3+n] = hi[3+s.nharm+n] = 0.12 / n
        lo[3+n] = lo[3+s.nharm+n] = -0.12 / n
    end
    if LEADSHIFT[]
        lo[end-1], hi[end-1] = -LEADSHIFT_MAX[], LEADSHIFT_MAX[]
        lo[end], hi[end] = -LEADSHIFT_MAX[], LEADSHIFT_MAX[]
        if LEADFIX[] !== nothing
            lo[end-1] = hi[end-1] = LEADFIX[][1]; lo[end] = hi[end] = LEADFIX[][2]
        end
    end
    for k in 1:2
        o = wall_offset(s, k)
        for i in 1:s.ncp
            lo[o+2i-1], hi[o+2i-1] = s.xa - OVERHANG[], s.xb + OVERHANG[]   # x: may overhang the lead junctions
            if k == 1
                lo[o+2i], hi[o+2i] = s.W / 2 + 0.05, s.Hbox / 2 - 2hy   # upper wall stays above the lead lip
            else
                lo[o+2i], hi[o+2i] = -s.Hbox / 2 + 2hy, -s.W / 2 - 0.05
            end
        end
    end
    if DUCTBOUND[] && LEADFIX[] !== nothing
        # With shifted leads the fixed bounds above would let a wall cut into the straight duct joining the two
        # leads and form a throat narrower than the lead. Keep wall control point i outside that duct: its y-bound
        # is taken on the line between the lead lips, at the point's nominal x (evenly spaced along the chamber).
        ya, yb = LEADFIX[]
        for i in 1:s.ncp
            yc = ya + (yb - ya) * (i - 0.5) / s.ncp
            o1 = wall_offset(s, 1); o2 = wall_offset(s, 2)
            lo[o1+2i] = max(lo[o1+2i], yc + s.W / 2 + 0.05)
            hi[o2+2i] = min(hi[o2+2i], yc - s.W / 2 - 0.05)
        end
    end
    lo, hi
end

"""Box-clamp, then enforce x_{i+1} ≥ x_i + δ along each wall: L2 isotonic projection (pool-adjacent-
violators on x_i − iδ) followed by forward/backward passes that restore the box bounds without breaking
the ordering (feasible since hi−lo ≫ ncp·δ; idempotent). Prevents zero-thickness folds between control
points; note the pinned lips are not part of the ordering."""
function project_shape!(p, s::ChamberSpec, lo, hi)
    p .= clamp.(p, lo, hi)
    hx, _ = hcell(s)
    δ = 2hx
    for k in 1:2
        o = wall_offset(s, k)
        n = s.ncp
        ix(i) = o + 2i - 1
        z = [p[ix(i)] - i * δ for i in 1:n]
        vals = Float64[]; wts = Int[]
        for v in z
            push!(vals, v); push!(wts, 1)
            while length(vals) > 1 && vals[end-1] > vals[end]
                m = (vals[end-1] * wts[end-1] + vals[end] * wts[end]) / (wts[end-1] + wts[end])
                w = wts[end-1] + wts[end]
                pop!(vals); pop!(wts); vals[end] = m; wts[end] = w
            end
        end
        i = 1
        for (v, w) in zip(vals, wts)
            for _ in 1:w
                p[ix(i)] = v + i * δ; i += 1
            end
        end
        p[ix(1)] = max(p[ix(1)], lo[ix(1)])
        for i in 2:n
            p[ix(i)] = max(p[ix(i)], p[ix(i-1)] + δ, lo[ix(i)])
        end
        p[ix(n)] = min(p[ix(n)], hi[ix(n)])
        for i in n-1:-1:1
            p[ix(i)] = min(p[ix(i)], p[ix(i+1)] - δ, hi[ix(i)])
        end
    end
    p
end

# ---------------------------------------------------------------- B-spline

"""Clamped uniform cubic B-spline through control points `Q` (vector of 2-tuples), sampled at `m` params."""
function bspline_sample(Q::AbstractVector, m::Int)
    K = length(Q)
    T = promote_type(typeof(Q[1][1]), typeof(Q[1][2]))
    deg = 3
    nk = K + deg + 1
    knots = zeros(Float64, nk)
    for i in 1:nk
        knots[i] = clamp((i - deg - 1) / (K - deg), 0.0, 1.0)
    end
    out = Vector{NTuple{2,T}}(undef, m)
    N = zeros(T, K)
    for j in 1:m
        t = (j - 1) / (m - 1)
        # Cox–de Boor
        fill!(N, zero(T))
        span = deg + 1
        while span < K && knots[span+1] <= t
            span += 1
        end
        N[span] = one(T)
        for d in 1:deg
            for i in span-d:span
                a = knots[i+d] - knots[i]; b = knots[i+d+1] - knots[i+1]
                left = a > 0 ? (t - knots[i]) / a * N[i] : zero(T)
                right = b > 0 ? (knots[i+d+1] - t) / b * (i + 1 <= K ? N[i+1] : zero(T)) : zero(T)
                N[i] = left + right
            end
        end
        x = zero(T); y = zero(T)
        for i in 1:K
            x += N[i] * Q[i][1]; y += N[i] * Q[i][2]
        end
        out[j] = (x, y)
    end
    out
end

"""The closed fluid polygon of the chamber + leads, as a vector of 2-tuples (counter-clockwise)."""
function fluid_polygon(s::ChamberSpec, p::AbstractVector{T}) where {T}
    w2 = s.W / 2
    ya, yb = lead_offsets(s, p)
    ctrl(k) = begin
        o = wall_offset(s, k)
        sgn = k == 1 ? 1.0 : -1.0
        Q = NTuple{2,T}[(T(s.xa), ya + T(sgn * w2))]
        for i in 1:s.ncp
            push!(Q, (p[o+2i-1], p[o+2i]))
        end
        push!(Q, (T(s.xb), yb + T(sgn * w2)))
        Q
    end
    upper = bspline_sample(ctrl(1), s.nsamp)        # inlet lip → outlet lip, over the top
    lower = bspline_sample(ctrl(2), s.nsamp)        # inlet lip → outlet lip, under the bottom
    poly = NTuple{2,T}[]
    append!(poly, reverse(upper))                     # outlet upper lip → ... → inlet upper lip (CCW)
    push!(poly, (T(0.0), ya + T(w2))); push!(poly, (T(0.0), ya - T(w2)))   # inlet lead
    append!(poly, lower)                              # inlet lower lip → ... → outlet lower lip
    push!(poly, (T(s.L), yb - T(w2))); push!(poly, (T(s.L), yb + T(w2)))  # outlet lead
    poly
end

seg_dist2(a, b, x, y) = begin
    ex, ey = b[1] - a[1], b[2] - a[2]
    l2 = ex * ex + ey * ey
    t = l2 > 0 ? clamp(((x - a[1]) * ex + (y - a[2]) * ey) / l2, zero(l2), one(l2)) : zero(l2)
    px, py = a[1] + t * ex - x, a[2] + t * ey - y
    px * px + py * py
end

"""Nearest polygon segment index and even-odd inside flag, in plain Float64 (p-independent selection)."""
function nearest_segment(polyv, x, y)
    n = length(polyv)
    d2 = Inf; k = 1
    inside = false
    @inbounds for i in 1:n
        a = polyv[i]; b = polyv[i == n ? 1 : i + 1]
        dd = seg_dist2(a, b, x, y)
        dd < d2 && (d2 = dd; k = i)
        if (a[2] > y) != (b[2] > y)
            xint = a[1] + (y - a[2]) / (b[2] - a[2]) * (b[1] - a[1])
            x < xint && (inside = !inside)
        end
    end
    k, inside
end

"""Signed distance of (x,y) to the closed polygon (positive inside). The nearest segment and the
parity are chosen in Float64 (`polyv` = values of `poly`); only the distance to that one segment is
evaluated in the (possibly Dual) type — exact, since d(min) = d(argmin branch)."""
function signed_distance(poly, polyv, x, y)
    n = length(poly)
    k, inside = nearest_segment(polyv, x, y)
    d2 = seg_dist2(poly[k], poly[k == n ? 1 : k + 1], x, y)
    d = sqrt(d2 + 1e-30)
    inside ? d : -d
end

"""
    obstacle_clearance(s, p; nθ) -> Vector

Signed distance from nθ points on the obstacle boundary to the wall polygon (positive = inside the
fluid). Its minimum is the clearance between obstacle and walls. Differentiable in p (ForwardDiff).
"""
function obstacle_clearance(s::ChamberSpec, p::AbstractVector{T}; nθ=72) where {T}
    poly = fluid_polygon(s, p)
    polyv = [(ForwardDiff.value(q[1]), ForwardDiff.value(q[2])) for q in poly]
    x0, y0 = p[1], p[2]
    ds = Vector{T}(undef, nθ)
    for (i, θ) in enumerate(range(0, 2π; length=nθ + 1)[1:nθ])
        r = obstacle_radius(s, p, θ)
        ds[i] = signed_distance(poly, polyv, x0 + r * cos(θ), y0 + r * sin(θ))
    end
    ds
end

"""Mean squared violation of a minimum obstacle–wall clearance `gap`: Σ max(0, gap − d)² / nθ."""
gap_penalty(s::ChamberSpec, p, gap; nθ=72) = sum(d -> max(zero(d), gap - d)^2, obstacle_clearance(s, p; nθ)) / nθ
gap_penalty(s::AbstractDesignSpec, p, gap; nθ=72) = zero(eltype(p))

function geom_density(s::ChamberSpec, p::AbstractVector{T}, xc, yc) where {T}
    hx, hy = hcell(s)
    ε = s.eps_cells * sqrt(hx * hy)
    poly = fluid_polygon(s, p)
    polyv = [(ForwardDiff.value(q[1]), ForwardDiff.value(q[2])) for q in poly]
    x0, y0 = p[1], p[2]
    w2 = s.W / 2
    ya, yb = ForwardDiff.value.(lead_offsets(s, p))
    χ = Vector{T}(undef, length(xc))
    @inbounds for c in eachindex(xc)
        x, y = xc[c], yc[c]
        # fixed lead bands: solid outside the opening, outside the chamber x-range (with a little slack)
        if (x < s.xa - 0.25 && abs(y - ya) > w2 + 4ε) || (x > s.xb + 0.25 && abs(y - yb) > w2 + 4ε)
            χ[c] = one(T); continue
        end
        d = signed_distance(poly, polyv, x, y)
        Hwall = heaviside(-d, ε)                      # solid outside the fluid polygon
        dx, dy = x - x0, y - y0
        ρ2 = dx * dx + dy * dy
        Hobs = ρ2 == 0 ? one(T) : heaviside(obstacle_radius(s, p, atan(dy, dx)) - sqrt(ρ2), ε)
        χ[c] = 1 - (1 - Hwall) * (1 - Hobs)
    end
    χ
end
