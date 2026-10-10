# use Gridap.jl to solve the steady incompressible Navier-Stokes equation
# in 2D with a linear drag term -γ u. We drive with a fixed *current* injected
# at a source contact and extracted at a drain, so the pressure drop (the
# "voltage") is an output of the solve rather than something we iterate on.


# Meshing from a .geo file
# -----------------------------------------------------------------------------------------
# Use a Delaunay triangulation, should give reasonably good triangular meshes. Sorry, I
# know the older versions had quads!
"""
    build_model(geo_path; lc=0.02, msh_path=nothing, progress=false) -> GmshDiscreteModel

Mesh the `.geo` at `geo_path` and return a `GmshDiscreteModel`. The boundaries
should belong to named physical curve groups (e.g. `walls` plus a pair of
contacts) alongside one surface.
"""
function build_model(geo_path; lc=0.02, msh_path=nothing, progress=false)
    progress && print("meshing (lc=$lc) … ")
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(geo_path)
    gmsh.model.occ.synchronize() # we enter geometry in OpenCascade, so sync to gmsh
    for (dim, tag) in gmsh.model.getEntities(0)
        gmsh.model.mesh.setSize([(dim, tag)], lc)
    end
    tag_boundary_points!() # corner points need to be separately handled seemingly...
    gmsh.model.mesh.generate(2)
    gmsh.model.mesh.renumberNodes()
    gmsh.model.mesh.renumberElements()

    path = msh_path === nothing ? tempname() * ".msh" : msh_path
    gmsh.write(path)
    gmsh.finalize()
    # GmshDiscreteModel(path) forces General.Terminal=1; mute its read chatter.
    model = redirect_stdout(devnull) do
        GmshDiscreteModel(path)
    end
    progress && println("$(num_cells(model)) cells")
    model
end

# kinda ugly but we seem to have to manually tag the corner points of the
# boundary curves otherwise GridapGmsh doesn't know which points... if I'm not
# missing something we should probably try to fix it in GridapGmsh but this
# works for now...
function tag_boundary_points!()
    for (dim, ptag) in gmsh.model.getPhysicalGroups(1)
        name = gmsh.model.getPhysicalName(dim, ptag)
        points = Int32[]
        for ctag in gmsh.model.getEntitiesForPhysicalGroup(dim, ptag)
            for (d, t) in gmsh.model.getBoundary([(1, ctag)], false, false, false)
                push!(points, abs(t))
            end
        end
        gmsh.model.addPhysicalGroup(0, unique!(points), -1, name)
    end
end


# Observables we may care about
# -----------------------------------------------------------------------------------------

# Flux of the current density j = n0 u = u through a boundary curve.
function current_through(model, uh, tag; sign=1.0)
    Γ = BoundaryTriangulation(model, tags=tag)
    dΓ = Measure(Γ, 4)
    n = get_normal_vector(Γ)
    sign * sum(∫(uh ⋅ n) * dΓ)
end

# Length of a boundary curve, measured from the mesh (integral dΓ).
function boundary_length(model, tag)
    Γ = BoundaryTriangulation(model, tags=tag)
    dΓ = Measure(Γ, 2)
    sum(∫(1.0) * dΓ)
end

# measured pressure drop between two points, e.g. in the leads away from the contacts.
pressure_drop(ph, p_source, p_drain) = ph(p_source) - ph(p_drain)



# Solvers
# -----------------------------------------------------------------------------------------

"""
    solve(geo_path; Re, Da, source, drain, probe_source=nothing, probe_drain=nothing,
          L_re=1, ν=0.01, lc=0.02, progress=true) -> NamedTuple

The "main" entry point, mesh `geo_path` and run one current-biased solve.

A drive injects a fixed current at the `source` contact and extracts it at the `drain`
(both named physical-curve tags, e.g. `"right"`/`"left"`). The current follows from the
target Reynolds number `Re` and the mesh-measured drain width, `Re` is exact. `Da` is the
Darcy number, the material one: viscous force vs. drag, `Da = ν·τ_mr/L0²`, giving the
Brinkman drag rate `γ = ν/Da`. `L_re` is the Reynolds reference length and `ν` is a units
choice for the FEM solve (it doesn't change the nondimensional flow...

`probe_source`/`probe_drain` are optional `Point`s in the two leads, so that we can
measure the voltage a bit away from the boundaries. There might be a better way to do
this though. Reversing the drive (swap `source` and `drain`, and the probes with them)
gives the backward direction. Returns the solve result: `(; model, uh, ph, params, xh)`.
"""
function solve(geo_path; Re, Da, source, drain, probe_source=nothing, probe_drain=nothing,
               L_re=1, ν=0.01, lc=0.02, progress=true)
    model = build_model(geo_path; lc, progress)
    solve_at(model; Re, Da, source, drain, probe_source, probe_drain, L_re, ν)
end

"""
    solve_at(model; Re, Da, source, drain, probe_source=nothing, probe_drain=nothing,
             L_re=1, ν=0.01, x0=nothing) -> NamedTuple

One current-biased solve on an already-built `model`, at a target `(Re, Da)`.
This just lets us solve on the same mesh many times for different Reynolds
and Darcy numbers. This is useful cause we can "warm-start" the Newton iterations
of the nonlinear solve.
"""
function solve_at(model; Re, Da, source, drain, probe_source=nothing, probe_drain=nothing,
                  L_re=1, ν=0.01, x0=nothing)
    γ = ν / Da # Da = ν·τ_mr/L0², so the drag rate is γ = 1/τ_mr = ν/Da
    drain_width = boundary_length(model, drain)
    I = Re * ν * drain_width / L_re

    # hand to solve_incompressible to do the actual work
    solve_incompressible(model; I, γ, source, drain, probe_source, probe_drain,
                         L_re, ν, x0)
end

"""
    solve_incompressible(model; I, γ, source, drain, probe_source=nothing,
                         probe_drain=nothing, L_re=1, ν=0.01, x0=nothing) -> NamedTuple

Where the solve actually happens: fixed injected current `I` and Brinkman drag
rate `γ`, current-biased between the `source` and `drain` contacts.

The current is imposed as a flux constraint `∫_source u·n = −I` through a single
scalar Lagrange multiplier `λ` (a `ConstantFESpace` DOF). `λ` enters the momentum
balance exactly like a uniform pressure applied on the source face, so it *equals*
the source's mean pressure; with the drain left as a do-nothing outflow that pins
the pressure datum near zero, the contact-to-contact drop `Δp = λ` and the nominal
resistance `R_nominal = Δp/I` both fall out of the one Newton solve. Because `I`
was fixed from the target `Re`, the gauged `Re` comes back exact.
"""
function solve_incompressible(model; I, γ, source, drain, probe_source=nothing,
                              probe_drain=nothing, L_re=1, ν=0.01, x0=nothing,
                              alpha=nothing, walls="walls", ftol=1e-10, iterations=30,
                              width=nothing)
    # FEM spaces: Taylor–Hood (P2/P1) for velocity–pressure, so pressure is one
    # polynomial order below velocity, which seems to be a standard trick for
    # stability. No-slip on the walls; the source/drain faces are left free
    # (velocity "do nothing") so current can flow through them.
    order = 2
    reffe_u = ReferenceFE(lagrangian, VectorValue{2,Float64}, order)
    reffe_p = ReferenceFE(lagrangian, Float64, order - 1)
    V = TestFESpace(model, reffe_u; conformity=:H1, dirichlet_tags=[walls])
    U = TrialFESpace(V, [VectorValue(0.0, 0.0)])
    Q = TestFESpace(model, reffe_p; conformity=:H1)
    # one global scalar unknown lagrange multiplier (pressure)
    L = ConstantFESpace(model)

    P = TrialFESpace(Q)
    Λ = TrialFESpace(L)
    X = MultiFieldFESpace([U, P, Λ])
    Y = MultiFieldFESpace([V, Q, L])

    # double the integration order since they're quadratic in velocity
    Ω = Triangulation(model)
    dΩ = Measure(Ω, 2 * order)

    # Source face: where the multiplier applies its pressure and the flux
    # constraint is enforced. The constant load term needs its length.
    Γs = BoundaryTriangulation(model, tags=source)
    dΓs = Measure(Γs, 2 * order)
    ns = get_normal_vector(Γs)
    Ls = sum(∫(1.0) * dΓs)

    conv(u, ∇u) = (∇u') ⋅ u # convective term
    dconv(du, ∇du, u, ∇u) = conv(u, ∇du) + conv(du, ∇u) # its linearization

    # Nonlinear residual and its Jacobian for the Newton solver. Beyond the usual
    # Navier–Stokes + drag terms on Ω, the multiplier λ contributes a uniform
    # pressure on the source face (`∫ λ (v·n)`), and its own equation enforces the
    # flux constraint `∫_source u·n = −I`, written as `∫ μ (u·n) + ∫ μ (I/Ls) = 0`
    # (the second integral evaluates to μ·I since λ,μ are constant over the face).
    # Optional spatially varying Brinkman drag `alpha(x)·u` (design/topology
    # optimization: a cell-wise density projected to a drag). `alpha === nothing`
    # reproduces the plain channel solve exactly.
    drag = alpha === nothing ? γ : (alpha + γ)
    res((u, p, λ), (v, q, μ)) =
        ∫(ν * ∇(v) ⊙ ∇(u) - (∇ ⋅ v) * p + q * (∇ ⋅ u) +
          drag * (v ⋅ u) + v ⊙ conv(u, ∇(u))) * dΩ +
        ∫(λ * (v ⋅ ns)) * dΓs +
        ∫(μ * (u ⋅ ns) + μ * (I / Ls)) * dΓs
    jac((u, p, λ), (du, dp, dλ), (v, q, μ)) =
        ∫(ν * ∇(v) ⊙ ∇(du) - (∇ ⋅ v) * dp + q * (∇ ⋅ du) +
          drag * (v ⋅ du) + v ⊙ dconv(du, ∇(du), u, ∇(u))) * dΩ +
        ∫(dλ * (v ⋅ ns)) * dΓs +
        ∫(μ * (du ⋅ ns)) * dΓs

    op = FEOperator(res, jac, X, Y)

    # Newton with a backtracking line search; trace kept silent.
    nls = NLSolver(show_trace=false, method=:newton, linesearch=BackTracking(),
                   ftol=ftol, iterations=iterations)
    solver = FESolver(nls)

    xh0 = x0 === nothing ? zero(X) : FEFunction(X, get_free_dof_values(x0))
    xh, = solve!(xh0, solver, op)
    uh, ph, λh = xh

    # The multiplier is the source's mean pressure; with the drain datum ≈ 0 it is
    # the contact-to-contact pressure drop directly.
    delta_p = first(get_free_dof_values(λh))

    # source/drain throughputs should match by mass conservation (both reported
    # positive = the injected current); return both so the balance is checkable.
    source_current = current_through(model, uh, source; sign=-1.0)
    drain_current = current_through(model, uh, drain; sign=1.0)

    # Diagnostic Reynolds number of the converged field: invert
    # drift_velocity = Re·ν/L_re with the drain-gauged mean speed. Since I was set
    # from the target Re, this comes back exact.
    # `width` overrides the mesh-measured face length (e.g. when the face includes solid margins)
    drain_width = width === nothing ? boundary_length(model, drain) : width
    u_char = drain_current / drain_width
    Re = u_char * L_re / ν
    Da = ν / γ

    R_nominal = delta_p / I

    # Measured (4-terminal) resistance, when probe points are supplied.
    dp_measured = (probe_source === nothing || probe_drain === nothing) ? NaN :
                  pressure_drop(ph, probe_source, probe_drain)
    R_measured = dp_measured / I

    params_out = (; I, delta_p, Re, Da, source, drain,
                  source_current, drain_current, drain_width,
                  R_nominal, R_measured, dp_measured)

    # `op`, `X`, `dΩ` are returned so an adjoint solve can reuse the exact
    # discrete operator (see src/Design.jl); `resnorm` is the converged residual.
    resnorm = norm(Gridap.Algebra.residual(op, xh))
    (; model, uh, ph, params=params_out, xh, op, X, Y, dΩ, resnorm)
end
