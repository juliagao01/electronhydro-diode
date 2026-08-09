# Figures for a converged solve: |j| on the triangulation, streamlines on a
# Cartesian resampling.

"""
    plot_current_magnitude(model, uh; colormap=:viridis) -> Figure

Draw the current magnitude |j| = |u| directly on the triangulation.
"""
function plot_current_magnitude(model, uh; colormap=:viridis)
    Ω = Triangulation(model)
    jmag = sqrt ∘ (uh ⋅ uh)

    fig = Figure()
    ax = Axis(fig[1, 1], aspect=DataAspect(), title="|j|")
    p = plot!(ax, Ω, jmag; colormap)
    Colorbar(fig[1, 2], p)
    fig
end

"""
    plot_streamlines(model, uh; n=(160, 160), density=2.4, arrow_size=6,
                     linewidth=0.8) -> Figure

Streamlines of the converged velocity field `uh`, sampled on an `n[1]×n[2]`
Cartesian grid spanning the mesh bounding box and masked outside the domain...
cause we need cartesian sampling to plot streamlines
"""
function plot_streamlines(model, uh; n=(160, 160), density=2.4, arrow_size=6, linewidth=0.8)

    # create cartesian grid
    node_coords = Gridap.Geometry.get_node_coordinates(model)
    xmin, xmax = extrema(p[1] for p in node_coords)
    ymin, ymax = extrema(p[2] for p in node_coords)
    xs = range(xmin, xmax; length=n[1])
    ys = range(ymin, ymax; length=n[2])

    # interpolate
    interp = Gridap.CellData.Interpolable(uh)
    cache = Gridap.Arrays.return_cache(interp, Gridap.Point(xs[1], ys[1]))
    U = fill(NaN, n[1], n[2])
    V = fill(NaN, n[1], n[2])
    for (i, x) in enumerate(xs), (j, y) in enumerate(ys)
        try
            v = Gridap.Arrays.evaluate!(cache, interp, Gridap.Point(x, y))
            U[i, j] = v[1]
            V[i, j] = v[2]
        catch err
            err isa AssertionError || rethrow()
        end
    end

    velocity(p) = begin
        i = clamp(searchsortedfirst(xs, p[1]), 1, n[1])
        j = clamp(searchsortedfirst(ys, p[2]), 1, n[2])
        Point2f(U[i, j], V[i, j])
    end

    # plot
    fig = Figure()
    ax = Axis(fig[1, 1]; aspect=DataAspect(), title="Streamlines", xlabel="x", ylabel="y")
    streamplot!(ax, velocity, xmin .. xmax, ymin .. ymax;
                density, arrow_size, linewidth)
    fig
end
