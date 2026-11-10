"""
    ElectronHydro

Steady incompressible Navier–Stokes with a linear drag `-γ u`. We drive with a fixed
*current* injected at a `source` contact and extracted at a `drain` (so the pressure drop
`Δp` is an output), with no-slip walls. Remarkably two dimensionless numbers fully
determine the nondimensional flow (the viscosity `ν` is just a units choice for the FEM
solve, not a third physical parameter... see below...)

  - Reynolds number: `Re = u_char·L/ν`. Drive strength, inertia relative to viscous
  force.

  - Darcy number: `Da = ν·τ_mr/L0²`. This is more like a material property, ratio of the
  viscous force to the drag force, related to the Gurzhi length `l_G = sqrt(l_ee l_mr)`,
  which is a common length scale in the electron hydrodynamics literature. The point is
  `Da` doesn't change when we turn up the current.

Hydro limit is `Da → ∞`, Ohmic limit is `Da → 0`. `Re` is essentially the current (at
fixed viscosity, I guess?), so that's the one we will vary probably. To solve, we just
run:

    solve(geo_path; Re, Da, source, drain)
"""
module ElectronHydro

using Gridap
using GridapGmsh
using Gmsh: gmsh
using LineSearches: BackTracking
using GridapMakie
using CairoMakie
using LinearAlgebra: norm, dot, lu
using SparseArrays
using ForwardDiff
using DelimitedFiles
using JLD2
using Printf

export build_model, solve, solve_at, solve_incompressible, pressure_drop
export plot_current_magnitude, plot_streamlines
export channel_model, DesignSpec, ChamberSpec, DesignCache, default_shape, shape_bounds, geom_density, total_density, obstacle_clearance, gap_penalty,
       density_filter, evaluate_design, adam_optimize!, plot_design, cell_centers

include("Solver.jl")
include("Plotting.jl")
include("Design.jl")
include("Chamber.jl")

end
