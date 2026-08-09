# ElectronHydro

Steady incompressible Navier–Stokes in 2D with a drag $\gamma \mathbf{u}$, solved with a finite-element package, `Gridap.jl`, on a gmsh `.geo` with named boundaries (`walls` plus two contacts). We inject a fixed current at a `source` contact and extract it at a `drain`, and read out the pressure drop, which plays the role of a Voltage.  With appropriate nondimensionalizations, we have two inputs: the Reynolds number `Re` (sets how much current, essentially) and the Darcy number `Da` (property of the material,  $\texttt{Da} = \nu / \gamma$). The highest we should go is around `Re = 100`...

To set it up, run this:

    julia --project -e 'using Pkg; Pkg.instantiate()'

Then a quick solve would be:

```julia
using ElectronHydro
result = solve("assets/tesla_valve.geo"; Re=100, Da=1, source="right", drain="left")
plot_streamlines(result.model, result.uh)
```
There's also a full example in `scripts/run.jl` (probe-based resistance + figures). More details are in docstrings at `?solve`.
