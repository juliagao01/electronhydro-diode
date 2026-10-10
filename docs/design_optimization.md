# Shape + topology optimization of a channel diode (ElectronHydro)

*2026-10-07.* Adjoint-based optimization of a rectifying (diode-like) channel device on the
ElectronHydro solver (steady incompressible Navier–Stokes + linear drag γu, current-biased).

## Model

- Fixed Cartesian pixel grid on `[0,L]×[−(W/2+m), W/2+m]`, `L=4, W=1, m=0.25`, 160×60 cells
  (h = 0.025). Left/right faces are the contacts, outer top/bottom are no-slip.
- Solid is a per-cell density χ∈[0,1] realised as a Brinkman drag `α(χ)u`,
  Borrvall–Petersson interpolation `α = α_max q χ/(1−χ+q)`, `α_max=5·10³, q=0.1`.
- Geometry → density: a Fourier obstacle `r(θ)=R0+Σ aₙcos nθ+bₙsin nθ` at `(x0,y0)` (N=12),
  two natural-cubic-spline bites carved into the top and bottom walls (window `[xa,xb]`,
  5 control points each: ordered gap logits + depths ≥ 0), smoothed Heaviside (ε = 0.5 cell),
  union; plus a free pixel field (conic filter, 2 cells → normalized tanh projection) unioned in.
  53 shape parameters + 4800 design pixels.
- Objective (minimized): `J = log Δp_fwd − log Δp_rev` at the same |I| in both directions
  (so diodicity `Di = Δp_rev/Δp_fwd` is maximized), plus
  `β⟨ρ_f(1−ρ_f)⟩` (binarity, on the filtered pixel field, ramped 0.3→4),
  `β_v⟨χ_pix⟩` (volume, 0.05) and a forward-resistance budget
  `β_R max(0, log Δp_fwd/Δp_budget)²` (β_R = 2, budget 3.5).
- Gradient: exact discrete adjoint of the Gridap Newton system, `Kᵀψ = e_λ`,
  `dΔp/dχ_c = −∫_c α'(χ) ψ_u·u`, with iterative refinement of the adjoint solve (the Jacobian's
  Brinkman contrast makes a single sparse-LU solve inaccurate). Chain rule through the projection:
  ForwardDiff for the shape parameters, analytic + filter transpose for the pixels.
- Optimizer: projected Adam (`lr_p = 0.004`, per-harmonic scaling 1/n; `lr_ρ = 0.03`).

## Verification (`scripts/design/check_grad.jl`, `check_grad_scan.jl`, `check_adjoint_solve.jl`)

- Stokes-limit reciprocity: `Di − 1 = 2.6·10⁻⁸` at Re = 0.02 (Onsager, exact in the discrete model).
- Mass balance source/drain to 10⁻¹³.
- Adjoint vs central finite differences: ≤ 10⁻⁵ relative on every shape parameter and pixel
  tested (one exception: the cut-out window edge `xa`, 7 %, a non-smooth kink of the
  parametrization, right sign).
- Reference: an empty true-no-slip channel gives Δp = 0.264 (Poiseuille + drag estimate 0.260).

## Runs (Re = 80, Da = 1, ν = 0.01)

| run | what | result |
|---|---|---|
| `out/re80` | unconstrained log-ratio | Di 1.003 → 1.226 in 15 steps, but Δp_fwd 2.3 → 12 and rising: the ratio objective rewards throttling without bound. Stopped. |
| `out/re80b` | shape only, Δp_fwd budget 3.5 | converged to Di ≈ 1.163 at Δp_fwd ≈ 3.5 (34 steps). |
| `out/re80c` | + pixels from that shape | Di 1.163 → 1.512 in 60 steps, → 1.570 (state 75) → 1.602 (state 90) → **1.653** (state 143, converged: < 4·10⁻⁴ per step). |

Final design (`out/re80c/frame_0143.png`): two solid inlet guide vanes angled off the walls, two
small islands behind them, the central obstacle, wide double-lobed cavities in both walls.
Forward flow is funnelled smoothly through the two gaps; reverse flow is broken into recirculation.

### Honesty checks (`scripts/design/verify_final.jl`)

| check (state 143, converged) | Δp_fwd | Δp_rev | Di |
|---|---|---|---|
| as optimized (filtered + projected pixels) | 3.610 | 5.968 | 1.653 |
| pixels snapped to binary, same mesh | 3.286 | 5.037 | **1.533** |
| binary, 1.25× finer mesh (200×75) | 3.109 | 4.864 | 1.565 |

History of the same three numbers: state 60 → 1.512 / 1.397 / 1.409; 75 → 1.570 / 1.497 / 1.516;
90 → 1.602 / 1.526 / 1.536; 143 → 1.653 / 1.533 / 1.565. Convergence: the objective improved by
< 4·10⁻⁴ per iteration over the last five (stopping rule of `scripts/design/run_to_convergence.sh`);
the binary Di gained only 0.007 over the last 53 iterations while the optimized Di gained 0.05, i.e.
the late gains are mostly gray-cell exploitation that a sharper projection continuation would
remove. Binary device mesh change 2 % (coarse → 1.25× finer, in the direction of *higher* Di).
Re sweep of the binary device (160×60):

| Re | 5 | 20 | 40 | 60 | 80 | 100 |
|---|---|---|---|---|---|---|
| Di | 1.0005 | 1.026 | 1.140 | 1.324 | 1.533 | 1.706 |

## Lessons

- An un-normalized tanh projection leaves `χ_pix(0) ≈ 0.007`, i.e. a uniform drag ≈ 300γ: Δp was
  30× too high before this was fixed. Always compare against the Dirichlet reference channel.
- Heaviside smearing ε = 1 cell overshoots wall dissipation by ≈ 35 %; ε ≈ 0.4–0.5 matches.
  `q = 0.01` makes the walls leak.
- A binarity penalty on the *projected* field cannot see a faint haze of 1–10 % densities;
  apply it to the filtered field.
- Adam's first pixel step lifts every pixel by `lr_ρ`; the budget hinge pulls it back.

## How to run

```bash
julia --project scripts/design/check_grad.jl                     # verify first
julia --project scripts/design/optimize.jl mytag nx=160 ny=60 Re=80 iters=90 pixels_from=35 \
      beta0=0.2 beta1=3.0 betav=0.05 betaR=2.0 dp_budget=3.5
julia --project scripts/design/verify_final.jl out/mytag/state_0090.jld2
```

## Open threads

- Converged at state 143 under the stopping rule; the 0.12 optimized-vs-binary gap is the next
  target: continue with a projection continuation (`proj_eta` 0.2 → 0.05) so gray cells stop paying.
  Checkpoints carry Adam's moments, so `resume=` continues without a restart jolt.
- The 53 shape parameters are what the 0.025 mesh can resolve; more harmonics need a finer mesh.
- Higher-order coefficients (f₂, f₃ of ΔV(I)) can be read off the Re sweep or by the perturbation
  cascade used in the FermiSea project.
