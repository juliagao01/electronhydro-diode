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

- Stokes-limit reciprocity: `Di − 1 = 2.6·10⁻⁸` at Re = 0.02 (Onsager; at the solver's tolerance floor).
- Mass balance source/drain to ≤ 5·10⁻¹².
- Gradient check done at Re = 30 on a 60×30 grid with nharm = 6 (the adjoint solve asserts its own residual
  < 10⁻⁹ in production, which is what makes the check transferable).
- Adjoint vs central finite differences: ≤ 10⁻⁵ relative on every shape parameter and pixel
  tested (one exception: the cut-out window edge `xa`, 7 %, a non-smooth kink of the
  parametrization, right sign).
- Reference: an empty true-no-slip channel at Re = 50 gives Δp = 0.264 (Poiseuille + drag estimate 0.260).

## Runs (Re = 80, Da = 1, ν = 0.01)

| run | what | result |
|---|---|---|
| `out/re80` | unconstrained log-ratio | Di 1.003 → 1.226 in 15 steps, but Δp_fwd 2.3 → 12 and rising: the ratio objective rewards throttling without bound. Stopped. |
| `out/re80b` | shape only, Δp_fwd budget 3.5 | converged to Di ≈ 1.163 at Δp_fwd ≈ 3.5 (34 steps). |
| `out/re80c` | + pixels from that shape | Di 1.163 → 1.512 in 60 steps, → 1.570 (state 75) → 1.602 (state 90) → **1.653** (state 143; stopped under a slow-progress rule, see below). |

Final design (`out/re80c/frame_0143.png`): two solid inlet guide vanes angled off the walls, two
small islands behind them, the central obstacle, wide double-lobed cavities in both walls.
Forward flow is funnelled smoothly through the two gaps; reverse flow is broken into recirculation.

### Honesty checks (`scripts/design/verify_final.jl`)

| check (state 143) | Δp_fwd | Δp_rev | Di |
|---|---|---|---|
| as optimized (filtered + projected pixels) | 3.610 | 5.968 | 1.653 |
| pixels snapped to binary, same mesh | 3.286 | 5.037 | **1.533** |
| binary, 1.25× finer mesh (200×75) | 3.109 | 4.864 | 1.565 |

History of the same three numbers: state 60 → 1.512 / 1.397 / 1.409; 75 → 1.570 / 1.497 / 1.516;
90 → 1.602 / 1.526 / 1.536; 143 → 1.653 / 1.533 / 1.565. Stopping: the objective was improving by
< 4·10⁻⁴ per iteration over the last five (rule of `scripts/design/run_to_convergence.sh`) and the loop was
stopped by hand while the machine was thrashing; gradient norms were still O(1) and Di still rising
≈ 10⁻³/step, so this is a slow-progress stop, not a stationary point;
the binary Di gained only 0.007 over the last 53 iterations while the optimized Di gained 0.05, i.e.
the late gains are mostly gray-cell exploitation that a sharper projection continuation would
remove. Mesh: one 1.25× refinement changes the binary Di by +2 % (absolute drops −3 to −5 %), while the
nonreciprocal drop Δp_rev − Δp_fwd changes by +0.2 % (1.751 → 1.755) — "mesh-insensitive at the few-% level",
not a converged limit (one refinement cannot give an order or an extrapolation). Operating point: at I/ν = 80
the forward resistance is ≈ 8× that of an empty channel of the same width; Di is quoted at that resistance.
This is a local optimum from one start (re80b shape → re80c pixels), with one budget value explored.
Steadiness: the steady solver cannot see temporal instability; the obstacle is at Re_D ≈ 40 in 2D, near the
shedding threshold, so a time-dependent or eigenvalue check of the final design is still owed.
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

- Stopped at state 143 under a slow-progress rule (an iteration 144 exists, Di 1.654); the
  optimized-vs-binary gap (now 0.06 with exact binarization) is the next target: continue with a projection continuation (`proj_eta` 0.2 → 0.05) so gray cells stop paying.
  Checkpoints carry Adam's moments, so `resume=` continues without a restart jolt.
- The runs used nharm = 12 with bounds 0.12/n, so harmonics n ≥ 5 have sub-cell amplitude; dropping n > 4
  costs 23 % of Di − 1 (v1), so part of the effect lives at the resolution limit. Cap nharm ≈ 6 or
  verify the n ≤ 4 design on a finer mesh.
- Higher-order coefficients (f₂, f₃ of ΔV(I)) can be read off the Re sweep or by the perturbation
  cascade used in the FermiSea project.

## Geometry v2: chamber with B-spline walls (2026-10-17)

Following the mentor's suggestion, `src/Chamber.jl` replaces the tight channel with a wide chamber
fed by narrow leads (lead width 0.3, box 4×2, chamber nominally x∈[1,3], y∈±0.7). The upper and
lower chamber walls are clamped uniform cubic B-splines (10 free control points each in (x,y),
endpoints pinned at the lead lips), so left/right/top/bottom all move and may overhang; the fluid
region is the closed polygon they enclose, projected to densities through a signed distance; the
Fourier obstacle is unioned in. 59 parameters, no pixels (no pixel-projection gap; the smeared interface remains, ≈ 5 % gray cells). A
pool-adjacent-violators projection keeps each wall's control-point x's ordered so a wall cannot fold
into a zero-thickness fin. Gradient check (`check_grad_chamber.jl`): adjoint vs FD ≤ 2·10⁻⁴ on
every parameter, Stokes reciprocity 10⁻⁸.

Run `out/chamber1` — **note: driven at I/ν = 24, not 80**: until 2026-10-22 the code set I = Re·ν·W, which
is the width-based Reynolds number only for W = 1; with the 0.3 lead this run is Re_lead = 24. (Forward-Δp
budget = 1.5 × initial = 9.6, Adam step 0.012; 60 iterations, later continued to 69 — best Di 1.115 at
state 65, 1.110 at state 69, oscillating against the budget.) The chamber numbers below are therefore NOT
comparable with the channel's Re = 80 results; a run at I/ν = 80 (`out/chamber80`) is the comparison: Di 1.0006 → **1.101** (Δp 8.82 / 9.70). The optimizer turned the rectangle into a
bulbous diffuser whose upper wall and obstacle fused into a sharp constriction just before the
outlet, with a large pocket below it: forward flow spreads and is squeezed out cleanly; reverse flow
enters as a jet through the constriction and is thrown along the lower wall into the pocket.

| I/ν (true Re_lead) | 1.5 | 6 | 12 | 18 | 24 | 30 |
|---|---|---|---|---|---|---|
| Di (whole device) | 1.0001 | 1.002 | 1.019 | 1.058 | 1.101 | 1.135 |

The narrow leads add a reciprocal series resistance. Measured directly by lengthening both leads by 1
(`benchmark_tesla.jl`): the total drops rise by 2.85 (fwd and rev alike) while the chamber's own
contribution stays at ≈ 5.97 (fwd) / 6.85 (rev), i.e. **Di_chamber ≈ 1.15, independent of the
contact distance** — the constriction near the outlet is not exploiting the do-nothing boundary.
(An earlier estimate of 1.24 from a straight-channel reference over-counted the lead drop.) Mesh check: on a 1.25× finer grid (200×100) the device gives
Δp 7.79 / 8.65, Di = 1.111 (+0.9 %); the absolute drops fall ≈ 12 % because the 12-cell-wide leads are
under-resolved on the coarse grid, and Δp_rev − Δp_fwd changes −3 % (0.887 → 0.862), so the +0.9 % in
the ratio is mostly the reciprocal lead resistance dropping. Not converged (gains ≈ 0.003/step at the end);
next: longer run, offset inlet/outlet, and a budget defined on the chamber drop rather than the total.

## Robustness to smoothing (`scripts/design/robustness.jl`, 2026-10-22)

Re-evaluating the saved designs after dropping obstacle harmonics and 1-2-1 smoothing the wall
control points / bite depths (channel at I/ν = 80, chamber at I/ν = 24):

| smoothing | channel v1 (state 143, I/ν = 80; re-filtered binarization, baseline 1.533 — the exactly-binary 1.589 variant was not re-run) | chamber (state 60, I/ν = 24) |
|---|---|---|
| as optimized | 1.533 | 1.101 |
| obstacle harmonics n ≤ 4 | 1.409 | 1.063 |
| n ≤ 2 | 1.393 | 1.062 |
| plain circle | 1.322 | 1.037 |
| n ≤ 4 + walls smoothed ×1 | 1.385 | 1.061 |
| n ≤ 4 + walls smoothed ×3 | 1.380 | 1.058 |
| circle + walls smoothed ×3 | 1.285 | 1.028 |

The channel design degrades gracefully: about half of Di − 1 survives a plain circle with heavily
smoothed walls (53 % against the 1.533 baseline, 48 % against 1.589), so the fine bumps are a refinement rather than the mechanism. The chamber
(unconverged) leans more on the fine structure of its fused obstacle/wall constriction.

## Benchmark: Tesla valve in the same solver (`benchmark_tesla2.jl`, 2026-10-22)

Jack's single-stage Tesla valve (`assets/tesla_valve.geo`, channel width d = 0.12, body-fitted Gmsh
mesh, Da = 1), with the Reynolds number on its channel width (`L_re = 0.12`, so I/ν = Re_d):

| Re_d = I/ν | 10 | 20 | 40 | 60 | 80 | 100 |
|---|---|---|---|---|---|---|
| Di | 1.0001 | 1.003 | 1.019 | 1.044 | **1.082** | Newton failed |
| Δp (R→L) | 7.8 | 15.8 | 32.9 | 51.1 | 69.8 | — |

At the same current as the channel design (I/ν = 80) the Tesla valve gives Di = 1.08 at a forward drop of
≈ 70, versus Di = 1.59 (exactly binary; 1.40 with 2W leads) at Δp_fwd = 3.3 for the optimized channel and
1.58 for the chamber (state 63). Caveats: W/l_G differs (0.12 vs 1 with
Da = 1), so the Tesla valve is deeper in the drag-dominated regime; and its Re_d = 100 solve did not
converge, consistent with the steady branch disappearing. (An earlier benchmark run with `L_re = 1` was at
I/ν ≈ 10 and showed Di ≈ 1.0005 — superseded.)

## Chamber at the true current, I/ν = 80 (`out/chamber80`, 2026-10-22)

Warm-started from the I/ν = 24 shape (chamber1 state 69, Di 1.110 at I/ν = 24), budget = 1.5 × initial Δp_fwd = 70.2,
Adam step 0.012, post-step checkpoints (no restart jolts). Di 1.194 (the old shape at the new
current) → 1.388 (15 steps) → 1.471 → 1.523 → 1.573 (60) → **1.588 at state 68**, gains ≈ 2·10⁻³/step
and still falling slowly, forward drop held at ≈ 45 (budget 70 never binding).

**Steady-solution limit reached.** At iteration 69 the warm-started reverse solve failed; the cold
retry converged to a *different* steady branch with Di = 1.521 for essentially the same geometry
(one Adam step from state 68). At iteration 70 the reverse solve failed from a cold start too
(residual 1.6·10⁻³ after 60 Newton iterations) and the loop stopped. So at I/ν = 80 the reverse
flow in this chamber (a jet thrown into a pocket) has reached the edge of steady, unique solutions —
the behaviour the audit asked to be checked. Everything below is cold-started and lands on the
lower branch.

| check (state 69, cold starts) | Δp_fwd | Δp_rev | Di |
|---|---|---|---|
| as optimized, 160×80 | 45.46 | 69.14 | 1.521 (warm-started run: 1.588) |
| 1.25× finer mesh (200×100) | 41.29 | 64.93 | 1.573 |

How much of this is the chamber? The lead-invariant quantity is the nonreciprocal drop
**Δp_rev − Δp_fwd = 23.7** (state 69, lower branch; unchanged to 2 % when the leads are doubled, see
below). Turning it into a chamber-only ratio depends on how the leads' reciprocal resistance is
apportioned: the incremental cost of extra lead length (`leadlength.jl`: 4.55 per unit) gives
≈ 1.65, the obstacle-free straight-channel reference (`lead_reference.jl`: 29.07 over L = 4, i.e. 7.27
per unit including entrance effects) gives ≈ 1.77. Quote the range, not a point value. Re sweep (cold,
160×80):

| I/ν | 5 | 20 | 40 | 60 | 80 | 100 |
|---|---|---|---|---|---|---|
| Di (whole device) | 1.0000 | 1.018 | 1.201 | 1.418 | 1.521 | 1.564 |

Honest statement: at I/ν = 80 this chamber rectifies at Di ≈ 1.52–1.59 for the whole device
(branch-dependent; 1.579 at state 63 is cold-reproducible) and ≈ 1.65–1.77 net of its leads, versus
1.59 (1.40 with longer leads) for the channel design and 1.08 for the Tesla valve at the same current.
The branch ambiguity and the Newton failure mean the steady model is at its limit here; a
time-dependent simulation of the final geometry is the next required check, and a slightly lower
current (I/ν ≈ 60, Di = 1.42; the three cold solves at that current across different scripts agree to
4 digits, though a sweep is not a branch test) is the safer operating point to quote.

## Channel v1: exactly-binary re-verification (`verify_final.jl` with identity filter, 2026-10-22)

The earlier "binarized" numbers re-filtered the snapped pixels, leaving a ~2-cell gray band. With an
identity filter the pixels are exactly 0/1 (gray fraction 0.077 → 0.067, the remainder being the
geometry's own interface cells):

| state 143 | Δp_fwd | Δp_rev | Di |
|---|---|---|---|
| as optimized (filtered + projected) | 3.610 | 5.968 | 1.653 |
| pixels exactly binary | 3.264 | 5.187 | **1.589** |
| (earlier, re-filtered snap) | 3.286 | 5.037 | 1.533 |

Re sweep of the exactly-binary device (160×60): Di = 1.0005 / 1.029 / 1.152 / 1.354 / **1.589** / 1.787 at
I/ν = 5 / 20 / 40 / 60 / 80 / 100. So the binary channel device rectifies at 1.59 at I/ν = 80, closer to the
optimized 1.65 than previously stated; the earlier 1.53 understated it by re-smearing the snapped pixels.

## Contact proximity, channel v1 (`leadlength_v1.jl`, 2026-10-22)

Same exactly-binary state-143 design in a box 2 units longer (leads 2W instead of 1W), I/ν = 80:

| leads | Δp_fwd | Δp_rev | Δp_rev − Δp_fwd | Di |
|---|---|---|---|---|
| 1W (as optimized) | 3.264 | 5.187 | 1.923 | 1.589 |
| 2W | 3.496 | 4.895 | 1.398 | **1.400** |

The forward drop rises by 0.23, as plain lead friction predicts, but the reverse drop *falls* by 0.29:
about a quarter of the nonreciprocal drop (and 0.19 of Di) depended on the reverse-direction flow
structures interacting with the contacts one width away. The channel design should therefore be quoted
as **Di ≈ 1.40–1.59 depending on contact distance**, or re-optimized with longer leads. (The chamber's
nonreciprocal drop was unchanged under the same test at I/ν = 24; the test at I/ν = 80 is queued.)

## Where the chamber's steady solution ends (`branch_scan.jl`, 2026-10-22)

Cold-start re-solves of chamber80 states 58–69 at I/ν = 80: states 58–63 reproduce the warm-started
values exactly (Di 1.5696 → 1.5793); from state 64 on a cold start fails (Newton residual ≈ 1.6·10⁻³ after
60 iterations) while the warm-started run continued along a branch unreachable from rest, and at state
69 the cold solve lands on a different branch (1.521). **State 63, Di = 1.579, is therefore the last
chamber design at I/ν = 80 with a unique, cold-reproducible steady solution**, and is the one to quote;
its own verification (fine mesh, Re sweep, lead length) is reported below.

## Chamber smoothing robustness at I/ν = 60 (`robustness.jl`, state 69, 2026-10-22)

At I/ν = 80 the first smoothed variant (n ≤ 4) did not converge (branch edge; the rest were not
attempted), so the test was run at I/ν = 60, where cold solves have been consistent:

| smoothing | Di |
|---|---|
| as saved | 1.418 |
| obstacle harmonics n ≤ 4 | 1.329 |
| n ≤ 2 | 1.233 |
| plain circle (no harmonics) | 1.024 |
| n ≤ 4 + walls smoothed ×1 | 1.232 |
| n ≤ 4 + walls smoothed ×3 | 1.224 |
| circle + walls smoothed ×3 | 1.000 |

Reading: the low harmonics of the obstacle (which has fused into the upper wall to form the outlet
constriction) are the active element — n ≤ 4 keeps 79 % of Di − 1, and smoothing the walls three times
costs another quarter — while a plain circle in the same chamber rectifies essentially nothing. So the
chamber design is moderately robust to smoothing of its fine detail but entirely dependent on the shaped
constriction, which is a fabricable, low-harmonic feature rather than a sub-cell artifact.

## Contact proximity, chamber at the true current (`leadlength_chamber.jl`, state 69, 2026-10-22)

| I/ν | leads | Δp_fwd | Δp_rev | Δp_rev − Δp_fwd | Di |
|---|---|---|---|---|---|
| 80 | 1 unit (as optimized) | 45.46 | 69.14 | 23.68 | 1.521 |
| 80 | 2 units | 54.55 | 78.67 | 24.11 | 1.442 |
| 60 | 1 unit | 30.41 | 43.13 | 12.71 | 1.418 |
| 60 | 2 units | 37.49 | 50.30 | 12.81 | 1.342 |

Doubling the leads adds nearly the same reciprocal friction to both directions (+9.1 fwd / +9.5 rev at
I/ν = 80, +7.1 / +7.2 at 60) and leaves the nonreciprocal drop unchanged to within 2 %. The chamber's rectification is generated
inside the chamber and does not depend on the contact distance — in contrast to the channel design,
whose nonreciprocal drop fell 27 % under the same test. The whole-device Di falls with longer leads only
because the leads' reciprocal resistance dilutes the ratio; the convention-free figure of merit is the
nonreciprocal drop Δp_rev − Δp_fwd itself (23.7 at I/ν = 80, 12.7 at 60), with any chamber-only ratio
quoted as a range over the lead-apportioning convention. (Both tests are on state 69, lower branch.)

## Chamber state 63 — the design to quote (cold starts, 2026-10-22)

| state 63, I/ν = 80 | Δp_fwd | Δp_rev | Δp_rev − Δp_fwd | Di |
|---|---|---|---|---|
| cold start, 160×80 (= warm-run value) | 45.33 | 71.58 | 26.26 | **1.579** |

Re sweep (cold, 160×80): Di = 1.000 / 1.019 / 1.202 / 1.413 / 1.579 / 1.580 at I/ν = 5 / 20 / 40 / 60 /
80 / 100 — the curve flattens between 80 and 100, consistent with the solution branch structure
appearing just above the operating current. Fine mesh and contact distance:

| state 63 check | Δp_fwd | Δp_rev | Δp_rev − Δp_fwd | Di |
|---|---|---|---|---|
| 160×80 (above) | 45.33 | 71.58 | 26.26 | 1.579 |
| 200×100 (1.25× finer, cold) | 41.15 | 68.03 | 26.89 | 1.653 |
| 160×80, leads doubled | 54.42 | 81.04 | 26.62 | 1.489 |

The nonreciprocal drop is lead-invariant to 1.4 % and changes +2.4 % on the finer mesh, while the ratio
moves +4.7 % (the absolute drops fall ≈ 9 % with refinement because the 12-cell leads are
under-resolved). So the state-63 chamber is characterised by Δp_rev − Δp_fwd ≈ 26–27 at I/ν = 80,
Di ≈ 1.58–1.65 depending on mesh, with the mesh sensitivity of the ratio dominated by the reciprocal
lead resistance rather than by the rectifying mechanism. Annotated geometry: `results/chamber80/diagram63.png`.

## Clean (fabricable) mockups of the chamber (`clean_mockup.jl`, `clean_chain.sh`, 2026-10-23)

Starting from chamber80 state 63, drop the obstacle's high harmonics and 1-2-1 smooth the wall control
points, then re-evaluate at I/ν = 60 (the safer operating point):

| variant | obstacle harmonics | wall smoothing | Di at I/ν = 60 |
|---|---|---|---|
| original state 63 | n ≤ 8 | none | 1.413 |
| light clean | n ≤ 6 | ×1 | 1.252 |
| heavy clean | n ≤ 4 | ×3 | 1.223 |
| heavy clean + 15-step polish (nharm = 4 only) | n ≤ 4 | ×3 then re-optimized | **1.277** (still rising ≈ 0.003/step) |

Most of the loss comes with the first smoothing step; going from light to heavy costs only 0.03 more. A
short re-optimization restricted to four harmonics recovers a third of the loss in 15 steps, so a
fabricable version of this device sits around Di ≈ 1.3 at I/ν = 60 with the same diffuser /
constriction / pocket layout and none of the sub-cell detail (`results/clean/`).

## Smoothest fabricable variant: two-harmonic obstacle (2026-11-06)

| variant (walls smoothed ×3, polished 15 steps at I/ν = 60) | Di at 60 | Di at 80 (cold solve) |
|---|---|---|
| four obstacle harmonics | 1.277 | 1.336 |
| two obstacle harmonics (ellipse-like) | 1.253 | 1.305 |
| (notched state 63, for reference) | 1.413 | 1.579 |

Going from four harmonics to two costs only 0.02–0.03; both smooth variants solve cleanly at I/ν = 80 with
no branch trouble. A fabricable device with an elliptical obstacle and smooth walls therefore keeps
≈ 1.3 of the 1.58 and is the version to draw for a fabrication discussion (`results/clean_n2/`).

## Two-harmonic chamber run to the iteration cap, then smoothed hard (2026-11-07)

`clean_n2` continued in batches (Adam moments carried, I/ν = 60) to the 105-iteration cap: Di 1.253 →
1.349 (it 91) → ≈ 1.35 (it 105); gains ≈ 1·10⁻³/step through batch 4, 4.7·10⁻⁴ and 6.3·10⁻⁴ in the
last two, so the 4·10⁻⁴ rule was not met. **Branch drift:** the warm-started state 105 fails a cold solve
at I/ν = 60 (it converges cold at 80, Di 1.360), i.e. the optimizer had tracked a branch unreachable
from rest at its own operating current — the same failure mode as chamber80 beyond state 63. The
optimizer now has a `coldstart=1` mode that resets the warm start every iteration so it can only
report cold-reproducible solutions; a branch scan of states 45–105 and a cold-start convergence pass
from the last reproducible state are the next stage.

Smoothing the state-105 walls (1-2-1 passes), two-harmonic obstacle kept:

| walls smoothed | Di at I/ν = 60 (cold) | at 80 (cold) |
|---|---|---|
| ×0 (state 105) | fails | 1.360 |
| ×3 | 1.264 | fails |
| ×6 | 1.223 | fails |
| ×10 | 1.194 | fails |

The smoothing cost is gentle (0.04 per tripling of passes), and the heavily smoothed shapes are
well-behaved at I/ν = 60; at 80 the smoothed shapes have no cold-reachable steady solution, so the
fabricable design should be specified at I/ν ≈ 60 (`results/clean_final/`).

## Where the two-harmonic chamber actually converges (2026-11-08)

Branch scan of `clean_n2` (cold re-solves at I/ν = 60, every 5th state): states 45–90 reproduce the
warm-run values exactly (Di 1.299 → 1.348); states 95, 100, 105 fail cold. The optimizer therefore
reached the boundary of the cold-reachable steady regime at **state 90, Di = 1.348**, and its last 15
"improvements" were on a warm-only branch. A cold-start-only pass (`coldstart=1`) from state 90 fails
at its first step, and a cold-start pass with step backtracking (`max_backtrack=4`, `clean_n2d`,
`cold_bt_chain.sh`) ran 17 more iterations at Di 1.3486 ± 0.0005 (no gain, |ΔJ| ≈ 5e-4) before
failing at iteration 18 with all four halvings exhausted; for a steady model, state 90 **is** the
converged, reproducible optimum of this design at I/ν = 60.

Smoothing the state-90 design (walls, 1-2-1 passes; two-harmonic obstacle kept), cold solves at I/ν = 60:

| walls smoothed | Di |
|---|---|
| ×0 (state 90) | 1.348 |
| ×3 | 1.266 |
| ×6 | 1.235 |

(The ×3/×6 numbers were evaluated on state 90 plus one optimizer step; the step itself is tiny.) So the
fabricable, heavily smoothed, two-harmonic chamber sits at **Di ≈ 1.24–1.27 at I/ν = 60**, cold-reproducible,
with the diffuser / outlet-constriction / pocket layout and no fine detail (`results/clean_final/`,
`results/clean_final2/`).

## What the obstacle is doing (`flux_split.jl`, `obstacle_role.jl`, 2026-11-08)

A reader's question: in the smoothed picture, is the obstacle the oval "dip" in the top boundary, and why
would the optimizer prefer a single connected channel? Checked on `smooth6_Re60`, I/ν = 60:

* The obstacle (centre (2.70, −0.19), R₀ = 0.20, b₁ = 0.12 so it is stretched upward) touches the upper
  wall, which sits at its lower bound y = W/2 + 0.05 = 0.20 over x ∈ [2.16, 2.86]. On the pixel grid the
  two have fused: at x = 2.71 the solid runs from y = −0.35 to 0.20, the fluid gap above is one cell
  (0.025) and the gap below is 0.375. Flux through the column: 99 % (forward) / 98 % (reverse) of the
  current passes **below** the obstacle. So yes — functionally it is a bump hanging from the top wall
  just upstream of the outlet, and the device is a single channel.
* Is that a real preference or an accident? Re-solving the same walls with the obstacle changed:

  | variant | Δp_fwd | Δp_rev | Di |
  |---|---|---|---|
  | as optimized | 27.79 | 34.32 | **1.235** |
  | obstacle removed | 17.02 | 16.87 | 0.991 |
  | obstacle lowered 0.1 (gap 0.125 opens above) | 23.96 | 24.48 | 1.022 |
  | obstacle lowered 0.2 | 20.00 | 19.78 | 0.989 |
  | obstacle lowered 0.3 | 17.61 | 17.56 | 0.997 |

  The obstacle is essential (without it the chamber is reciprocal, Di 0.99), but only while it is
  attached to the wall: opening a 0.1-wide second passage above it kills the rectification outright.
* Interpretation: the wall-attached bump plus the ramped lower wall form a single sharp-edged orifice —
  a nozzle when the flow comes from the chamber (forward) and an abrupt, separating expansion when it
  comes from the outlet lead (reverse). This is the nozzle/diffuser (valveless-micropump) diode
  mechanism, whose reported diodicities (~1.2–2 at Re ~ 10²) bracket ours. A free obstacle splits the
  current into two lower-Re passages, and a bluff body in the middle of a slow stream is nearly
  reciprocal; the thin passage over the top also short-circuits the asymmetry. Concentrating all the
  current through one asymmetric constriction is therefore the right call for an inertial diode, and
  the active wall bound (the optimizer wanted the top wall even lower) says the same thing.
* Consequence for the parametrization: in this optimum the "obstacle" degrees of freedom are being used
  to sculpt a wall protrusion that the 10-point B-spline cannot make sharp enough on its own. A future
  run could drop the obstacle and give the upper wall more control points, or lower the wall bound.

Figure `results/clean_final2/obstacle_figure.png` (`obstacle_figure.jl`) shows the geometry with the
obstacle highlighted and the forward/reverse current fields with streamlines. For it the small hook the
upper wall made above the outlet lip (two control points overshooting x = 3) was flattened
(`smooth_corner.jl`, `smooth6c_Re60`): Di 1.234 vs 1.235, so the hook was cosmetic.

## Minimum obstacle–wall clearance (`gap_chain.sh`, `tighten_chain.sh`, 2026-11-09/10)

Question from the group: the optimum has the obstacle fused to the wall; require a minimum clearance
(0.1 or 0.2) between obstacle and walls. Implemented as a penalty βg·mean(max(0, gap − d)²) over 72
boundary samples of the signed distance d to the wall polygon (`obstacle_clearance`, `gap_penalty`,
ForwardDiff gradient checked against FD to 1e-11; `check_gap.jl`). Two-harmonic obstacle, I/ν = 60,
Δp_fwd budget 1.3× the start, from the symmetric circle-in-a-box start.

| run | gap | βg | converged at | Di (cold) | clearance | current below obstacle (fwd / rev) |
|---|---|---|---|---|---|---|
| `gap01` | 0.1 | 200 | state 90 | 1.237 | 0.077 | 98% / 95% |
| `gap01t` (resumed from gap01 state 90) | 0.1 | 2000 | state 60 | 1.227 | 0.094 | 97% / 94% |
| unconstrained smoothed (`smooth6c`) | — | — | — | 1.234 | 0 (touching) | 99% / 98% |

Both constrained runs are cold-reproducible at every scanned state (gap01 50–90, gap01t 30–60).
Result: the constraint costs essentially nothing (1.227 vs 1.234) because the optimizer rebuilds
the same single-channel lip a different way: the obstacle grows (R₀ 0.37 vs 0.20) and the upper
wall curls over it as a hood, leaving a thin passage above that carries 3–6 % of the current. The
realized clearance sits just under the target because the penalty is quadratic (0.094 at βg = 2000).
The lower wall carries a small cusp near x = 2.3 (a single control point) that a smoothing pass
would remove.

**gap = 0.2 from the symmetric start (`gap02`, βg = 2000):** stalled at state 30 with **Di 1.045**,
clearance 0.31 (not even on the constraint), cold-reproducible at every scanned state. This one is a
genuinely different regime: the obstacle sits free in mid-chamber and the current splits around it
(79 % / 21 % below/above forward, 57 % / 43 % reverse), i.e. a true two-channel device, and it rectifies
almost nothing. Two technical notes from this run: (i) its state 15 had no cold-reachable steady
solution, which killed two resume attempts; fixed by (a) seeding the backtracking with the
checkpoint's evaluated design on resume and (b) a continuation-in-current fallback in `solve_density`
(I/4 → I/2 → 3I/4 → I, warm-chained) when a cold Newton start fails; with it every state 5–30 solves
"cold". (ii) The slow-progress stop (mean |ΔJ| < 1e-3) fired on a plateau, not an optimum. A second
gap = 0.2 run (`gap02b`) was started from the hooded gap01t optimum instead, to measure what the larger
clearance actually costs a design that already rectifies.

**gap = 0.2 from the hooded optimum (`gap02b`, βg = 2000, same Δp budget):** the penalty opened the
hood to clearance 0.21 within 15 iterations and the diodicity went from 1.227 to **1.000** (Δp 19.20 /
19.20). Two more iterations on that reciprocal plateau (Di 1.0006, |∇J| ≈ 0.8, mostly penalty) each
needed backtracking plus the continuation ramp and took 30–60+ min under swapping; the run was stopped
by hand at iteration 18 (`results/gap02b/`, resumable from state 17). Conclusion of the clearance study:

| clearance required | best Di found (I/ν = 60) | layout |
|---|---|---|
| none | 1.234 | obstacle fused to the top wall, one channel |
| 0.1 | 1.227 | hooded obstacle, thin dead passage above, one effective channel |
| 0.2 | ≤ 1.05 (two starts) | free mid-chamber obstacle, split flow, nearly reciprocal |

A gap of 0.1 (a third of the lead width) is free; a gap of 0.2 (two thirds of the lead width) is
incompatible with the single-channel lip mechanism in this parametrization, and the split-flow
alternative barely rectifies. The lead width W = 0.3 sets the scale: once the passage over the obstacle
is comparable to the lead, it carries a real share of the current and the asymmetry is short-circuited.

## Smoothing the lead junctions (`smooth_junctions.jl`, 2026-11-10)

The wall control points may overhang the lead junctions by up to 0.2 (bounds x in [xa - 0.2, xb + 0.2]).
In `smooth6c_Re60` the lower wall uses that: its first point sits at x = 0.8 and its last two at
x = 3.09 and 3.2, so the clamped B-spline loops past each lip and comes back onto it at a sharp angle
(the pocket below the outlet at x in [3.0, 3.15], the vertical drop at the inlet). `smooth_junctions.jl`
folds every overhanging control point (plus any neighbor that no longer fits at the 0.05 spacing) onto
a curve from the next interior control point to the lip, y = y_lip + (y_i - y_lip) t^gamma, and
re-solves. gamma = 1 is a straight ramp; gamma = 0.5 keeps the wall low for longer before it turns up
into the lip, which matters because the obstacle sits at x = 2.7 and the only passage is under it.

| design | fold | passage under the obstacle | dp_fwd | dp_rev | Di |
|---|---|---|---|---|---|
| `smooth6c_Re60` | none (overhangs kept) | 0.194 | 27.81 | 34.32 | 1.234 |
| `smooth6j_Re60` | gamma = 0.5 | 0.146 | 35.22 | 39.21 | 1.113 |
| `smooth6j_straight_Re60` | gamma = 1 | 0.115 | 45.62 | 50.83 | 1.114 |

Both folds cost the same tenth of diodicity. The reverse drop barely changes (the reverse jet still
has to turn around the obstacle lip), while the forward drop rises because the ramp into the outlet
narrows the throat the forward jet passes through, and because the forward diffuser (the pocket past
x = 3 that the jet used to expand into) is gone. Smooth junctions are a real constraint on this
design, not a cosmetic one: the lower-right overhang was part of the nozzle/diffuser pair. A fair
comparison would re-optimize with the overhang bound set to zero rather than editing the final design.
Figures: `smooth6j_figure.png`, `smooth6j_straight_figure.png` in `results/clean_final2/`.

### The clearance-constrained design does not survive the fold either (2026-11-10)

The same fold applied to the gap = 0.1 optimum (`out/gap01t/state_0060`, Di 1.227, clearance 0.094),
with a final nudge of the obstacle center so the minimum clearance is at least 0.1
(`smooth_junctions.jl <in> <out> gamma 0.1`):

| design | fold | clearance | dp_fwd | dp_rev | Di | current over the obstacle |
|---|---|---|---|---|---|---|
| `gap01t/state_0060` | none | 0.094 | 21.94 | 26.93 | 1.227 | 3 to 6% |
| `gap01t/smoothj_Re60` | gamma = 0.5, nudge 0.008 | 0.102 | 23.63 | 24.48 | 1.036 | 8% both ways |
| `gap01t/smoothj_straight_Re60` | gamma = 1, nudge 0.026 | 0.101 | 29.71 | 30.57 | 1.029 | |

In that design the hood over the obstacle vented through a slot past the outlet lip (upper control
points at x = 3.15 and 3.2 at the wall bound y = 0.2). Folding them onto the lip opens the top passage
straight into the outlet, the reverse flow slips around the obstacle, and the asymmetry is gone. Both
optima used the overhang as part of the mechanism, so smooth junctions have to be imposed during the
optimization, not after it. `shape_bounds` now takes the overhang from `ElectronHydro.OVERHANG[]`
(default 0.2, every earlier run), set by `optimize.jl overhang=` and `OVERHANG=` in `tighten_chain.sh`.
Run `gap01s`: gap 0.1, betag 2000, overhang 0, initialized from `gap01t/smoothj_Re60` (started
2026-11-10, results below when it finishes).

### Result: `gap01s` (gap 0.1, overhang 0, from the folded design; stopped at iteration 30, 2026-11-10)

| state | dp_fwd | dp_rev | Di | clearance | current over the obstacle (fwd / rev) |
|---|---|---|---|---|---|
| 1 (folded `gap01t`) | 23.63 | 24.48 | 1.036 | 0.102 | 8% / 8% |
| 15 | 20.46 | 22.61 | 1.105 | 0.094 | |
| 30 | 19.67 | 21.95 | 1.116 | 0.094 | 5% / 8% |

Every scanned state (5, 10, ..., 30) is cold-reproducible. The chain stopped on the slow-progress rule
(mean |dJ| over the last 10 iterations 9.0e-4) while Di was still creeping up, so this is a plateau,
not a strict optimum; `RESUME=out/gap01s/state_0030.jld2 OVERHANG=0 BETAG=2000 tighten_chain.sh 0.1 gap01s`
continues it. The optimizer re-grew the hood over the obstacle but, without the slot past the lip, it
cannot seal the top passage: 5 to 8% of the current still goes over, and the lower wall grew a notch
at x = 2.3 to 2.6 that the reverse jet has to clear. Summary of the smoothing constraint at I/nu = 60:

| constraint | Di | dp_fwd / dp_rev |
|---|---|---|
| none | 1.234 | 27.81 / 34.32 |
| clearance 0.1 | 1.227 | 21.94 / 26.93 |
| clearance 0.1 and smooth junctions (this run) | 1.116 | 19.67 / 21.95 |

Figures: `results/gap01s/obstacle_figure.png`, `diagram.png`.

## Where Δp is measured (`probe_dp.jl`, 2026-11-10)

The solver imposes the current and reports Δp as the Lagrange multiplier on the source face (a
uniform pressure over the contact) with the drain face at the "do nothing" datum, so every Δp above
is contact to contact over the full 4 x 2 box. That includes the leads' Poiseuille drop and a large
entrance drop at the faces themselves, both of which are reciprocal and dilute D = Δp_rev / Δp_fwd.
`probe_dp.jl` re-solves and takes the mean pressure over the lead cross-section at probe planes:

| design | contacts (x = 0, 4) | probes x = 0.25, 3.75 | probes x = 0.5, 3.5 | probes x = 0.75, 3.25 | junctions x = 1, 3 |
|---|---|---|---|---|---|
| `smooth6c` (no constraints) | 27.81 / 34.32, D 1.234 | 1.322 | 18.52 / 23.90, D 1.290 | 1.215 | 1.416 |
| `gap01t` (clearance 0.1) | 21.94 / 26.93, D 1.227 | 1.371 | 11.79 / 16.51, D 1.400 | 1.363 | 1.452 |
| `gap01s` (clearance 0.1, smooth) | 19.67 / 21.95, D 1.116 | 1.205 | 9.15 / 11.26, D 1.231 | 1.226 | 1.371 |

Roughly half of the contact Δp_fwd is lost within 0.5 of the faces. With mid-lead probes
(x = 0.5 and 3.5, the user's suggestion) D rises by 0.06 to 0.17, and the ordering changes: the
clearance-constrained `gap01t` (1.400) beats the unconstrained `smooth6c` (1.290), because the
optimizer maximized the contact ratio, not the probe ratio. The figure title now shows both. The
probe-based ratio can be made the objective directly: the cross-section mean of p is linear in the
state, so the adjoint right-hand side changes from the multiplier's unit vector to the averaging
vector (not done yet).

## Current sweep of the fabricable setup (`re_sweep.sh`, `re_eval.jl`, 2026-11-10/11)

Question from the mentor: does the optimal geometry change as the current is raised, and does it start to resemble a Tesla valve?
Setup: two harmonics, clearance 0.1, no wall overhang, steady solver. Each stage is warm-started from the previous optimum
(gap01s at I/ν = 60, then 80, 100, 120) and run to the slow-progress rule, then checked from a cold start.

| I/ν | tag | state | Δp forward | Δp reverse | D contacts | D mid-lead probes | clearance |
|---|---|---|---|---|---|---|---|
| 60 | gap01s | 30 | 19.67 | 21.95 | 1.116 | 1.231 | 0.094 |
| 80 | re080s | 30 | 29.46 | 35.31 | 1.199 | 1.330 | 0.097 |
| 100 | re100s | 60 | 40.22 | 50.27 | 1.250 | 1.375 | 0.096 |
| 120 | re120s | 75 | 52.14 | 67.14 | 1.288 | 1.399 | 0.094 |

All four are cold-reproducible. Each is a plateau of the slow-progress rule, not a strict optimum.

Geometry: no drift toward a valve. From 80 to 120 the shape is nearly fixed: the obstacle seals the upper passage
(4 to 5% of the current above it forward, 6 to 10% reverse), and the lower wall carries a cusp at x ≈ 2.35 just before the
pocket under the obstacle. In reverse the jet leaving the gap separates at that cusp; forward it stays attached.
Higher currents only add small notches in the bottom corners of the chamber. This is a local search by continuation with a
parametrization that cannot make an island with a return channel, so it does not test the valve basin.

Cross-evaluation, D at the contacts (rows: design, columns: current it is solved at):

| design | 60 | 80 | 100 | 120 | 140 | 160 |
|---|---|---|---|---|---|---|
| gap01s (optimized at 60) | 1.116 | 1.153 | 1.168 | 1.166 | 1.150 | 1.127 |
| re080s | 1.137 | 1.199 | 1.241 | 1.262 | 1.265 | 1.253 |
| re100s | 1.128 | 1.198 | 1.250 | 1.284 | 1.299 | 1.296 |
| re120s | 1.121 | 1.192 | 1.248 | 1.288 | 1.311 | 1.318 |

Same, D between mid-lead probes (x = 0.5 and 3.5):

| design | 60 | 80 | 100 | 120 | 140 | 160 |
|---|---|---|---|---|---|---|
| gap01s | 1.231 | 1.273 | 1.268 | 1.232 | 1.182 | 1.131 |
| re080s | 1.251 | 1.330 | 1.366 | 1.366 | 1.342 | 1.301 |
| re100s | 1.227 | 1.319 | 1.375 | 1.398 | 1.395 | 1.366 |
| re120s | 1.209 | 1.304 | 1.366 | 1.399 | 1.409 | 1.398 |

Reading: each design is best (or tied) at its own current, as it should be, but the differences among the 80, 100 and 120
designs are small (under 0.03 at any current). Most of the rise in D along the sweep comes from the current itself, not
from the geometry change. Every design has a current where its D peaks and then falls; optimizing at a higher current
moves that peak up. The re080s design re-solved at I/ν = 60 gives 1.137, above the gap01s plateau of 1.116, so gap01s
had not finished converging. Steady solutions exist up to I/ν = 160 for all four designs, so the steady-branch limit
seen earlier with eight harmonics does not bind here.
Raw logs: `results/re_cross/*.log`.

## Widening the passage above the obstacle (`widen_top.jl`, 2026-11-11)

Test of the idea that a wider top channel makes the design a Tesla valve. Start: re120s. The upper-wall dome control
points are moved radially away from the obstacle by δ; nothing is re-optimized. I/ν = 120.

| δ | Δp forward | Δp reverse | D contacts |
|---|---|---|---|
| 0 | 52.14 | 67.14 | 1.288 |
| 0.05 | 50.17 | 59.83 | 1.193 |
| 0.10 | 48.17 | 53.60 | 1.113 |
| 0.20 | 46.04 | 47.24 | 1.026 |
| 0.30 | 45.53 | 45.75 | 1.005 |

At δ = 0.2 the picture does look like a valve (an island with a loop: 38% of the current over the top forward, 51% reverse),
but the loop is close to symmetric front to back, so both branches rejoin the main stream the same way in either direction
and the device is nearly reciprocal. A Tesla loop needs the return branch to re-enter against the main stream in one
direction only; that asymmetry would have to be optimized in, starting from this widened design.

## Multi-start check from random starting designs (`random_init.jl`, `multistart.sh`, 2026-11-12/14)

Question: does the optimizer always converge to the same shape? Each start draws every shape parameter uniformly within
its bounds (obstacle shrunk until the clearance holds). Same setup as gap01s: two harmonics, clearance 0.1, no overhang,
I/ν = 60, forward-pressure budget 30.72. Stop rule tightened to mean |ΔJ| < 2e-4 (the 1e-3 rule cut random starts off
while they were still improving). Two runs completed.

| run | start D | final state | Δp forward | Δp reverse | D contacts | D mid-lead | final shape |
|---|---|---|---|---|---|---|---|
| ms01 | 0.993 | 36 | 18.58 | 19.79 | 1.065 | 1.157 | small obstacle at the inlet (1.49, -0.16), a splitter with 62% / 38% of the current below / above; wide open chamber |
| ms02 | 1.007 | 90 | 23.40 | 24.16 | 1.033 | 1.057 | small obstacle near the outlet (2.52, -0.17), 74% of the current above it; wavy walls |
| gap01s (reference) | | 30 | 19.67 | 21.95 | 1.116 | 1.231 | large obstacle sealing the upper passage, one gap below |

Both are cold-reproducible. ms01 stopped because the reverse steady solve fails for any further step (steady-branch limit
at I/ν = 60); ms02 stopped on the slow-progress rule.

Answer: no. The three runs end at three different shapes with different mechanisms and different D. The problem has many
local optima and Adam with a small step stays in the basin of its starting design. The gap01s family (obstacle sized to
seal one passage) is the best found, not a demonstrated global optimum. In both random runs the obstacle stayed small
(R0 0.18): growing it to block a passage first raises Δp in both directions, so the gradient does not lead there.

## Random starting designs (`random_init.jl`, `multistart.sh`, 2026-11-12/14)

Check of whether the optimizer always reaches the same shape. Each start draws every shape parameter uniformly within
its bounds (obstacle shrunk until the clearance holds); setup otherwise as gap01s (two harmonics, clearance 0.1,
no overhang, I/ν = 60, absolute forward budget 30.72). Stop rule tightened to mean |ΔJ| < 2e-4 because random starts
improve slowly and tripped the 1e-3 rule while still moving.

| run | start D | final state | Δp forward | Δp reverse | D contacts | D mid-lead | ended by |
|---|---|---|---|---|---|---|---|
| gap01s (reference, warm chain) | | 30 | 19.67 | 21.95 | 1.116 | 1.231 | plateau rule 1e-3 |
| ms01 | 0.993 | 36 | 18.58 | 19.79 | 1.065 | 1.157 | reverse steady solve fails for any further step |
| ms02 | 1.007 | 90 | 23.40 | 24.16 | 1.033 | 1.057 | plateau rule 2e-4 |

Both are cold-reproducible. Neither resembles gap01s or the other: ms01 keeps a small obstacle at the inlet (x0 = 1.49)
in a wide chamber, with 38/43% of the current above it; ms02 has the obstacle at x0 = 2.52 with most of the current
(74/77%) passing above it and a narrow, wavy chamber. So the optimizer is a local search and the result depends on the
start: different starts end in different local optima (or at the steady-branch limit), all with lower D than the
design reached from the symmetric default start. Only two of the planned twelve runs were completed.

## Four-terminal objective and coarse global search (`probe=`, `global_search.jl`, `global_chain.sh`, 2026-11-15/16)

Two changes aimed at the best D rather than the best D reachable from one start.

**Objective.** `probe=d` makes the optimizer maximize D between lead cross-sections a distance d from each contact
(mean pressure over the lead width), instead of D at the contacts. The forward-pressure budget still acts on the
contact Δp. Adjoint checked against finite differences (`check_grad_probe.jl`, relative error 1e-8 to 6e-5).

**Global search.** Differential evolution (rand/1/bin, F 0.6, CR 0.8), population 40, 12 generations, 520 cold solves
on an 80×40 mesh at I/ν = 60. 17 genes: obstacle x0, y0, R0, a1, a2, b1, b2 and five heights per wall. Random start,
not seeded with any known design. Best coarse score rose 1.077, 1.097, 1.103, 1.136 and was still changing at
generation 10, so the search is not converged. The top three were then polished on 160×80 with Adam (probe = 0.5,
stop rule 2e-4). All results below are cold-reproducible, I/ν = 60, clearance 0.1, no overhang, budget 30.72.

| run | start | final state | Δp forward | Δp reverse | D contacts | D mid-lead | shape |
|---|---|---|---|---|---|---|---|
| gap01s | old objective | 30 | 19.67 | 21.95 | 1.116 | 1.231 | large obstacle (R0 0.32) sealing the upper passage |
| probe60 | re080s design, probe objective | 60 | 19.41 | 22.00 | 1.133 | 1.279 | same family, 96 to 98% of the current below |
| gsp1 | global search #1 (coarse 1.136) | 90 | 18.12 | 20.45 | 1.128 | 1.307 | small obstacle (R0 0.12) with a downward hook at (2.23, -0.21); chamber offset downward; 16% of the current above in forward, 27% in reverse |
| gsp2 | global search #2 (coarse 1.112) | 60 | 17.75 | 19.68 | 1.109 | 1.276 | small obstacle (R0 0.08) centered at (2.24, 0.03) in a wide symmetric chamber; current splits 50/50 |
| gsp3 | global search #3 (coarse 1.103) | 45 | 17.77 | 19.68 | 1.108 | 1.273 | same as gsp2 (obstacle at (2.27, 0.03)) |

Findings. (1) The global search found a basin (gsp1) with higher mid-lead D than the reference family, 1.307 against
1.279, so the reference was a local optimum for this objective. (2) Candidates #2 and #3 converged to the same shape,
a small central splitter in a wide chamber after a gently widening inlet, which reaches 1.27 to 1.28, level with the
reference by a completely different mechanism. (3) At the contacts all four designs sit within 1.108 to 1.133; the
spread is in the mid-lead measure. (4) Three distinct families within 0.03 of each other suggests D ≈ 1.3 mid-lead is
close to what this parametrization allows at I/ν = 60, but with the search unconverged this is "best found after a
global search", not a proven optimum.

### Finer-mesh check of the four designs (`mesh_eval.jl`, `mesh_chain.sh`, 2026-11-17)

Cold solves of the saved shapes at 1.25× and 1.5× the working resolution, I/ν = 60.

| design | mesh | Δp forward | Δp reverse | D contacts | D mid-lead |
|---|---|---|---|---|---|
| probe60 | 160×80 | 19.41 | 22.00 | 1.133 | 1.279 |
| | 200×100 | 17.03 | 19.45 | 1.142 | 1.281 |
| | 240×120 | 15.44 | 17.76 | 1.150 | 1.281 |
| gsp1 | 160×80 | 18.12 | 20.45 | 1.128 | 1.307 |
| | 200×100 | 15.79 | 17.92 | 1.135 | 1.307 |
| | 240×120 | 14.25 | 16.27 | 1.142 | 1.306 |
| gsp2 | 160×80 | 17.75 | 19.68 | 1.109 | 1.276 |
| | 200×100 | 15.44 | 17.22 | 1.115 | 1.278 |
| | 240×120 | 13.92 | 15.60 | 1.121 | 1.278 |
| gsp3 | 160×80 | 17.77 | 19.68 | 1.108 | 1.273 |
| | 200×100 | 15.46 | 17.22 | 1.113 | 1.274 |
| | 240×120 | 13.93 | 15.60 | 1.120 | 1.275 |

The mid-lead D changes by at most 0.002 per design, so the ranking (gsp1 ahead by 0.025 to 0.03) is not mesh noise.
The contact drops are not converged: Δp falls about 21% from 160×80 to 240×120 and contact D rises about 0.013 in
every design. The reverse minus forward drop is nearly mesh-independent (probe60: 2.59, 2.42, 2.32 at contacts;
2.47, 2.30, 2.19 mid-lead), i.e. the refinement removes mostly reciprocal lead resistance.

### Longer search and two more seeds (`global_chain2.sh`, 2026-11-17/20)

gs60 (seed 1) continued to 24 generations, 1000 solves: best coarse score unchanged from generation 10 to 24 (1.136),
median rising 0.064 to 0.098, so that search settled on the candidate that polishes into gsp1. Two further searches
(gs61 seed 2, gs62 seed 3; 12 generations each) were not settled: best coarse D 1.097 (jump at generation 12) and
1.131. Top two of each polished as before; all cold-reproducible and converged by the 2e-4 rule.

| run | Δp forward | Δp reverse | D contacts | D mid-lead | shape |
|---|---|---|---|---|---|
| gsp1 (seed 1 #1) | 18.12 | 20.45 | 1.128 | 1.307 | small hooked obstacle in the stream, chamber offset downward |
| probe60 (reference family) | 19.41 | 22.00 | 1.133 | 1.279 | large obstacle sealing the upper passage |
| gsp2, gsp3 (seed 1 #2, #3) | 17.75 | 19.68 | 1.109 | 1.276 | small central splitter, 50/50 |
| gs61p1 (seed 2 #1) | 16.74 | 18.24 | 1.090 | 1.256 | obstacle below the centerline at (1.92, -0.24), ramp on the lower wall; forward current straight through above it, reverse 53% detours below |
| gs61p2 (seed 2 #2) | 16.83 | 18.26 | 1.085 | 1.238 | |
| gs62p1 (seed 3 #1) | 16.77 | 18.25 | 1.089 | 1.252 | mirror image of gs61p1: obstacle above at (1.96, 0.21), ramp on the upper wall; reverse 53% detours above |
| gs62p2b (seed 3 #2, restarted from state 18 after a crash) | 16.72 | 18.25 | 1.092 | 1.260 | |

Findings. Seeds 2 and 3 independently reached the same family (mirror images, Δp equal to 0.03): a straight-through
forward path and a reverse path deflected by a wall ramp into a loop around the obstacle, the closest thing to a
Tesla-valve mechanism seen here. It is repeatable but ranks below gsp1 (1.25 to 1.26 against 1.307). The three seeds
therefore do not agree on one optimum: four distinct families lie between 1.25 and 1.31 mid-lead. gsp1 remains the
best found; the claim supported is "best of three independent global searches", with seeds 2 and 3 unconverged.

### I/ν = 120 with the mid-lead objective (`re120_chain.sh`, 2026-11-23/24)

Both families re-optimized at I/ν = 120 with probe = 0.5 (default relative budget, clearance 0.1, no overhang, stop 2e-4).

| run | start | final state | Δp forward | Δp reverse | D contacts | D mid-lead | ended by |
|---|---|---|---|---|---|---|---|
| re120s | (contact objective) | 75 | 52.14 | 67.14 | 1.288 | 1.399 | plateau 1e-3 |
| r120p | re120s state 75 | 180 | 45.54 | 57.10 | 1.254 | 1.556 | batch cap (mean abs ΔJ 2.6e-4, still creeping) |
| g120 | gsp1 state 90 (I/ν = 60) | 135 | 43.22 | 55.30 | 1.279 | 1.669 | converged 2e-4 |

Both cold-reproducible. The global-search design keeps and widens its lead with current: +0.03 at I/ν = 60, +0.11 at
120. Its shape moved toward the reference family (obstacle R0 0.12 to 0.16, nearly closing the upper passage, 90% of
the forward current below it) while keeping the hook and the offset chamber. Switching the objective alone lifted the
reference family's mid-lead D from 1.399 to 1.556 at the cost of contact D (1.288 to 1.254). The mid-lead ratio
depends on probe position (probes 0.5 from each contact here); more than half of the contact Δp is reciprocal lead
resistance.

### Checks of g120: finer mesh and current sweep (`g120_checks.sh`, `re_eval_probe.jl`, 2026-11-24)

Cold solves of the fixed g120 shape (state 135).

| mesh, I/ν = 120 | Δp forward | Δp reverse | D contacts | D mid-lead |
|---|---|---|---|---|
| 160×80 | 43.22 | 55.30 | 1.279 | 1.669 |
| 200×100 | 37.93 | 49.14 | 1.296 | 1.683 |
| 240×120 | 34.62 | 45.11 | 1.303 | 1.673 |

| I/ν, 160×80 | Δp forward | Δp reverse | D contacts | D mid-lead |
|---|---|---|---|---|
| 40 | 11.90 | 12.28 | 1.032 | 1.080 |
| 60 | 18.80 | 20.54 | 1.092 | 1.226 |
| 80 | 26.29 | 30.45 | 1.158 | 1.385 |
| 100 | 34.40 | 42.04 | 1.222 | 1.537 |
| 120 | 43.22 | 55.30 | 1.279 | 1.669 |
| 140 | 52.82 | 70.16 | 1.328 | 1.768 |
| 160 | 63.29 | 86.54 | 1.367 | 1.831 |
| 180 | 74.70 | 104.35 | 1.397 | 1.863 |
| 200 | 87.06 | 123.54 | 1.419 | 1.873 |

Mid-lead D is mesh-stable to about 0.01 (contact drops again fall about 20%). Steady solutions exist from a cold start
at every current up to 200; the mid-lead D rises monotonically and flattens near 1.87. At I/ν = 60 this shape gives
1.226, below gsp1 (1.307), so the best shape does depend on the design current. Steady existence says nothing about
stability: above some current the real flow may be unsteady, which this solver cannot detect.

### Maximum D against current (`re_curve.sh`, `re_curve2.sh`, `re_curve_figure.jl`, 2026-11-26)

The design was re-optimized for mid-lead D at each current, same fabricable setup (clearance 0.1, 160×80,
stop rule mean |ΔJ| < 2e-4). Two routes: from gsp1 (I/ν = 60) upward to 80, 100 and downward to 50, 40, 30, 20, 10,
each run starting from its neighbor (tags rc…); and from g120 downward to 100, 80 (tags rd…). All results are
cold-reproducible.

| I/ν | run | Δp forward | Δp reverse | D contacts | D mid-lead |
|---|---|---|---|---|---|
| 10 | rc010 | 2.594 | 2.606 | 1.005 | 1.014 |
| 20 | rc020 | 5.313 | 5.438 | 1.024 | 1.070 |
| 30 | rc030 | 8.220 | 8.632 | 1.050 | 1.141 |
| 40 | rc040 | 11.312 | 12.189 | 1.078 | 1.206 |
| 50 | rc050 | 14.628 | 16.144 | 1.104 | 1.260 |
| 60 | gsp1 | 18.12 | 20.45 | 1.128 | 1.307 |
| 80 | rc080 (from below) | 25.692 | 30.184 | 1.175 | 1.385 |
| 80 | rd080 (from above) | 25.964 | 30.762 | 1.185 | 1.437 |
| 100 | rc100 (from below) | 34.051 | 41.394 | 1.216 | 1.443 |
| 100 | rd100 (from above) | 34.302 | 42.279 | 1.233 | 1.548 |
| 120 | g120 | 43.22 | 55.30 | 1.279 | 1.669 |

Figure: `results/re_curve/re_curve.png` (best run at each current, with the shapes).

- Maximum mid-lead D rises smoothly and nearly linearly with current, from 1.01 at I/ν = 10 to 1.67 at 120.
  Rectification is an inertial effect: it vanishes as the flow becomes linear.
- The shape evolves gradually within a family: the obstacle grows (R0 about 0.04 at 10 to 0.16 at 120) and moves
  from the chamber center toward the inlet side; the upper wall lowers on the inlet side so the obstacle nearly
  seals the top passage.
- There are two families. The low-current family (gsp1 and below) has a lower wall that slopes down gradually from
  the inlet; the high-current family (g120, rd100, rd080) has a lower wall that drops at once at the inlet. The
  route from below stays in the first family and is worse at 80 and 100 (1.385, 1.443 against 1.437, 1.548), so
  the gradient optimizer does not cross between them by itself.
- Caveats: the runs at 10, 20, 30 met the stop rule after one batch while still creeping up by about 2e-4 per
  iteration, so those values are slight underestimates; each point is the best of at most two routes, not a
  proven optimum.

Follow-up (`re_curve3.sh`): the high-current family continued downward from rd080. All cold-reproducible.

| I/ν | run | Δp forward | Δp reverse | D contacts | D mid-lead | low-current family |
|---|---|---|---|---|---|---|
| 60 | rd060 | 18.325 | 20.674 | 1.128 | 1.313 | 1.307 (gsp1) |
| 50 | rd050 | 14.727 | 16.186 | 1.099 | 1.250 | 1.260 (rc050) |
| 40 | rd040 | 11.358 | 12.171 | 1.072 | 1.189 | 1.206 (rc040) |

The two families cross near I/ν = 60, where they tie within the mesh uncertainty (about 0.005). Below 60 the
gradual lower wall is better, above 60 the abrupt one, and the gap widens with current (0.05 at 80, 0.10 at 100).
The curve of maximum D in the figure is unchanged.

## Shifted inlet and outlet leads (`leadshift=`, `leadfix=`, `ductbound=`, `leadshift_chain.sh`, 2026-11-27/28)

Mentor's suggestion: let the inlet and outlet sit at different heights. The shape vector can carry two extra
trailing parameters, the vertical offsets of the two lead centerlines (`ElectronHydro.LEADSHIFT`); vectors without
them mean zero offsets, so earlier states load unchanged. The mid-lead probes follow the leads. Adjoint against
finite differences (`check_grad_lead.jl`): 2e-4 relative error on the two offsets, 1e-5 or better on the rest.

**Grid artifact.** Continuous optimization of the offsets failed: a lead lying between grid lines has a slightly
different effective width in the Brinkman discretization, and D oscillates by about 1% with a period of exactly
one cell (scan at 80×40, default shape, I/ν = 30: contact D between 1.000 and 1.013). The gradient is correct but
follows this artifact. So the offsets are held at whole-cell values (`leadfix=yin,yout`) and the other 47
parameters are re-optimized at each value, starting from the neighboring offset. Because the chamber is free only
the relative offset matters; the inlet stays at 0.

**Results**, I/ν = 60, from gsp1 (mid-lead D 1.307), forward budget 23.56, all cold-reproducible at 160×80:

| outlet offset | run | Δp forward | Δp reverse | D contacts | D mid-lead |
|---|---|---|---|---|---|
| +0.1 | lo60p10 | 18.343 | 20.854 | 1.137 | 1.317 |
| +0.2 | lo60p20 | 18.542 | 21.123 | 1.139 | 1.313 |
| +0.3 | lo60p30 | 18.621 | 21.226 | 1.140 | 1.311 |
| +0.4 | lo60p40 | 18.404 | 21.016 | 1.142 | 1.321 |
| +0.5 | lo60p50 | 18.280 | 20.922 | 1.145 | 1.332 |
| −0.1 | lo60m10 | 18.117 | 20.317 | 1.121 | 1.293 |
| −0.2 | lo60m20 | 21.263 | 26.676 | 1.255 | 1.466 |
| −0.3 | lo60m30 | 23.740 | 30.897 | 1.302 | 1.481 |
| −0.1, no throat | ld60m10 | 17.981 | 20.110 | 1.118 | 1.289 |
| −0.2, no throat | ld60m20 | 17.871 | 19.773 | 1.106 | 1.264 |
| −0.3, no throat | ld60m30 | 17.766 | 19.747 | 1.111 | 1.282 |

At −0.4 the starting shape (the −0.3 result with the outlet moved) has no steady forward solution, in both versions.

- In lo60m20 and lo60m30 the lower wall rises into the mouth of the outlet lead and narrows it to about half the
  lead width. The wall bounds (lower wall below −0.2) were written for centered leads and do not prevent this once
  the outlet is lowered. In reverse the throat sends a jet at the obstacle, which splits it (72% below, 28% above)
  and drives two large recirculation zones.
- With `ductbound=1` (wall control points kept outside the straight duct joining the leads, so no throat narrower
  than the lead) the downward shifts give 1.26 to 1.29, below the centered design. Upward shifts give at most 1.33.
  So the offset alone is worth about 0.02; the gain to 1.47 comes from the asymmetric throat.
- Mesh check of mid-lead D (160, 200, 240 cells across): lo60m20 1.466, 1.478, 1.476; lo60m30 1.481, no steady
  solution, 1.511. lo60m20 is the robust one.
- The adjoint refinement diverged for these geometries; `adjoint_sensitivity` now falls back to `lu(K)'`, under
  the same 1e-9 residual check.

Figure: `results/leadshift/offset_curve.png`; design figure `results/leadshift/lo60m20_obstacle_figure.png`.

## Smoothing test on gsp1 and reduced-parameter runs (`smooth_test.jl`, `smooth_chain.sh`, 2026-12-02)

Question: do the sharp features of the optimized shapes carry D, or are they decoration? Test: smooth gsp1
(state 90, I/ν = 60, 160×80) in graded steps with no re-optimization and re-solve cold. Walls: 1-2-1 filter
on the control points with the lead lips as fixed neighbors. Obstacle: Fourier harmonics scaled.

| variant | Δp fwd | Δp rev | D contacts | D mid-lead |
|---|---|---|---|---|
| as optimized | 18.123 | 20.451 | 1.128 | 1.307 |
| walls smoothed ×1 | 17.923 | 19.486 | 1.087 | 1.215 |
| walls smoothed ×2 | 17.896 | 19.104 | 1.068 | 1.168 |
| walls smoothed ×4 | 17.890 | 18.934 | 1.058 | 1.147 |
| walls smoothed ×8 | 17.936 | 18.780 | 1.047 | 1.119 |
| obstacle harmonics halved | 17.824 | 19.128 | 1.073 | 1.184 |
| obstacle a plain circle | 17.379 | 17.836 | 1.026 | 1.070 |
| walls ×4, harmonics halved | 17.558 | 18.260 | 1.040 | 1.105 |
| walls ×8, plain circle | 17.080 | 17.259 | 1.011 | 1.030 |

Reading: D falls steadily with smoothing, almost entirely through the reverse Δp; the obstacle's tail is the
single most important feature (circle alone: 77% of D − 1 lost). Caveats: the 1-2-1 filter on 10 control points
also shrinks the chamber, not only rounds corners, and a design at an optimum loses under any perturbation, so
this shows the detail matters for this design, not that sharp features are required in general.

Reduced-parameter runs from the default start (same settings as gsp1 otherwise), cold-reproducible:

| run | ncp | nharm | parameters | Δp fwd | Δp rev | D contacts | D mid-lead |
|---|---|---|---|---|---|---|---|
| sm4h1 | 4 | 1 | 21 | 17.990 | 19.602 | 1.090 | 1.212 |
| sm3h1 | 3 | 1 | 17 | 17.901 | 19.158 | 1.070 | 1.179 |

Figures and states: `results/smooth_test/`.

sm6h1 (ncp 6, nharm 1, 29 parameters) lost the steady branch at iteration 58 and stopped: state 52, Δp 17.822/18.988,
D 1.065 contacts, 1.160 mid-lead. A stalled run, not a converged point of the parameter-count series.

## Lead offset present from the start (`fromscratch_offset.sh`, 2026-12-03)

The offset legs above all started from gsp1 (optimized without offset), so the local search mostly kept that design.
Here the optimization starts from the default chamber with the outlet already shifted (inlet 0, `ductbound=1`,
budget 23.56, I/ν = 60, 160×80, cold-reproducible):

| run | outlet offset | state | Δp fwd | Δp rev | D contacts | D mid-lead | warm-started leg for comparison |
|---|---|---|---|---|---|---|---|
| fs60p50 | +0.5 | 180 | 19.601 | 23.269 | 1.187 | 1.376 | 1.332 (from gsp1, lo60p50) |
| fs60m20 | −0.2 | 120 | 18.863 | 21.075 | 1.117 | 1.263 | 1.264 (ld60m20) |

The default start without offset reaches about 1.23 to 1.25, so +0.5 from the start is worth about +0.13, and
fs60p50 is the best I/ν = 60 design without a throat narrower than the lead (gsp1: 1.307). Shape: S-bend, the
stream passes under a small obstacle with a tail and turns up into the raised outlet; reverse flow enters as a
jet along the outlet's lower wall and hits the obstacle's tail (79% below, 21% above). Not yet mesh-checked.
Figures and states: `results/fromscratch_offset/`.

## Global search with the outlet offset as a search variable (`global_offset_chain.sh`, 2026-12-03)

`OFFSET=1` adds the outlet offset (−0.5 to +0.5, steps of 0.05) as gene 18 of the global search; population 40,
12 generations, 520 solves, about 6 h, peak RSS 2.26 GB. The top 3 all have the outlet raised. Each was polished
with Adam at its own fixed offset (inlet 0, `ductbound=1`, budget 23.56, I/ν = 60, 160×80, cold-reproducible):

| run | outlet offset | state | Δp fwd | Δp rev | D contacts | D mid-lead |
|---|---|---|---|---|---|---|
| gsop1 | +0.20 | 60 | 16.787 | 18.543 | 1.105 | 1.298 |
| gsop2 | +0.50 | 75 | 17.639 | 20.149 | 1.142 | 1.345 |
| gsop3 | +0.35 | 75 | 16.822 | 18.532 | 1.102 | 1.289 |

None beats fs60p50 (1.376, default start, outlet +0.5). gsop2 is a different shape at the same offset: forward,
all the current passes below the obstacle (103% below, a weak back-flow above); reverse, the outlet jet hits the
obstacle and splits 52% above, 48% below. The polish runs stopped on the 2e-4 criterion after 60 to 75 iterations
with forward Δp well under the budget (fs60p50 ran 180), so they may be under-converged. Not mesh-checked.
Figures and states: `results/global_offset/`.

## Convergence campaign (`convergence_queue.sh`, 2026-12-04 to 2026-12-08)

Twelve runs, one at a time, about 3.7 days on the 8 GB M1 (including about 12 h asleep). Mid-lead D (probes at
x = 0.5, 3.5), cold-reproducible states, stop: mean |ΔJ| < 2e-4 at step 0.008, then < 5e-5 at step 0.003.
I/ν = 60 runs have the outlet at +0.5 (`leadfix=0,0.5 ductbound=1`, budget 23.56); I/ν = 120 runs have no offset
(budget 56.97). Full log: `results/convergence/queue.log`; figure: `results/convergence/convergence.png`.

**Optimizer.** fs60p50 had stopped on the batch cap: continued, 1.376 → 1.425 (cv60p47, state 315). g120 was
converged: 1.669 → 1.677 (cv120p47, state 195).

**Mesh, one fixed design** (D mid-lead at 80×40 / 120×60 / 160×80 / 240×120; 320×160 does not fit in 8 GB:
5.65 GB and full swap, killed):

| design | params | 80 | 120 | 160 | 240 | 160 → 240 |
|---|---|---|---|---|---|---|
| cv60p47 | 47 | 1.280 | 1.383 | 1.425 | 1.425 | +0.03% |
| cv60p87 | 87 | 1.287 | 1.382 | 1.421 | 1.412 | −0.7% |
| lad61 | 61 | 1.325 | 1.425 | 1.467 | 1.474 | +0.5% |
| cv120p47 | 47 | 1.425 | 1.616 | 1.677 | 1.684 | +0.45% |
| cv120p87 | 87 | 1.466 | 1.703 | 1.812 | 1.833 | +1.2% |
| cv120p163 | 163 | 1.480 | 1.761 | 1.885 | 1.928 | +2.2% |

Doublings: 80 → 160 changes D by 11 to 27%, 120 → 240 by 2 to 9.5%. Contact Δp and contact D are not mesh-converged
(e.g. cv60p47 Δp fwd 20.08 → 16.00, D 1.218 → 1.244 from 160 to 240). Designs with more parameters are more
mesh-sensitive.

**Mesh, re-optimized on 240×120** (47 parameters, from the 160×80 optimum): I/ν = 60: 1.425 → 1.461 (+2.5%;
back on 160×80: 1.437). I/ν = 120: 1.684 → 1.733 (+2.9%; back on 160×80: 1.682). The optimizer tunes to its
mesh at the 2 to 3% level.

**Parameter count** (nested starts through `refine_state.jl`, exact knot insertion ncp → 2ncp − 1; 160×80):

| I/ν | params (nharm, ncp) | Δp fwd | Δp rev | D contacts | D mid-lead | D mid-lead at 240×120 |
|---|---|---|---|---|---|---|
| 120 | 47 (2, 10) | 43.242 | 55.376 | 1.281 | 1.677 | 1.684 |
| 120 | 87 (4, 19) | 43.755 | 58.664 | 1.341 | 1.812 | 1.833 |
| 120 | 163 (6, 37) | 44.662 | 61.435 | 1.376 | 1.885 | 1.928 |
| 60 | 21 (1, 4) | 20.238 | 23.683 | 1.170 | 1.304 | 1.307 |
| 60 | 35 (2, 7) | 20.710 | 25.714 | 1.242 | 1.439 | 1.446 |
| 60 | 47 (2, 10), separate run | 20.075 | 24.442 | 1.218 | 1.425 | 1.425 |
| 60 | 61 (3, 13) | 19.507 | 23.932 | 1.227 | 1.467 | 1.474 |
| 60 | 87 (4, 19) | 19.076 | 22.739 | 1.192 | 1.421 | 1.412 |
| 60 | 111 (4, 25) | 18.817 | 22.156 | 1.177 | 1.391 | 1.386 |
| 60 | 163 (6, 37) | 18.842 | 22.081 | 1.172 | 1.388 | 1.383 |

I/ν = 120 is not converged in parameter count: +8.1% then +4.0% per near-doubling. I/ν = 60 plateaus at 1.42 to
1.47 for 35 to 61 parameters. The I/ν = 60 rows at 87, 111, 163 are not fair tests: the `ductbound` rule is
indexed by control point and tightens as ncp grows, so the refined start is projected off the previous optimum
(D right after hand-over 1.346, 1.308, 1.055) and the local search does not recover. A fix is to make the duct
bound geometric (on the sampled wall) rather than per control point. cv120p163 also started lower (1.649) but
ended higher.

## Light smoothing of the converged designs (`LIGHT=1 smooth_test.jl`, 2026-12-08)

Same procedure as the gsp1 smoothing test (1-2-1 filter on wall control points with fixed lips, obstacle harmonics
scaled, no re-optimization, cold solves, 160×80), with a lighter case set. Mid-lead D:

| case | lad61 (I/ν 60, 61 params) | cv60p47 (I/ν 60, 47 params) | cv120p47 (I/ν 120, 47 params) |
|---|---|---|---|
| as optimized | 1.467 | 1.425 | 1.677 |
| walls ×1 | 1.444 | 1.275 | 1.541 |
| walls ×2 | 1.416 | 1.198 | 1.421 |
| harmonics ×0.75 | 1.398 | 1.345 | 1.416 |
| harmonics ×0.5 | 1.309 | 1.248 | 1.229 |
| walls ×1, harmonics ×0.75 | 1.380 | 1.190 | 1.343 |
| walls ×1, harmonics ×0.5 | 1.292 | 1.115 | 1.196 |
| walls ×2, harmonics ×0.75 | 1.353 | 1.130 | no steady solution |
| walls ×2, harmonics ×0.5 | 1.271 | 1.069 | no steady solution |

lad61 tolerates wall smoothing (two passes cost 3.5%: Δp 19.068/22.797, contacts 1.196); the others do not. In
all three the obstacle tail carries a large share of D. Raw Δp for every case: `results/smooth_light/*.log`.
