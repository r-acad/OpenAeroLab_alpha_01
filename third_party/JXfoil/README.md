# JXfoil

`JXfoil` is a Julia reimplementation of the core inviscid XFoil workflow:

- Airfoil loading from coordinate files
- NACA 4-digit geometry generation
- 2D XFoil-style node-based linear-vorticity inviscid panel solve
- XFoil polar parsing and cross-validation harness
- Viscous closure scaffolding (ported correlations from `xblsys.f`)
- BL interval residual scaffolding (`BLDIF`-style residuals for similarity/laminar/turbulent/wake)
- First Julia viscous marching solver (interval Newton solve on each surface using inviscid `Cp -> Ue`)
- Quasi-coupled viscous iteration with displacement-thickness feedback to edge-velocity profiles
- Coupled XFoil-style VISCAL Newton solver with wake coupling
- Transition-interval coupling with a TRDIF-inspired mixed residual solve (and split-march fallback), plus `DAMPL2` support in amplification-rate setup
- Algorithmic force/moment integration using an XFoil `CLCALC`-style pressure integration form
- Algorithmic viscous drag assembly from BL skin-friction integration and Squire-Young wake extrapolation form
- XFoil viscous-state dump parsing plus Julia-vs-XFoil internal BL state comparison coverage
- Transition location reported directly from marched BL transition solve (`xtr=1.0` if no trip)
- Public viscous/coupled result structs include solver provenance so exact-solver fallback selections are explicit when a case does not converge cleanly, parity output now flags XFoil-nonconverged / Julia-converged cases as the ideal outcome instead of treating them as bug targets, and detailed validation now marks XFoil public-output artifacts as `XF-PUB-ROUND(...)` / `XF-PUB-TRUNC(...)` instead of treating them as solver mismatches
- Solver entry points accept `xfoil_load_normalize_digits` when parity work needs Julia to mimic XFoil's text-file `LOAD` precision before repaneling
- `Pkg.test()` now supports a fast tier via `JXFOIL_TEST_TIER=fast`, so CI can keep PR coverage quick while reserving the heaviest parity/state-comparison blocks for nightly runs

Current status:
- Automated cross-validation runs both `build/bin/xfoil.exe` and the Julia solver.
- Public `solve_viscous_case` and `solve_coupled_case` now both default to the exact wake-coupled VISCAL solver path.
- First viscous baseline case is automated through XFoil (`e387`, `Re=100k`, `alpha=5`) with tolerance checks.
- Julia viscous mode predicts `CL/CD/CM` plus transition `xtr` directly from marched BL states with no post-fit parity calibration.
- The coupled `solve_coupled_case_viscal` path now matches XFoil to near dump-level precision on the exact VISCAL parity suite.
- `CL/CM` are integrated from pressure using an XFoil `CLCALC`-style expression on the node-based linear-vorticity solve.
- `CD` uses BL skin-friction integration plus XFoil-style wake-coupled Squire-Young extrapolation from the converged BL/wake state.
- Public inviscid, viscous, and viscous polar outputs are now at near-executable parity on the bundled validation suites; the remaining meaningful non-parity is concentrated in flagged frontier cases where XFoil itself is unhealthy rather than the default exact-coupled public solver.

Since 28 December 2026 the default boundary-layer equations are no longer XFOIL's (see [The boundary-layer equations](#the-boundary-layer-equations)). Everything said here about parity with XFOIL, and every comparison with XFOIL below, holds with `model = BLModelParams(equations = :xfoil)`.

Latest validated parity snapshot (2026-03-29):
- Full validation status: `PASS`
- Inviscid default suite: max `|dCL| = 4.7e-5`, max `|dCM| = 4.9e-5`
- Inviscid extended suite: max `|dCL| = 4.7e-5`, max `|dCM| = 4.9e-5`
- Viscous comparison default: max `|dCL| = 4.5e-5`, max `|dCD| = 4.0e-6`, max `|dCM| = 3.5e-5`
- Viscous comparison extended: max `|dCL| = 4.5e-5`, max `|dCD| = 5.0e-6`, max `|dCM| = 4.0e-5`
- Viscous comparison coupled: max `|dCL| = 4.5e-5`, max `|dCD| = 4.0e-6`, max `|dCM| = 3.5e-5`
- Viscous comparison coupled extended: max `|dCL| = 4.5e-5`, max `|dCD| = 5.0e-6`, max `|dCM| = 4.0e-5`
- Polar sweep validation: max `rmse(dCL) = 3.4e-5`, max `dCL = 4.7e-5`, max `rmse(dCD) = 4.0e-6`
- Last full extreme parity report: Julia converged on `158/158` cases, including `112/112` healthy XFoil references and `46/46` frontier cases; `41` cases are explicitly flagged `IDEAL-XF-NCV`, and `XF-NCV/JX-BEST` is now `0`
- The extreme harness has since been expanded with harsher low-`Ncrit` and flap corners, plus frontier sanity scoring and machine-readable summaries; the larger matrix is intended to be tracked by the nightly CI lane
- Report: `JXfoil/reports/VALIDATION_REPORT.md`

## Run

1. Build headless XFoil executable from repo root:

```powershell
powershell -ExecutionPolicy Bypass -File tools/build_xfoil_headless.ps1
```

2. Run Julia tests/regression:

```powershell
julia --project=JXfoil -e "using Pkg; Pkg.test()"
```

3. Run the fast validation lane used by PR CI:

```powershell
julia --project=JXfoil JXfoil/scripts/run_fast_validation.jl
```

4. Or run only regression comparison:

```powershell
julia --project=JXfoil JXfoil/scripts/run_regression.jl
```

5. Run viscous baseline check:

```powershell
julia --project=JXfoil JXfoil/scripts/run_viscous_baseline.jl
```

6. Run viscous Julia-vs-XFoil comparison suite:

```powershell
julia --project=JXfoil JXfoil/scripts/run_viscous_comparison.jl
```

7. Run full validation and generate report:

```powershell
julia --project=JXfoil JXfoil/scripts/run_full_validation.jl
```

Report path:

- `JXfoil/reports/VALIDATION_REPORT.md`
- `JXfoil/reports/VALIDATION_SUMMARY.json`
- `JXfoil/reports/VALIDATION_SUMMARY.tsv`

## Forced transition

The viscous solves take XFOIL's `XTR` as two keywords, `xtr_top` and `xtr_bot`: the chordwise position x/c of a transition strip on the upper and on the lower surface (1, the default, means no strip). Transition then takes place at the strip, or earlier where the e^N criterion is reached first.

```julia
using JXfoil
af = naca4_airfoil(12)
solve_coupled_case_viscal(af, 4.0; reynolds = 3e6, xtr_top = 0.05, xtr_bot = 0.05)     # tripped on both surfaces
solve_coupled_polar_viscal(af, 0.0:2.0:8.0; reynolds = 3e6, xtr_top = 0.3)              # a strip on the upper surface only
```

Notes:

- **Against XFOIL.** On 48 points (three sections, Reynolds numbers from 5e5 to 6e6, strips from 0.005 to 0.92 of the chord) lift, drag and moment agree with the XFOIL executable to its printed digits: at most 0.0002 in C_L and 0.00001 in C_D.
- **Without strips nothing changes.** The results are the same, bit for bit, as before the keywords existed.
- **A strip close to the stagnation point.** Where the stagnation point has passed the strip, that surface has free transition, as in XFOIL. Where the strip lies between the stagnation point and the first boundary-layer station, XFOIL does not force transition (it leaves the surface laminar, or ends in NaN); JXfoil forces it in the first interval, so that a tripped polar stays continuous. For a fully turbulent comparison put the strips at about 0.05 of the chord, not at the very nose.
- **Derivatives.** `viscal_derivatives` takes the same two keywords; the strips stay at their x/c as the shape changes.
- **A lower-level route.** `with_forced_transition(flow, xtr_top, xtr_bot)` returns a copy of a `BLFlowParams` that carries the strips, for the `flow` keyword of the solves.
- **Tests:** in `test/runtests.jl`.

## Mach number

The solves take XFOIL's `MACH` as the keyword `mach`: the free-stream Mach number, from 0 (the default, incompressible) to below 1. It is XFOIL's Karman-Tsien compressibility correction, applied to the pressures, to the forces and inside the boundary layer.

```julia
using JXfoil
af = naca4_airfoil(12)
solve_inviscid_case(af, 2.0; mach = 0.5)                                        # inviscid pressures and forces
solve_coupled_case_viscal(af, 2.0; reynolds = 3e6, mach = 0.5)                  # viscous, one incidence
solve_coupled_polar_viscal(af, 0.0:1.0:6.0; reynolds = 3e6, mach = 0.5, xtr_top = 0.05, xtr_bot = 0.05)
minimum(solve_inviscid_case(af, 2.0; mach = 0.5).cp) > sonic_cp(0.5)            # true: the flow is subsonic everywhere
```

Notes:

- **Where it holds.** The correction is for subsonic flow without shocks. `sonic_cp(mach)` gives the pressure coefficient at which the local flow becomes sonic (the value XFOIL prints after `MACH`); a surface Cp below it means supersonic flow on the section, and from there on the numbers still equal XFOIL's but neither code describes the flow.
- **Against XFOIL.** Inviscid: on 27 points (three sections, Mach 0.3, 0.5, 0.7) C_L and C_m equal the XFOIL executable's printed digits, and the surface Cp agrees to the 5 digits XFOIL writes. Viscous: on 38 points (three sections, Mach 0.2 to 0.7, Reynolds numbers 5e5 to 6e6, with and without strips) the largest differences are 0.0002 in C_L and below 0.00001 in C_D and C_m. One more point of that set landed on a neighbouring solution: see "Two solutions" below.
- **Without the keyword nothing changes.** At `mach = 0` the results are the same, bit for bit, as before the keyword existed.
- **The viscosity law.** XFOIL's boundary-layer equations carry a constant of Sutherland's law (HVRAT), but the XFOIL program never sets it in its solver, only in its plotting routines, so it computes with a viscosity proportional to the square root of the temperature. The `mach` keyword does the same (`XFOIL_HVRAT = 0`), because agreement with the program is the purpose. To use another value, build the flow record yourself, `JXfoil._xfoil_bl_flow_params(reynolds; minf = mach, hvrat = 0.35)`, and pass it by the `flow` keyword instead of `mach`. The effect is small: at Mach 0.7 it moves transition by about 0.002 of the chord.
- **Strongly supercritical starts.** Far above the sonic limit a cold start can pass through states where XFOIL's formulas have no value (a shape parameter below 1, an edge speed beyond the limiting speed of the gas). XFOIL returns NaN there and recovers or fails. JXfoil uses the amplification rate of a shape parameter of 1.05 and holds the edge speed just below the limit, so that the iteration can go on; a result whose final edge speed sits at that limit is returned as not converged with status `:edge_speed_limit`. A polar that climbs in small steps can converge where JXfoil's cold start does not (NACA 0012, Mach 0.7, 5.5 deg: the polar equals XFOIL to its printed digits, the cold start is returned as not converged; XFOIL's cold start converges there).
- **Two solutions.** Where transition sits at the edge of a boundary-layer station over a laminar separation, the equations have two neighbouring solutions with transition one station apart, and a polar step can land on either. Seen once in the comparison: the 9 % tunnel section at Mach 0.5, Re 3e6, stepped from 0 straight to 2 deg gave C_L 0.5197 where XFOIL, a cold start and smaller steps all give 0.5251. Smaller incidence steps avoid it. This behaviour of the stepped start is not particular to the Mach number.
- **Derivatives.** `solve_inviscid_case` with duals and `viscal_derivatives` take the same keyword (the Mach number itself is not a differentiation variable). With strips the viscous derivatives agree with fine scans to 0.5 % (Mach 0.5 and 0.7), and the inviscid ones with central differences to 1e-5. With free transition they do too (checked at Mach 0.5), except at isolated incidences where transition sits at a station edge and XFOIL's own iteration does not settle (NACA 0012, Re 3e6, Mach 0.5, 4.00 deg): there the restart reports a `cl_mismatch` near 1e-4 where 1e-7 is usual, and the derivative should not be used.
- **Tests:** in `test/runtests.jl`.

## Which answer: the check

Near the stall, and where a laminar bubble is about to burst, the coupled equations can have more than one solution, and a single solve may land on the wrong one. The keyword `check` of `solve_coupled_case_viscal` and `solve_coupled_polar_viscal` says how much is spent on finding out:

- `check = :disagreement` (default): one solve from rest and one from the solution a degree nearer to zero (in a polar, the point before). Where they give the same lift (0.001) and drag (1 %), and the lift has not dropped suddenly since the neighbour, that is the answer. Elsewhere the solver walks from the neighbour to the angle in steps of 0.25 degrees, then 0.125, and takes the answer that two of the solves share. Only where the walk is lost does it climb from zero.
- `check = :always`: the climb from zero at every point, the only way before 28 December 2026.
- `check = :never`: one solve, from `continuation_seed` if given. Quick, but near the stall it can be wrong.

On the free polars of seven sections (144 points) the default takes 98 s and the climb 1019 s. The two differ at 5 points; at 2 of them the climb does not converge, and at the others the default's answer lies on the line of its neighbours and the climb's does not.

## The boundary-layer equations

`BLModelParams()`, the default, takes XFOIL's equations with three published changes, made for thick sections and for the approach to the stall: RFOIL's equilibrium locus (A = 6.75, B = 0.83) and shear-lag function (van Rooij, IW-96087R, TU Delft, 1996), and a correction of the drag read at the end of the wake (Ramanujam, Ozdemir and Hoeijmakers, J. Aircraft 53(6), 2016). `BLModelParams(equations = :xfoil)` gives XFOIL's own:

```julia
solve_coupled_polar_viscal(af, 0.0:1.0:18.0; reynolds = 3e6, model = BLModelParams(equations = :xfoil))
```

Against measurements that had no part in choosing the changes (twelve NACA sections of 9 to 21 % thickness from NACA Report 824, each at about 3 and 6 million, smooth, N = 9; 24 cases), error of the calculation in per cent:

| | XFOIL's equations | the default |
|---|---|---|
| Largest lift: mean error | +20.9 | +9.4 |
| Largest lift: mean size of the error | 20.9 | 10.0 |
| Largest lift: range of the error | +2 to +41 | -5 to +25 |
| Cases within 10 % of the measured largest lift | 4 | 13 |
| Angle of the largest lift: mean error, degrees | +3.8 | +1.7 |
| Smallest drag: mean error | -13.2 | -2.2 |
| Smallest drag: mean size of the error | 13.2 | 3.9 |

The largest lift is still too high on most sections; it is closer than before, not right. Five degrees or more below the stall the lift changes by less than one per cent on average.

### A closed trailing edge

When the two sides meet at the trailing edge (opening below 0.0001 chord), XFOIL gives too little lift with friction, and the lift climbs with the number of panels. Its last equation then asks for no velocity at a point just inside the corner of the edge. The sources on the body act on that point and are counted. The sources of the wake, which begin at the edge, act on it too, but XFOIL leaves them out: its source code sets that part to zero, with a remark that belongs to an older form of the equation. Without friction there are no wake sources, and nothing is wrong.

Since 2 January 2027 they are counted here (`edge_wake`, on by default, off with `equations = :xfoil`). Lift at 160 panels, 160 panels with a finer edge, and 320 panels; transition fixed at 0.05 chord:

| | as in XFOIL | wake sources counted | edge opened by 0.0001 chord |
|---|---|---|---|
| NACA 0015, 4 degrees, Re 3 million | 0.417, 0.426, 0.430 | 0.440, 0.440, 0.439 | 0.438, 0.440, 0.440 |
| NACA 0012, 4 degrees, Re 3 million | 0.432, 0.436, 0.438 | 0.444, 0.444, 0.444 | 0.443, 0.444, 0.444 |
| Hydrofoil C97, first position, Re 8.2 million | 0.342, 0.387, 0.404 | 0.423, 0.425, 0.428 | 0.432, 0.430, 0.430 |

- **Sections with an open edge are not touched**; neither is anything without friction.
- **Results for closed sections change.** The lift curve turns steeper and its zero moves, so there is more lift at positive load and less at negative. The change grows with the thickness, the camber and the angle of the edge: 1 % on an edge of 4 degrees, 2 to 10 % on NACA 0012 and 0015, 20 to 40 % on 4415 and 23021 with early transition, more on thicker edges. Drag with fixed transition changes by up to 5 % either way. With free transition it can change more (20 % at one setting of C97), because the transition moves with the pressure.
- **Hinge moments change most, and the largest lift rises.** At 4 degrees the moment of a flap hinged at 0.75 chord doubles on a closed NACA 0012 and changes its sign on a closed 4415; both then agree with a slightly open edge. The largest lift rises by 4.5 and 4.9 % on these two sections, although it is already too high on most sections (see above).
- With `equations = :xfoil` the way out is an opening of 0.0002 to 0.0005 chord. This is our own advice.
- **If the solver does not converge**, `solve_coupled_case` may return the values of an older iteration (`provenance.backend` begins with `legacy`). These do not contain `edge_wake` and are not to be used, whatever the edge.

### How many panels

Forty cases were counted with 120 to 480 panels and three panel lengths at the trailing edge (`npan` and `cterat` of `repanel_airfoil`): plain sections, sections with a flap, closed and open edges, transition free and fixed, angles well below the stall. Largest distance of the usual 160 panels, `cterat` 0.15, from the values at 480:

| | lift | drag | lowest pressure coefficient | time |
|---|---|---|---|---|
| 160 panels, 17 plain sections | 0.3 % | 0.8 % | 0.005 | 1 |
| 160 panels, 11 sections with a flap | 1.0 % | 2.7 % | 0.09, too weak at the hinge | 1 |
| 240 panels, sections with a flap | below 1 % | 1.1 % | 0.06 | 2 |
| 480 panels, `cterat` 0.6 | below 1 % | below 1 % | below 0.02 | 20 |

- 160 panels are enough for plain sections. With a flap the suction at the hinge comes out too weak: take 480 panels with `cterat = 0.6` where that pressure decides, as for first vapour in water.
- On a closed edge a last panel shorter than about 0.001 chord need not converge. That happened with 480 panels and `cterat` 1.2 on two of the three closed sections counted, while the other spacings converged and agreed. 160 panels are within 1 % in lift there as well.

## Fixed lift and the types

XFOIL's `CL` command (find the incidence that gives a lift coefficient) and its `TYPE` command (how the Reynolds and Mach numbers follow the lift) are available as two functions and one keyword.

```julia
using JXfoil
af = naca4_airfoil(12)
q = solve_coupled_case_viscal_cl(af, 0.5; reynolds = 3e6)                         # the incidence for C_L = 0.5: q.alpha_deg
solve_coupled_polar_viscal_cl(af, 0.2:0.2:1.0; reynolds = 3e6, mach = 0.3, type = 2)   # a polar at given lift coefficients
solve_coupled_case_viscal(af, 4.0; reynolds = 3e6, mach = 0.3, type = 2)          # a given incidence under type 2
solve_inviscid_case_cl(af, 0.5; mach = 0.5)                                       # inviscid, at a given lift
xfoil_type_conditions(2, 3e6, 0.3, 0.5)                                           # (4.24e6, 0.424): the actual Re and Mach
```

| type | held constant | the case | `reynolds` means | `mach` means |
|------|---------------|----------|------------------|--------------|
| 1 (default) | Re, M | fixed chord and speed, the lift varies | Re | M |
| 2 | Re sqrt(C_L), M sqrt(C_L) | fixed chord and lift, the speed varies (an aircraft in level flight) | Re sqrt(C_L) | M sqrt(C_L) |
| 3 | Re C_L, M | fixed lift and speed, the chord varies | Re C_L | M |

Notes:

- **What comes back.** The usual result: `alpha_deg` holds the incidence found, `reynolds` the actual Reynolds number of the point. `xfoil_type_conditions(type, reynolds, mach, cl)` gives the actual Reynolds and Mach numbers for a lift coefficient.
- **Against XFOIL.** Compared with the XFOIL program on three sections, 40 points: fixed lift and given incidence, types 1 to 3, with and without Mach number and strips. XFOIL itself did not converge on two of them (left out). Inviscid (11 points): every printed digit. Types 2 and 3 at a given incidence (6 points): lift within 0.0001, drag to the printed digits. Fixed lift, viscous (21 points): the incidence within 0.001 degrees of XFOIL's on 15, with drag and transition to XFOIL's printed digits. On the other six the incidences differ by 0.002 to 0.008 degrees, and there the lift hardly changes with incidence, or one lift has two incidences (transition jumping forward lowers the lift as the incidence rises), so each program settles on its own; run at the same incidence, the two programs give the same lift and drag. Two of those six, on a laminar-flow section at Mach numbers far above the method's validity, came back flagged `:cl_not_reached`, 0.0003 and 0.0005 from the lift asked: the solver's lift does not vary smoothly with incidence there.
- **How it is done.** XFOIL carries the lift (or the incidence) as one more unknown of its Newton iteration. JXfoil runs a short secant iteration around its unchanged solves, each started from the one before, and arrives at the same point; a fixed-lift point therefore costs three to five ordinary solves. The lift is matched to `cl_tol = 5e-5`, XFOIL's printed precision; two solves at one point repeat to about 2e-5, so a much smaller tolerance cannot be met.
- **A lift that cannot be reached** (above the maximum lift, or a solve failing on the way) comes back as not converged with status `:cl_not_reached`, holding the closest converged solve. Far above the maximum lift the search first has to come down from the inviscid incidence, through solves in deep stall that are slow; give `alpha_guess` near the stall to avoid them.
- **Zero and negative lift with types 2 and 3.** These types divide by the lift coefficient. Near zero lift XFOIL silently limits the Mach number to 0.99 and the Reynolds number to 100 times its input and carries on; JXfoil throws an error instead, since those limited values describe no operating point.
- **Without the keyword nothing changes.** `type = 1` is the default and gives the same results, bit for bit, as before.
- **Derivatives.** Fixed lift and types 2, 3 take plain numbers. For derivatives, take the incidence found and the actual Reynolds and Mach numbers to `viscal_derivatives`; the derivative is then the one at fixed incidence, Reynolds and Mach number.
- **Tests:** in `test/runtests.jl`.

## Derivatives

JXfoil runs generic over the number type. Give the airfoil coordinates (and, if wanted, the incidence) derivative directions as dual numbers of JXfoil's tag, and every result carries its exact derivatives in all of them at once. These are the complex-step derivatives taken to their limit, without a step size. Plain `Float64` runs are unchanged, bit for bit.

```julia
using JXfoil
af = naca4_airfoil(12); n = length(af.x)
dY = hcat(af.y, 0.01 .* sin.(pi .* clamp.(af.x, 0, 1)))     # directions: thickness scale, a camber mode
afd = dual_airfoil(af, zeros(n, 2), dY; extra = 1)            # a third direction for the incidence
r = solve_inviscid_case(afd, dual_scalar(5.0, 3, 3))
jx_value(r.cl), jx_gradient(r.cl)                              # C_L and dC_L/d(direction)

# viscous: restart a converged solution on duals (the Newton step repeated until the derivative parts settle)
v = solve_coupled_case_viscal(af, 4.0; reynolds = 3e6)
g = viscal_derivatives(afd, dual_scalar(4.0, 3, 3), v; reynolds = 3e6)
jx_gradient(g.cl), g.status
```

Notes:

- **Finite differences are unreliable.** JXfoil reproduces XFOIL's single-precision arithmetic, which leaves noise of order 1e-5 to 1e-4 in C_L, so finite differences of its results are unreliable. The dual derivatives are those of the computation itself. Since 2 January 2027 `viscal_derivatives` takes its derivative step in double precision, whatever the plain solve did (with derivatives by incidence alone a part stays in single precision, 2e-5 of the derivative): the lift changes with thickness by the small difference of two large effects, and single precision lost a few per cent of it, in one case 14 %. In a copy of JXfoil wholly in double precision the derivatives by thickness, camber and incidence agree with central differences to 0.001 % (NACA 0012 and 4412, free and forced transition); the delivered ones agree with that copy to 0.01 %. Steps of 1 % in thickness are no check: such a difference was 0.5 to 128 % off, because transition passes stations or because the lift simply bends. A design step of that size sees the same. The lift returned with the derivatives is the double-precision one, up to 2.2e-4 beside the plain solve's.
- **One kind of derivative at a time.** Section and incidence may carry derivatives together, all directions at once; a derivative inside another one (second derivatives) is refused with an error.
- **Sometimes there is no derivative.** The function first solves again, from the given result and, if need be, from rest. It takes a solution only if the lift is the same and the flow turns turbulent where that solution and the given result have it. Otherwise it returns `NaN` with the status `:resolve_mismatch`. Until 2 January 2027 it did not start from rest and did not look at the transition: it often had no derivative, and sometimes a wrong one: at 1 point of 17 and at 5 of 69 in two samples (NACA 23018 at 13 degrees, Re 6 million: -0.30 by thickness where -0.47 is right).
- **Derivatives are local.** Where the transition point or the stagnation panel moves between stations, the results are piecewise smooth, and the derivatives describe the current piece.
- **Near stall the viscous solution can have several branches.** A very large derivative there indicates a fragile solution, close to a fold.
- **Tests:** in `test/runtests.jl`.

## Plain flap

`deflect_flap(af, xhinge, delta_deg; arc=:xfoil, yhinge=0.5, narc=12, merge=0.0, close=:intersect)` returns the airfoil with a plain flap deflected by `delta_deg` degrees (positive: trailing edge down) about a hinge on the line `x = xhinge`. The `close` keyword (below) selects how the closing side is cut; the `arc` keyword selects the construction on the opening side:

- `arc=:inscribed`: the hinge is the centre of the circle inscribed in the section on the hinge line, touching both surfaces. The control surface's nose is that circle, so the opening side follows it from the tangent point and joins both surfaces without a kink. This is the geometrically consistent choice for a control surface.
- `arc=:tangent`: the control surface as it is built, for a hinge at any height. The control turns as a rigid body and its nose is round about the hinge, touching each surface where the perpendicular from the hinge meets it; the nose's radius of curvature on a side is therefore the hinge's distance from that surface, and `flap_nose(af, xhinge; yhinge)` returns it with the hinge and the points of contact. Here `yhinge` is the share of the two distances that lies below the hinge: 0 on the lower surface, 0.5 the inscribed circle, 1 on the upper surface. Turning carries the nose along itself, so the part that comes into view closes the opening side without a corner. Airfoil Lab's control surfaces and flap studies use it.
- `arc=:xfoil` (default, as XFOIL's GDES FLAP): the hinge at `yhinge` of the local thickness, with an arc from the surface point on the hinge line. That arc is neither inscribed nor tangent to the surfaces: it leaves a corner at each end, 8 and 9 degrees on the NACA 2412 with the hinge at 0.75. Keep it for comparisons with XFOIL.

The `close` keyword selects the cut on the closing side (the lower surface for a positive deflection, the upper for a negative one):

- `close=:legacy` (the default until 29 December 2026; name it to repeat earlier results bit for bit): the surface ahead of the break point is cut with the rotated surface behind it where they cross near the break point, and joined as it is where they do not. With `arc=:xfoil` the crossing usually lies behind the hinge line, out of reach of that search, so the closing side keeps a notch (up to a few 1e-3 chord), and at some deflections the rotated node lands ahead of the hinge line and the outline folds back on itself (examples: XFOIL's 280-node NACA 0012 at 9 to 11 degrees either way, the NACA 65(2)-415 at -3 to -24 degrees, hinge 0.75). The repanelling spline amplifies a fold: on the NACA 65(2)-415 at -5 degrees the inviscid lift at 0 degrees is -0.292 on the folded outline against 0.024 on XFOIL's. With `arc=:inscribed` the crossing is always found.
- `close=:intersect` (default): the whole surface is cut with its rotated image at their crossing nearest the hinge, as XFOIL's GDES FLAP does: the two surface points equally far from the hinge that subtend the deflection (XFOIL's FLAP, in `xgdes.f`, finds them with SSS, in `xgeom.f`). The outline keeps the fixed surface up to the crossing and the rotated surface from it, wherever the crossing lies: aft of the hinge line (small and moderate deflections) the surface nodes between the hinge line and the crossing stay; ahead of it (large deflections) the nodes between the crossing and the hinge line are dropped. On five sections, three hinge positions and twelve deflections up to 30 degrees, this closing side lies within 1.6e-6 (XFOIL's NACA 0012) to 1.2e-4 chord (a 26-point table section) of XFOIL's FLAP outline, and no outline folded in a sweep of -30 to 30 degrees and hinges 0.60 to 0.85. Use it for new work with `arc=:xfoil`. The hinge must lie inside the section, or on the closing surface (the cut is then at the hinge, as in XFOIL). With the hinge beyond the closing surface, or with no crossing at all (deflections near 180 degrees), it throws an `ArgumentError`; beyond the opening surface, or very near the nose (hinge x below about 0.05), its result has no meaning. With `arc=:inscribed` and `merge=0` it gives the legacy outline to rounding; with `merge>0` the legacy split also drops a closing-side node near the tangent point, so at `merge=0.1` the two differ by up to 8e-5 chord on sections of 100 to 280 nodes, 2e-4 on a 57-node table and 8e-4 on a 17-node outline (more at larger `merge`). `merge` leaves out a node that lies within `merge` times its segment length of an inserted point: the closing-side crossing (both arcs, both `close` modes) and, with `arc=:inscribed`, the tangent points. The crossing search skips segment pairs by their distance from the hinge: about 0.02 s at 6000 nodes.

```julia
f = deflect_flap(af, 0.75, -5.0)
```

It accepts dual coordinates (`dual_airfoil`), so derivatives of a flapped solution with respect to the unflapped shape work as above:

```julia
afd = dual_airfoil(af, dX, dY)
r = solve_inviscid_case(deflect_flap(afd, 0.70, 30.0), 5.0)
jx_gradient(r.cl)
```

Near the extreme lift with a large deflection the viscous solution can jump between branches. Panel distributions close to XFOIL's usual 160 panels behave better than very fine ones.

## Flap hinge moment

XFOIL's `FMOM` (with `FNEW`, which sets the hinge): the moment and the force of the surface pressure on the part of the section behind a hinge line, about a hinge point, from a finished inviscid or viscous result.

```julia
using JXfoil
af = naca4_airfoil(12)
r = solve_coupled_case_viscal(af, 4.0; reynolds = 3e6)
h = hinge_moment(r, 0.75)                       # hinge on the line x = 0.75, at mid-thickness
h.moment, h.fx, h.fy                            # per unit span: moment in units of q c^2, force in units of q c
hinge_moment(r, 0.75; y = 0.01)                 # the hinge point given
hinge_moment(r, 0.75; yt = 0.3)                 # 30 % of the way from the lower surface to the upper

f = deflect_flap(af, 0.75, 10.0)                # with a deflected flap: solve the deflected section and
hinge_moment(solve_inviscid_case(f, 2.0), 0.75; y = flap_hinge(af, 0.75)[2])   # take the moment about the flap's own hinge
```

Notes:

- **Sign.** As in XFOIL: positive anticlockwise with the flow from the left, that is, the air raising the trailing edge. This is the opposite of the pitching moment's sign.
- **The hinge point.** `y` gives its height; without it the hinge sits at the fraction `yt` of the way from the lower surface to the upper on the hinge line (default 0.5). `flap_hinge(af, xhinge; arc, yhinge)` returns the hinge that `deflect_flap` uses with the same keywords. The result also holds the two surface points on the hinge line (`top`, `bottom`).
- **Two sums.** `rule = :xfoil` (default) is XFOIL's own sum, line by line, and gives XFOIL's numbers. It is not the integral over the flap: on each surface the panel that holds the hinge line is counted whole and its part behind the hinge line a second time, and the two cuts from the surface to the hinge point are loaded with the pressure of the neighbouring surface. `rule = :surface` is the integral over the outer surface behind the hinge line, counted once, with no pressure on the cuts. On the 14 comparison cases XFOIL's moment is 1 to 17 % larger than the surface integral where the moment is of ordinary size, and further off where the moment itself is small (difference up to 0.0008 q c^2); the x force of XFOIL's sum is mostly the pressure on the cuts. For the moment of the air load on the flap's outer surface use `rule = :surface`; for XFOIL's number use the default.
- **Mach number.** An inviscid result carries its pressures. A viscous result does not record its Mach number: pass the `mach` it was solved with (a wrong value is refused).
- **Against XFOIL.** 14 cases on three sections and on a section with a flap deflected 10 degrees either way (inviscid and viscous, with a Mach number, strips, and the hinge given by height or by fraction of thickness): moment and both forces equal XFOIL's six printed decimals on 11, and differ in the last digit or two on the other three.
- **Derivatives.** An inviscid result solved on duals gives the hinge moment and forces with their derivatives (checked against central differences to 1e-4). Viscous results are plain numbers, so the viscous hinge moment has no derivative yet.
- **Tests:** in `test/runtests.jl`.

## Geometry tools

XFOIL's `GDES` commands that change or measure a section, and the top-level `INTE`, as functions from an airfoil to an airfoil (or to numbers). Each keeps the points it is given, their number and order, as XFOIL does with its buffer airfoil.

| XFOIL | JXfoil |
|---|---|
| `TSET`, `TFAC` | `set_thickness_camber(af; thickness, camber)`, `scale_thickness_camber(af; tfac, cfac)` |
| `HIGH` | `set_highpoints(af; xthickness, xcamber)` |
| `LERA` | `scale_le_radius(af, rfac; blend)`, `le_radius(af)` |
| `TGAP` | `set_te_gap(af, gap; blend)` |
| `UNIT`, `DERO` | `normalize_airfoil(af)`, `derotate_airfoil(af)`, `chord_angle(af)` |
| `ADEG`, `TRAN`, `SCAL` | `rotate_airfoil(af, degrees)`, `translate_airfoil(af, dx, dy)`, `scale_airfoil(af, factor; yfactor, origin)` |
| `CANG`, `BEND` | `corner_angles(af)`, `bending_properties(af)` |
| the geometry panel | `geometry_parameters(af)`, `thickness_camber(af)` |
| `INTE` | `interpolate_airfoils(af0, af1, frac)` |

```julia
using JXfoil
af = naca4_airfoil(4412)
t = thickness_camber(af)                                   # largest thickness and camber and where: t.thickness, t.xthickness, t.camber, t.xcamber
a = set_thickness_camber(af; thickness = 0.10)             # 10 % thick, camber kept
a = set_highpoints(a; xthickness = 0.35, xcamber = 0.45)   # move the positions of the largest thickness and camber
a = scale_le_radius(a, 1.5; blend = 0.2)                   # leading-edge radius times about 1.5, dying out over 0.2 chord
a = set_te_gap(a, 0.004; blend = 0.3)                      # trailing-edge gap of 0.004 chord
g = geometry_parameters(a)                                 # g.chord, g.area, g.le_radius, g.te_angle, g.thickness, g.camber, ...
b = bending_properties(a)                                  # b.area, b.ixx, b.iyy, b.j and the thin-skin values
m = interpolate_airfoils(af, naca4_airfoil(12), 0.3)       # 70 % of the first section, 30 % of the second
```

Notes:

- **Against XFOIL.** 37 cases on four sections (one with a deflected flap), single commands and chains, are compared with the executable: with XFOIL's own tolerance (`tol = 1e-5`, next note) 407 of the 425 numbers XFOIL prints are equal to its digits and the coordinates agree to 6e-7 chord in x and 2.5e-6 in y. The rest is XFOIL's single precision: run on single-precision points, the same functions give its saved y coordinates to 8e-8 (four cases checked).
- **`tol`: the default is not XFOIL's.** Thickness and camber are changed by moving each point with the point opposite it on the other surface, found by Newton's method. XFOIL stops that search at 1e-5 of the outline's length, for some points before a step and for some after one. The ten to twenty points nearest the leading edge, where the surface is steep, are left uneven by 1e-5 to 4e-5 chord from one point to the next. JXfoil's default (`tol = 1e-12`) finds the opposite point to rounding; `tol = 1e-5` on any of these functions reproduces XFOIL.
- **Two measures of thickness and camber, as in XFOIL.** `thickness_camber` measures along y at equal x from the leftmost point, on splined distributions (what `TSET` and `HIGH` print and use); `geometry_parameters` measures normal to the chord line, over the outline's points only (what XFOIL prints after every change). `set_thickness_camber` takes its factors from the first and scales by the second, so a requested camber is met to about 1 % (0.0298 for 0.03 on the NACA 4412), a requested thickness to about 1e-5. A section without camber cannot be given one this way (XFOIL asks; JXfoil refuses).
- **`set_te_gap` on a sharp edge** opens it to `gap` times the cosine of half the trailing-edge angle (0.978 `gap` for an edge of 24 degrees): XFOIL takes the direction of the gap from the two surfaces' tangents without making it a unit vector. Kept. An edge that already has a gap is set exactly.
- **`set_highpoints`** is for a section whose chord line is along x (XFOIL warns beyond one degree); `derotate_airfoil` first if it is not.
- **Derivatives.** Every function accepts dual numbers in its arguments and in the airfoil's coordinates; derivatives of coordinates, area, radius and inertias with respect to the commands' arguments agree with central differences to 1e-7 at the default tolerance.
- **Tests:** in `test/runtests.jl`.

### NACA 5-digit sections and repanelling

XFOIL's `NACA 23012` and its `PANE` / `PPAR` commands:

```julia
a = xfoil_naca5_airfoil(23012)                             # first three digits 210 ... 250 (XFOIL's five camber lines), then the thickness in percent
r = repanel_airfoil(af)                                    # 160 points placed by XFOIL's panelling on the outline of af
r = repanel_airfoil(af; npan = 200, cterat = 0.3)          # PPAR's N and T; also cvpar (P), ctrrat (R), xsref1/xsref2 (XT), xpref1/xpref2 (XB)
```

- `xfoil_naca5_airfoil` follows XFOIL, which adds the thickness along y instead of normal to the camber line; `xfoil_naca4_airfoil` (already here) is its 4-digit sibling.
- `repanel_airfoil` puts the new points on the spline through the points of `af`. Against the executable, on 18 cases (eight 5-digit sections; four loaded sections repanelled with the defaults and six with changed settings), the points lie on XFOIL's outline to 1e-7 chord and sit along it within 1e-5 chord of XFOIL's: its panelling iteration stops at 1e-3 and runs in single precision. The 4-digit generator that was already in the package shows the same on three control sections.
- Plain numbers only: the panelling iterates in Float64, so derivatives do not pass through it.

### Point commands

XFOIL's `CADD`, `HALF`, `LINS`, the splinter check it runs after `FLAP`, and its cursor commands `ADDP`, `MOVP`, `DELP` by index:

```julia
r = refine_corners(af)                                      # CADD: a point a third of a segment before and after every corner sharper than half the largest
r = refine_corners(af; atol = 5.0, spline = :arclength, xlimits = (0.0, 0.3))   # the angle in degrees, the spline parameter, the x range
r.airfoil; r.added                                          # the new section and the number of points added
h = halve_points(af)                                        # HALF: points 1, 3, 5, ... and the last
l = scale_y_linear(af, 0.0, 1.0, 1.0, 0.5)                  # LINS: y times a factor linear in x/c (1 at the leading edge, 0.5 at the trailing edge)
q = remove_short_segments(af; stol = 0.05)                  # SCHECK: a segment shorter than stol of a neighbour becomes its midpoint; q.airfoil, q.removed
add_point(af, i, x, y); move_point(af, i, x, y); delete_point(af, i)
```

- `refine_corners` is for coordinate files with few points (Eppler and Selig sections): the added points lie on a spline through the file's points, by default with the point count as parameter, as in XFOIL.
- Against the executable on 19 cases (ten corner refinements, four y scalings, five halvings): the same number of points in every case, coordinates within 5e-7 in x and 5e-8 in y (XFOIL's seven printed digits and its single precision), 3851 of 4420 printed coordinates equal.
- `scale_y_linear` multiplies y itself, not the distance from the chord line (as XFOIL does): a section that is not on its chord line is sheared as well.
- XFOIL's `CORN` (a doubled point as a sharp corner) has no counterpart: the package drops repeated points when it reads an outline.
- Derivatives (dual numbers) pass through all of them.

### Full-inverse design

XFOIL's `MDES`: the section is mapped to a circle, the surface speed is changed, and the changed speed gives a new section.

```julia
m = full_inverse(af; alpha = 2.0)                           # MDES: the session; m.s, m.q the speed along the outline, m.cl, m.cm
q = copy(m.q); q[i1:i2] .*= 1.03                            # a new speed at the session's 257 points (m.s: 0 upper trailing edge, 1 lower)
set_inverse_speed!(m, q)                                    # MODI / READ; m.q is now the speed the mapping can give
filter_inverse_speed!(m)                                    # FILT: smooths it
symmetric_inverse_speed!(m)                                 # SYMM: removes the camber
set_inverse_te!(m; gap = (0.0, 0.004), angle = 10.0)        # TGAP dx dy, TANG degrees
set_inverse_alpha!(m; alpha = 4.0); set_inverse_alpha!(m; cl = 0.8)   # AQ, CQ (after cl = ... the session holds the lift)
inverse_speed(m; alpha = 6.0)                               # the speed of the present mapping at another incidence, session unchanged
perturb_inverse_coefficient!(m, 3, 0.01 + 0.0im)            # PERT: one mapping coefficient changed
new = inverse_airfoil!(m)                                   # EXEC: the new section, 257 points; m.q, m.cl are now its speed and lift
new = repanel_airfoil(new)                                  # before a viscous analysis (the mapping's points are sparse at the nose)
```

- A port of XFOIL's `xmdes.f` with its tolerances and iteration limits, in double precision. Incompressible, plain numbers only (no derivatives through the session).
- Against the executable on 26 command sequences (round trips, trailing-edge gap and angle, filter, symmetry, coefficient change, speed files, incidence and held lift, on four sections): the 25 designed sections within 2.7e-6 chord at all 257 points, the mapping coefficients within 8.6e-6, the printed lift of the specified speed within 2e-5, the incidence of a held lift within 2e-4 degrees.
- The designed section does not have exactly the speed that was asked: no outline in a free stream has an arbitrary surface speed, and the trailing-edge gap is restored when the section is made. In the validation cases the peak of a 4 to 5 % local change of the speed kept 90 to 93 % of its size after `set_inverse_speed!` and 70 to 81 % in the section; XFOIL does the same. Read `m.q` after `inverse_airfoil!`, change the speed again, and repeat.
- The session's speed and the panel solution (`solve_inviscid_case`) of the same section differ by about 0.002 of the free-stream speed (root mean square; lift within 0.5 %), before and after a design alike, and by more at the two trailing-edge points, where the mapping's speed is zero.
- To change only a part of the outline, see the mixed-inverse design below.

### Mixed-inverse design

XFOIL's `QDES`: a part of the outline is redesigned so that it carries a prescribed surface speed; the rest of the outline is kept.

```julia
m = mixed_inverse(af; alpha = 2.0, mach = 0.0)              # QDES: the session on the section's own nodes; m.cl, m.cm
r = mixed_speed(m)                                          # r.q the prescribed speed at the nodes (over the free-stream speed), r.q_current the present one, r.s, r.x, r.y
set_mixed_segment!(m, 20, 50)                               # MARK: the nodes between which the outline may move (the two end nodes stay)
q = copy(r.q); q[20:50] .*= 1 .+ 0.03 .* sin.(pi .* (0:30) ./ 30) .^ 2   # a new speed on the segment
set_mixed_speed!(m, q)                                      # MODI / a file
smooth_mixed_speed!(m)                                      # SMOO (slope = false: without matching the slopes at the ends, XFOIL's SLOP)
m.cpxx = true                                               # CPXX: also asks for a continuous curvature of the pressure at the two ends
new = mixed_airfoil!(m; iterations = 10)                    # EXEC: the new section (the same number of nodes); m.converged, m.history
restore_mixed_airfoil!(m)                                   # back to the section of before the last EXEC
reset_mixed_speed!(m)                                       # QSET: the prescribed speed becomes the present one
```

- A port of the mixed-inverse part of XFOIL's `xqdes.f` and of its panel influence routine with the geometry sensitivities, in double precision, with XFOIL's tolerances (a node movement of 5e-5 chord, a change of the free parameters of 5e-4). Inviscid; a Mach number acts through the Karman-Tsien correction of the speed, as in XFOIL. Plain numbers only (no derivatives through the session). The section is used on its own nodes: repanel first if they are few.
- The section does not get exactly the speed that was prescribed. Two free parameters (four with `cpxx`) are added to it so that the new part joins the kept part: a constant-plus-linear change along the segment, `m.qdof[1] * (1 - t) + m.qdof[2] * t` with t from 0 to 1 in arc length (with `cpxx` two more terms that decay from each end; with a Mach number the change is in the incompressible speed). They are zero only when the prescribed speed is consistent with the rest of the outline; in the validation cases without `cpxx` they are 0.3 to 4.5 % of the free-stream speed for local changes of 2 to 5 %: a 3 % rise asked on the upper surface of a NACA 4412 (0.037 at its peak) comes with -0.014 to -0.012 along the segment, so the section delivers 0.024 at the peak and loses 0.014 and 0.012 at the two ends, and the speed on the kept part of the outline changes by up to 0.008. Read `mixed_speed(m).q_current` after the design. The parameters are kept from one `mixed_airfoil!` to the next, as in XFOIL; `reset_mixed_speed!` clears them and `restore_mixed_airfoil!` puts back those of before the last call.
- Against the executable on 23 command sequences (four sections; upper and lower surface, near the nose, from the trailing edge, steps, smoothing with and without slope matching, the end constraints, two designs in a row, a Mach number, a coarse section): the designed nodes within 1.2e-5 chord (at most 1.3 % of what a design moves them), the free parameters within 1.8e-4; with the end constraints, or with a segment that ends within two nodes of a sharp trailing edge, within 9.3e-5 and 2.3e-3. These differences are XFOIL's single precision: its own solution leaves a residual of about 1e-6 in the equations, and that residual, put into this code, moves the answers by as much or more.
- The target segment cannot contain the stagnation point (an `ArgumentError`, as XFOIL refuses it). A segment that starts at the trailing-edge node of a section with a closed (sharp) trailing edge has no solution: XFOIL's iteration runs away there and so does this one; `mixed_airfoil!` then puts the section back and throws an `ErrorException`. Start such a segment one node in.
- The iteration converges in two to three steps where XFOIL takes two to ten (its last steps wander at single-precision level).

## Front end

Launch the local web front end from the repository root:

```powershell
julia --project=JXfoil JXfoil/scripts/run_frontend.jl
```

Optional environment overrides:

```powershell
$env:JXFOIL_FRONTEND_PORT = "8057"
$env:JXFOIL_FRONTEND_OPEN_BROWSER = "0"
julia --project=JXfoil JXfoil/scripts/run_frontend.jl
```

The app includes:

- searchable UIUC / Selig airfoil selection sourced from `https://m-selig.ae.illinois.edu/ads/coord_database.html`
- optional built-in NACA 4-digit generation
- Julia-only, XFoil-only, or compare mode
- geometry, operating-point coefficients, Cp, transition, boundary-layer development, and multi-Re polar plots
- optional flap geometry generation through XFoil's `GDES -> FLAP -> EXEC -> SAVE` path, with both solvers run on the same resulting coordinates

8. Run dedicated polar-sweep validation:

```powershell
julia --project=JXfoil JXfoil/scripts/run_polar_validation.jl
```

9. Run coupled viscous comparison suite:

```powershell
julia --project=JXfoil JXfoil/scripts/run_coupled_viscous_comparison.jl
```

10. Run coupled default + extended validation suites:

```powershell
julia --project=JXfoil JXfoil/scripts/run_coupled_validation_suite.jl
```
