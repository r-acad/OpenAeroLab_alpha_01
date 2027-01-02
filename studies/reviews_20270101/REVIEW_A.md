# Review A: the geometry of control surfaces

Written 01 January 2027, 12:34 (Madrid time, from the `date` command). Public repository, `main` at 73f5227; nothing of it was changed.

**Verdict: ACCEPT WITH CHANGES.** The turned shape, its round nose and its references are right. One fault outside the geometry gives wrong results: the app throws
away converged XFOIL answers once the control is turned far enough, and this already happens at the page's own default settings.

## Scope

Read: `apps/airfoil_web/src/geometry/control_surface.jl`, `third_party/JXfoil/src/flap.jl`, `hinge_moment.jl`, their use in the server, the page script, the XFOIL
reader, the pressure check and the Design page, and the four test files. `job_control.jl`, which the task names, only cancels and watches jobs; it holds no control-surface geometry.

Sections: NACA 0012, 2412 and 0006, NACA 64(4)-421 (21 % thick) and 64-206 (6 %) from public coordinates of 51 points, and a NACA section with a 3 % blunt trailing edge; for some
checks also GA(W)-1 and RAE 2822. My reference shapes come from my own section equations, spline, rotation fit and distance routines (`A/lib.jl`).
Lengths are in chords (c). "Height" is the place of the hinge between the lower (0) and the upper surface (1).

## What was recomputed

| Claim | Author's figure | My figure | Verdict |
| --- | --- | --- | --- |
| The control turns as a rigid body by the angle asked | exact | 6 sections, hinges 0.5/0.7/0.8/0.9, heights 0.1/0.5/0.9, ±5 to ±30°: angle within 4e-14°, distances between nodes kept within 3e-16 c | reproduced |
| Positive angle = trailing edge down | as labelled | down in every case | reproduced |
| Hinge where stated | at the station and height given | fitted centre within 3.5e-6 c of the recorded hinge; the recorded station is up to 2.3e-4 c from the x/c typed, as it is measured from the section's foremost point | reproduced |
| Nose radius, NACA 2412, hinge 0.75, midway | 3.14 % c both sides | 3.143 % both sides | reproduced |
| Radius = hinge's distance from the surface, tangent there | exact | within 2.5e-6 c on the four-digit sections, 1.4e-5 c at worst (64(4)-421, where my spline differs from the app's); radius at right angles to the surface to 0.0000° | reproduced |
| Nose in view round, no corner at its ends | always | 576 cases: nodes within 4.1e-6 c of the circle, turning adds up to the angle, largest single step 1.25° | reproduced |
| One corner on the closing side, no crossing | "one corner, of the angle turned" | 4,200 outlines (hinge 0.4 to 0.95, ±0.1 to ±60°): none refused, none crosses itself, one corner each. Its turn is the angle within 1.5° for a midway hinge at 0.9 and 60°, but up to 13.5° more for 64(4)-421 with hinge 0.4, height 0.1, 60° | reproduced; wording too tight for a low hinge |
| Curve through the outline within 0.001 % c of the exact shape | 0.001 % | at 1° and more: kept on the sections of 401 even points and on the 51-point ones; 0.0066 % on GA(W)-1, hinge 0.9, 40°. Below 1°: 0.0013 % | not reproduced in general (finding 6) |
| JXfoil's panels cut the corner by up to 0.06 % c at 40° | 0.06 % | 0.058 % at 40°, 0.064 % at 60° | reproduced |
| Chord and moment reference stay the section's own | yes | JXfoil's lift and moment equal my pressure sums with chord 1 and the moment about (0.25, 0) to four decimals, although the turned outline is only 0.92 to 0.99 long | reproduced for JXfoil; XFOIL and the low-speed solver by reading only |
| Hinge moment (JXfoil function; the app shows none) | — | sign right; size agrees with thin-aerofoil theory (0.032 to 0.034 against 0.035 per radian of incidence, 0.055 to 0.058 against 0.059 per radian of control angle); with `rule=:surface` and the true hinge it equals my own sum within 0.6 %, 1.4 % in one case, and more only where the moment is almost nothing | right; see finding 5 for the defaults |
| JXfoil, XFOIL and the low-speed solver get the same outline | yes | the server makes one outline. The Design page makes its own: 9e-5 c away for 161-point sections, up to 1.4e-3 c for 51-point ones, mostly at the leading edge; lift at hinge 0.75 and its ±12° limit within about 0.001 | reproduced, Design page apart |

## Findings, the most serious first

**1. Wrong result: converged XFOIL answers are thrown away.** `apps/airfoil_web/src/backends/xfoil_backend.jl:102` accepts a pressure file only if both trailing-edge points lie at
x >= 0.98. A turned control moves the trailing edge forward, so a good answer is reported as "nonconverged": "Actual XFOIL did not produce a finite converged target polar and Cp".

Concrete case, the page's own defaults (NACA 2412, hinge 0.75, +20°, middle), Re 3e6, incidence 2°: XFOIL prints lift 1.3551, drag 0.02487 and 240 pressure rows; its lower
trailing-edge point is at 0.9799; the app shows no result. The same happened with

| Section | Hinge | Angle | Incidence | XFOIL's own lift |
| --- | --- | --- | --- | --- |
| 2412 | 0.75 | +20° | 0° | 1.1924 |
| 2412 | 0.75 | +22° | 2° | 1.4045 |
| 2412 | 0.75 | +25° | 0° | 1.3052 |
| 2412 | 0.75 | +30° | 0° | 1.4167 |
| 0012 | 0.75 | +25° | 0° | 1.1732 |
| 0012 | 0.5 | +20° | 0° | 1.3619 |
| 0012 | 0.4 | +15° | 0° | 1.4064 |
| 0012 | 0.9 | +40° | 0° | 1.0316 |

Proof of the cause: in a copy of the reader with only that number changed, all nine files are accepted (`A/q4c_cause.txt`). The limit strikes, for a hinge midway and the trailing edge down, above 13 to 16° at hinge 0.5,
19 to 22° at 0.75 and 31 to 36° at 0.9. The page offers 60°. (2412 at +19°, incidence 2°, really did not converge; the app is right to refuse it.) No test runs XFOIL's reader on a turned control.

**2. Misleading statement: the pressure check gives up on turned controls, for JXfoil and by reading for every solver.** `src/engineering/fidelity.jl:25` has the same 0.98. At 2412, hinge 0.75, +20° a good JXfoil answer is marked
"incomplete … Need … trailing edges". Changing the number is not the whole repair: +20° then reads "consistent", but 2412 at ±30° and 0012 with hinge 0.5 at +20° read "review",
because pressure sum and reported load differ by 0.055 to 0.084 against limits of 0.054 to 0.065. I did not look for the reason.

**3. Misleading picture: with the hinge off the middle the drawn nose is not one round curve.** `control_surface.jl:92-105` gives each side its own radius, each arc ending on the hinge's level, and
`static/scripts/app.js` (`drawControlNose`) draws both. For NACA 2412, hinge 0.75, "Lower side", +20° the radii are 5.64 and 0.63 % c, so the dashed arcs end 5.0 % c apart (6.9 % on 64(4)-421). The outline itself, and the nose in view, are round.
The owner asked for a round nose in every picture. Found from the server's numbers and the script; I did not open the page.

**4. Tests: JXfoil's own tests are not run automatically.** `tools/tests/run_all.jl:14-34`, which the GitHub check uses, does not list `third_party/JXfoil/test/runtests.jl`. Every hinge-moment test, `flap_nose.jl` and `flap_close.jl` run only by hand.
See "Can the tests fail?" below.

**5. Small, but a trap: the defaults of `hinge_moment`.** Without a height it uses the middle of the *turned* outline, and its default rule is XFOIL's sum (`hinge_moment.jl:104-135`). For a midway hinge this is mostly 3 to 13 % above (28 % in one case of a small moment) the
moment on the control about its true hinge; for a hinge at height 0.1 up to 46 % (64(4)-421, hinge 0.75, +30°: 0.0355 against 0.0243). The file says that it copies XFOIL. Anyone who later shows a hinge moment in the app must pass the true hinge height and `rule=:surface`.

**6. Small: a section whose own points are coarse at the rear is not refined.** `control_surface.jl:58-60` counts points, not spacing. GA(W)-1 has 401 points but 0.02 c between them near the trailing edge, so none are added, and
the curve through the outline leaves the exact shape by 0.0066 % c beside the corner (hinge 0.9, 40°), more than six times the README's figure. Below 1° no close points are added at the corner (`:83`): 0.0013 %.

**7. Small: very uneven spacing.** The shortest segment is 2.05e-6 c. Neighbouring segments differ in length by up to 3,477 times below 1° and 863 times at 1° (64-206, hinge 0.95, height 0.1); the sections alone stay under 4.3.
JXfoil and XFOIL lay their own panels, so I saw no effect on lift. I did not check the effect on a mesh.

**8. Small: the README.** "One corner, of the angle turned" needs "about" for a hinge near a surface. The Design page's flap (`src/engineering/search.jl:99`) is made from the raw points, without the app's refinement.

## Can the tests fail?

Yes. I put 27 faults, one at a time, into copies of the code and ran copies of the app test, `flap_nose.jl`, `flap_close.jl` and the hinge-moment tests. Unchanged code passes all four; 26 faults are caught
(`A/mut/faults.jl`, `faults_0_13.txt`, `faults_14_27.txt`).

* Caught by the app test, which does run automatically: all 21 faults of shape, hinge place, nose, closing side, drawn nose and mesh stations (numbers 1 to 19, 21, 22), for instance 0.5 % too much turn, a hinge 0.002 c off, or a nose 2 % flat.
* Caught only by tests that run by hand: the five hinge-moment and hinge-height faults (23 to 27), such as a wrong sign of the hinge moment.
* Missed by all: number 20, a node left almost on the corner (`merge=0.0` in `control_surface.jl:81`). No test looks at the shortest segment or the spacing jumps.
* Also not tested: an XFOIL or JXfoil answer on a turned control going through the app (findings 1 and 2), the two drawn arcs meeting (finding 3), and a section with coarse points at the rear (finding 6).

## Not checked

* No flow run of the low-speed, hydrofoil or transonic solver and no mesh, as the rules ask; `pbcav_hinge.jl` was read, not run. The README's counts of meshes that pass or fail were not checked.
* The page was not opened in a browser.
* XFOIL's moment reference and the low-speed solver's chord and reference point were read, not computed. A section sent by request that does not start at x = 0 would still have its moment about x = 0.25 (by reading).
* Whether the computed flow past a turned control is right.

## Scripts and output

In `A/`: `q1_rigid`, `q2_nose`, `q3_outline`, `q3b_curves`, `q3c_look`, `q4_loads`, `q4b_xfoil`, `q4c_cause`, `q4d_pressure`, `q5_compare`, `q7b_claims`, `q7c_where`, `q8_drawn` (each `.jl` and `.txt`) and `mut/`.
Three notes on them. `q7_claims` ran out of time and gave nothing; `q7b_claims` is the smaller version that was used. `q4c_cause.txt` ends with an error of my own script after its tables; `q4d_pressure` is that last part, repeated correctly.
The large differences at tiny angles in `q3b_curves.txt` come from my reference corner, not from the app, as `q3c_look` shows.
