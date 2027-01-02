# Review M: seven checks of the programs, and the reading of the vapour sheet on a thin plate

Started Saturday 2 January 2027, 06:11, Madrid time; finished 06:35. Reviewed: branch `validation-cases` at commit 932efdf, folder `Validation/` in `TEMP_DELETEABLE/val1`. Commits up to ef580b3 arrived meanwhile; none touches these eight pages. I built none of it. Nothing outside `M/` was changed. No flow solver runs, apart from five time steps of the far-boundary page's own exact check and small made-up flows of 32 and 64 cells a side.

## Verdicts

| Case | Verdict | Why |
|---|---|---|
| blunt_edge_mesh_check | **ACCEPT WITH CHANGES** | numbers right; one of the page's own rules failed and the page says otherwise (finding 5) |
| far_field_vortex | **ACCEPT WITH CHANGES** | numbers and formula right; "0.2 % at most" is more than was shown (6) |
| hydrofoil_made_up_flow | **ACCEPT WITH CHANGES** | source and all orders right; one false sentence, settings not told (3, 7) |
| hydrofoil_time_step_order | **ACCEPT WITH CHANGES** | orders right; small points only (9, 10) |
| small_disturbance_growth | **ACCEPT WITH CHANGES** | numbers right; the march shares its time term with the theory's program and the page does not say so (4) |
| transonic_exact_matrix | **ACCEPT WITH CHANGES** | the matrix is right; the row that carries the verdict cannot see an error in five of the six equations (1) |
| transonic_time_step_order | **ACCEPT** | one sentence to add (9) |
| flat_plate_partial_cavity_theory (reading only) | **ACCEPT WITH CHANGES** | numbers right; the only row that agrees hangs on how the length is read, and the page does not say how (2, 8) |

**No figure in a result table is wrong.** Every one I recomputed came out as printed. What needs work are the words around them and, in one case, which row is judged.

Files below are in `Validation/code_verification/<case>/` unless named otherwise.

## Serious: a reader would take away something wrong

**1. transonic_exact_matrix: the judged row is blind to five of the six equations.**
- Where: `README.md` lines 3, 23, 27, 33; `case.toml` line 15; index line 186 ("difference 3e-9, limit 1e-6").
- The judged figure is the size of the difference over the size of the product for the whole system. In this flow the product of the omega equation is 6.8e10; those of the other five are 2e2 to 9e2. So the figure is the omega equation's alone.
- Shown with the stored flow and the page's own programs (`M/matrix_check.txt`). I spoiled the matrix on purpose and read the page's figure again (limit 1e-6):

| Fault put in | Judged row, whole system | Information row, worst equation |
|---|---|---|
| none | 3.4e-9 | 1.3e-7 |
| every entry of the mass equation 1 % too large | 3.4e-9, **passes** | 1.0e-2 |
| the same for momentum x, momentum y, energy or k | 3.4e-9, **passes** each time | 1.0e-2 |
| no derivative with respect to k in the momentum equations | 3.4e-9, **passes** | 2.7e-6 |
| column of the vortex set to zero | 3.4e-9, **passes** | 1.6e-5 |
| row of the vortex set to zero | 3.4e-9, **passes** | 1.3e-7, not seen either |
| every entry of the omega equation 1 % too large | 1.0e-2, seen | 1.0e-2 |

- The matrix itself is right: the page's figure for each equation by itself (4.58e-8 and 4.36e-8, reproduced from `products.csv`) is well below 1e-6, and my own random vector gives 9e-8 or better for each.
- Line 39 says that omega rules the figure, but draws no consequence; the row that does see the faults is "for information".
- Correction: judge the two rows of the single equations by 1e-6 and say that the limit was applied to them afterwards; give 5e-8, not 3e-9, in the one sentence and the index. Add the equation of the vortex as a seventh. I find 5e-10 to 6e-9 for its row, so it would pass.

**2. flat_plate_partial_cavity_theory: the one row that agrees depends on how the length of the sheet is read.**
- Where: `hydrofoil_and_cavitation/flat_plate_partial_cavity_theory/README.md` lines 26, 33, 40; `case.toml` line 12.
- The page never says how the length is measured. It is the stretch of the upper side above which some cell holds more than a tenth of vapour (`L_void` in `acosta_ack.csv`). The plan written before the runs also asked for the length from the pressure (`L_press`), "reported, not scored; a different class = measure-dependent" (`_records/2026-12-10_cross_transfer/ACOSTA.md` lines 108, 118, 159). The same file holds it, and the page leaves it out.

| Cavitation number | 1.33 | 1.08 | 0.94 | 0.84 | 0.77 | 0.67 |
|---|---|---|---|---|---|---|
| Length against theory, from the vapour (the page) | -46 % | -32 % | -28 % | -22 % | -24 % | -15 % |
| Length against theory, from the pressure | -55 % | -43 % | -36 % | -30 % | -26 % | -21 % |
| Cavitation number for the same length, from the vapour (limit 20 %) | -26 % | -17.7 % | -15.2 % | -11.3 % | -12.4 % | -7.1 % |
| The same, from the pressure | -33 % | **-24.7 %** | -20.0 % | -16.4 % | -13.8 % | -10.3 % |
| The same, from the vapour, one wall cell shorter | -30 % | **-21.5 %** | -18.9 % | -14.8 % | -15.7 % | -10.0 % |

- So the worst judged point (1.08) is inside 20 % by a margin smaller than one wall cell of reading, and outside it by the other measure. By the pressure its sheet is 0.085 chord, below the 0.10 from which sheets are judged, so the written plan would have dropped it rather than failed it.
- The plan also says that for short sheets the length ratio is about the square of the cavitation-number ratio. So the limit of 20 % lets a sheet be about 36 % too short and still agree. Worth a sentence beside the limit.
- Correction: say how the length is read; give the pressure lengths as an information row; write "within 20 % by the written measure; the shortest judged sheet is at the edge". In line 3, "15 to 46 %, by the pressure 21 to 55 %".

**3. hydrofoil_made_up_flow: "away from them the flow is second order in all boundary tests" is false.**
- Where: `README.md` line 52.
- It holds at the outlet, the far field and the frictionless wall (inner region: 1.94 to 2.05). It does not at the wall: the density has order 1.62 to 1.66 in the inner three quarters of the mesh, in all five wall tests I read, the same as in the whole. At the wake line with friction the speed along x has 1.44 in the outer block (`M/orders.txt`, last part). Line 51 of the same page says that the density at the walls stays at 1.6.
- After taking the mean out of the density error the inner region has 1.91 to 1.96 (`mms_port_20261211/results/meanfree.md`). So the effect of the first remark is at work here too, and "the cause is open" (line 51) can be narrowed.
- Correction: "At the outlet, the far field and the frictionless wall ...; at a wall the density is not, unless its mean error is taken out."

## Medium: overstated, or something a reader needs is missing

**4. small_disturbance_growth: the march and the theory share the time term.**
- Where: `README.md` line 9 ("uses the same equations of the solver, but not the linear theory"); `setup/march_in_time.jl` line 15.
- The march is a special program. It takes the matrix of the time term (`massdiag`) from `solvers/low_speed_stability`, the program under test. A wrong time term, say a factor two in the turbulence equations, would change prediction and march alike, and the agreement to 0.001 % would stay. The page does not say so, nor that this is not the solver's own march.
- The one independent check exists, and the page leaves it out: the solver's **own** march with +1 %, 30 chord passages, 627 steps (`validation/cross_20261230/r8/time/plus.csv`). The predicted curve lies within 2.08 % of the start (reproduced; written mark 10 %). It is half a period only, so a frequency cannot be read from it.
- Also not told: in the runs of 1 %, -1 % and 0.2 % a few steps were left unconverged (4, 9 and 11, up to 2.8e-4), and the last two ended because a step did not close. For -1 % the Strouhal number is 40 % too low (`results/decay.csv`); the page names only the rate.
- Correction: two sentences and one row for the solver's own march.

**5. blunt_edge_mesh_check: one of the page's own rules failed.**
- Where: `README.md` line 54.
- Says: "Three rules written at the start failed ... The rules of this page were then written, before the runs they judge." True (`STUDY_LOG.md` section 6, written 26 December 01:08, first run 01:10): two of the three were from the start. The third belongs to the **new** set: on Standard at 2 degrees the lowest pressure was to be no further off than the old mesh's. It is: 0.00097 against 0.00083. The miss is tiny; the sentence hides it.
- The same plan asked to state it if the old mesh has the smaller drag error on Standard. It has: -1.04 % against -1.90 % at 2 degrees, +1.06 % against -2.33 % at 8. The old mesh's errors cancel there (pressure drag +11.5 %, friction -6.6 % at 8 degrees), so the choice of mesh is sound. The page should say it.
- The common limits cannot fail here. The rejected old mesh on Fine passes those for lift (-0.08 and -0.47 %), mean pressure (0.0035 and 0.0062 of 0.02) and, at 2 degrees, the lowest pressure. Only the drag, and the lowest pressure at 8 degrees, tell the two apart. One sentence would do.
- "The error of the normal one comes from the cells near the wall" (line 57): shown is that it comes from the number of cells. Which cells was not tested.
- Nothing says how far Fine itself is from a mesh-free answer. Standard to Fine is 1.9 %; for a second-order scheme about 0.6 % would be left.

**6. far_field_vortex: "0.2 % at most", and the judged rows cannot see a missing vortex.**
- Where: `README.md` line 3, `case.toml` line 15, index line 170.
- The 0.2 % is measured against a region of 120 chords, which has an error of its own. The lift error falls like one over the width (0.83 % at 20, 0.165 % at 60). On that line 120 chords still has about 0.16 %, and 60 chords about 0.33 % against open air. Two flows do not carry "at most" either. Better: "within 0.2 % of a region twice as large; against open air probably 0.3 %".
- The judged rows at 60 chords pass **without** the vortex as well (+0.110 % in lift). What tests it is the circulation at 10 and 20 chords, which is "for information". The formula row (line 47) does see a wrong sign. Give the circulation a limit, 5 % in 10 and 20 chords for instance, and say that it was set afterwards.
- Line 63: "up to 3 %" is 3.3 %.

**7. hydrofoil_made_up_flow: settings and results the page does not tell.**
- (a) Line 14 says "the solver's own equations, unchanged". The limiter was made idle: its constant is 1000, the solver's usual value is 5. Only the head of the script says so. Runs with 5 exist for two parts and give the same orders (1.95 and 1.93). Say both.
- (b) Lines 35, 36, 49 and 50: the orders "with switches" for the turbulence were made with `tconv=2`. The solver calls this form a diagnostic "for manufactured-solution tests only", because it can turn k negative. A user would take `tconv=1`. That was run on the curved mesh only and gives 1.98 for the eddy viscosity variable and 1.92 for k. The loads on real sections in line 50 are with `tconv=1`. Say which is which.
- (c) Line 50, "on a real hydrofoil they change little": the third case of the same study is left out. On the Clark-Y at 8 degrees **with vapour** the drag rises by 1.15 % and the lift by 0.33 % (`cav_newton_20261122/RESULTS.md` line 8314). The study's own word for this and for the Clark-Y at 4 degrees is "material".
- (d) Two tested parts are missing from the table. The seam between the strip behind the edge and the rest of the mesh is second order without friction (1.90 to 1.94) and misses with friction (1.75; cause open).
- (e) Turbulence was tested with a made-up wall distance and no wall; the wall test is laminar at Re 20. Turbulence **at a wall** is not tested. One sentence.
- (f) The table gives the lowest order only. Orders above 2.2, which also miss the written limit, do not show: with switches 2.26 (speed along y) and 2.23 (omega) on the square mesh, 2.30 at the frictionless wall.
- (g) A part that already misses no longer guards anything. With the viscosity 1 % wrong, the laminar part still reads "does not agree", as before.

**8. flat_plate_partial_cavity_theory: two remarks point the reader the wrong way.**
- Line 9: the theory's extra speed on the sheet is "15 to 26 % above the exact one" (right: 14.6 to 26.3 %). It reads like an excuse for our short sheets. It works the other way: with the exact speed put into equation 9 the theory's sheets get **longer** (0.16 to 0.56 chord instead of 0.10 to 0.40), and ours would be 38 to 66 % too short. This is an estimate, not a better theory; the direction should be said.
- Line 41: the tests in the report "also lie below the theory, by less". Read from its figure 4, the section at 3 degrees gains about 12 % of lift at cavitation number 0.7 and 8 % at 0.8, where equation 12 gives 12.9 and 8.8 %: nine tenths of the theory's gain. Ours has a fifth of it at 0.67 and a loss at 0.77 and 0.84. So where our runs lie the tests support the theory, not us. At 0.6 they fall behind (about 14 of 22 %). The plan of this case had read the same from the figure: 0.6 to 0.93 of the gain (`ACOSTA.md` lines 126 to 128).

**9. Both time-step pages: a wrong clock would not show.**
- Where: `transonic_time_step_order/README.md` lines 6 and 9; `hydrofoil_time_step_order/README.md` line 6.
- All runs are compared with runs of the same program. If the time term carried a wrong factor, every run would follow the same wrong flow and the order would still be 2. Neither the step of infinite length nor the cut run sees it. One sentence on each page.
- The hydrofoil test has a partial answer that the page does not mention: the stored quantities agree with the matrix of the time term to 3.6e-13 (`test_time_u3.out`, "PASS").

## Small

**10.** hydrofoil_time_step_order:
- `README.md` line 46, "where it changes sign": the test prints sizes only, so the change of sign is a guess (`checks/test_time.jl` line 38).
- Line 41, "By that limit the test is passed": for the finer pair. In the coarser pair the first-order scheme's drag has 0.78, outside 0.8 to 1.2.
- The reference march has only four times as many steps as the finest run. A perfect second-order scheme would read 2.07 there, which is what the vapour volume shows (2.07). Worth a remark.

**11.** small_disturbance_growth `README.md` line 9: 0.0928 is the prediction as the time scheme shows it; the matrix's own value is 0.0930 (the sources page says it).

**12.** blunt_edge_mesh_check `setup/run.toml` line 1 names the folder `low_speed/`; it is `code_verification/`.

**13.** flat_plate `case.toml` line 13, `reviewed = true`, is true of the numbers and the earlier text; the corrected reading is reviewed here for the first time.

## What was recomputed

| Claim | Page | Mine | Result |
|---|---|---|---|
| blunt edge: drag, Fine, 2 and 8 degrees | +0.0859, +0.0893 % | +0.086, +0.089 % | reproduced |
| the same, Standard | -1.90, -2.33 % | -1.900, -2.330 % | reproduced |
| mean pressure distance, four rows | 3.26e-5 ... 0.00236 | 3.26e-5 ... 0.00236 | reproduced |
| old mesh, Fine: drag | +0.569, +3.04 % | +0.569, +3.036 % | reproduced |
| far boundary: all loads at 10, 20 and 60 chords | +0.110 ... +2.21 % | the same | reproduced |
| circulation, six rows | 1.17, 0.555, 2.08, 8.20, 2.35, 37.2 % | 1.17, 0.56, 2.08, 8.20, 2.35, 37.15 % | reproduced |
| turbulent pair | +0.00422, +0.0463 % | +0.00426, +0.0463 % | reproduced |
| made-up flows: the 12 lowest orders | 1.96 ... 1.01 | all 12 the same | reproduced |
| the same with switches, 6 rows | 1.95, 1.91, 1.62, 1.95, 2.03, 1.96 | all the same | reproduced |
| orders without the mean error | 1.78 to 2.03; 1.54 to 1.65 | the same, read in `meanfree.md` | traced |
| public version gives the same errors | same | identical to every stored digit, both runs | reproduced |
| loads with all switches | +0.07, 0, +0.4, -0.6 % | +0.065, -0.01, +0.41, -0.62 % | traced |
| hydrofoil, order in time, 13 rows | 0.99 ... 2.08 | within 0.01 from the printed errors | reproduced |
| disturbance 0.002, 0.02, 1, -1 %: rate | +0.0008, +0.0074, -4.72, -33.3 % | +0.001, +0.007, -4.72, -33.3 % | reproduced, own fit |
| the same: Strouhal number | +0.0016, +0.0165, +15.5 % | +0.002, +0.016, +15.48 % | reproduced, own fit |
| disturbance 0.2 %: slower by a fifth | 0.0758 | no single answer over 23 chord passages | not decided; the page says too short |
| matrix, whole system, two settings | 3.31e-9, 3.44e-9 | 3.310e-9, 3.441e-9; own vector 3.4e-9 | reproduced |
| matrix, worst single equation | 4.58e-8, 4.36e-8 | 4.58e-8, 4.355e-8 from `products.csv` | reproduced |
| transonic, order in time: lift, drag, smooth part | 2.01, 2.00 | 2.0139, 1.9984 | reproduced |
| the same right after the blow | -0.108, -0.0772 | -0.1083, -0.0772 | reproduced |
| the same: velocity, eddy viscosity | 2.02, 2.01; 2.05, 1.52 | from the stored distances only | traced, the fields are not stored |
| thin plate: worst number, lengths, lift | -17.7 %, 0.0561, 27.8 %, -10.6 %, 8.09 % | the same | reproduced, own solution of equation 9 |
| thin plate: nose pressure a seventh, 0.6 | 1/7, 0.6 | 0.141, 0.615 in the records | traced |

## Is the exact solution right?

- **Made-up flows: yes.** I wrote the equations again from the published forms (flow with friction, mixture of water and vapour, Merkle's source, Spalart-Allmaras, SST of 2003) and differentiated them by differences in 256-bit numbers. Against the page's own source at 12 points in ten of its cases every equation agrees to 7e-14 or better (`M/source_check.txt`). The constants of both turbulence models are the published ones.
- **Made-up flows, can it fail: yes.** With the vapour source 1 % too strong the orders fall from about 2 to 0. With the viscosity 1 % too large the speed along x falls from 1.60 to 0.69 on 64 cells. A viscosity 0.1 % wrong does not show at 64 cells.
- **Vortex: yes.** Velocity and sign derived by hand; strength half the lift coefficient. The area in the two force checks, 0.080758, agrees with my integral of NACA 0012, 0.080772.
- **Uniform stream: yes.** The check reads the newest step and reacts: a wall 1e-6 too fast gives 1.0e-6 (`M/checks2.txt`).
- **Stability: yes.** The conversion of rate and frequency to the two-step time scheme was derived again: 0.092973 becomes 0.092794.
- **Acosta: yes.** Equations 9 and 12 read in the report; the page's forms are the same. The smallest value of the formula, 5.196 at 0.75 chord, fits the report's figure 3.

## Were the limits written before the runs?

Yes wherever a page says so: blunt edge (`STUDY_LOG.md`, 01:08 before 01:10), made-up flows (`REGISTRATION.md`), hydrofoil time step (`RESULTS.md` line 2093, read at line 2215), stability (`R8.md`, 30 December 23:07), both transonic cases (`LIMITS_LOG.txt`; checksums of the limit files agree), thin plate (`ACOSTA.md`, section 3). The far-boundary page uses the common limits and says so.

## Not checked

- No flow was computed again; whether the stored runs come from the named settings is taken from their logs.
- The column of the vortex in the transonic matrix: right to 4e-8 to 7e-8 for the four flow equations. For k and omega the best agreement I got is 0.3 and 2 % (rounding at small moves, switches at large ones), so it is undecided. Their share is tiny.
- The pressure chart of the blunt edge, the circulation chart and the pictures of the mesh; I looked only at the charts of the thin plate and of the matrix.
- The mesh generator's "39 sections, 18 failed before" (blunt edge, line 58) and the October run with the wrong sign, beyond matching its table to the stored output.
- The set-up of the thin plate runs (not asked).

## Files

`M/trace1.jl` (blunt edge, far boundary, stability, transonic time step), `M/orders.jl` (made-up flows), `M/source_check.jl`, `M/orders_time.jl`, `M/matrix_check.jl`, `M/matrix_column.jl`, `M/stream_check.jl` (output of the last two: `M/checks2.txt`), `M/flat_plate.jl`, `M/eq.jl`; each other output beside its script as `.txt`.

**Verdict in one line:** all numbers stand; one case accepted, seven accepted with changes, of which findings 1, 2 and 3 should be made before publication.
