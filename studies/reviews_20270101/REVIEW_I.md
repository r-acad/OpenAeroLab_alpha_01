# Review I: Validation folder, areas transonic, lattice_boltzmann, code_verification

Finished 2027-01-01 21:55 (machine clock, Madrid time); work began 21:20 the same day. Reviewer I, who built none of it.
Branch `validation-cases`. I read commit 73942b0; the branch moved to c72bbad meanwhile, which changes none of my 66 cases (only the front page and four hydrofoil cases).
Paths below are relative to `Validation/` unless they begin with `PRIV/` (the private tree). My scripts and their printed output are in `I/` beside this file. Nothing was changed outside my own folders.

## 1. Verdicts

| Area | Cases | Verdict |
|---|---|---|
| `transonic` | 13 | **Publish after corrections.** The numbers are right; five statements made from them are not (I1 to I5). The lead must also decide I6. |
| `lattice_boltzmann` | 27 | **Publish after corrections**, all of them wording or labels. Hold `thermal_normal_shock`, `thermal_shock_tubes` and `thermal_vortex` until the lead has answered I7. |
| `code_verification` | 26 | **Publish after corrections**, all of them wording. The tests run the production code and most could have failed. |

What is good and should stay: failures are shown as failures, settings chosen on a case are nearly always named, the limits of most cases were written before the runs, and every number I recomputed or traced came out as printed (section 3).

Findings: 5 serious, 2 for the lead, 11 medium, 10 small.

## 2. Findings, the most misleading first

### Serious

**I1. `transonic/nlf0416_re4m_transonic_solver`: a fitted quantity is presented as a prediction.**
- Where: `README.md:3` "finds transition where the wind tunnel did"; `README.md:27`, upper side 0.387 against 0.389, judged "agrees"; `case.toml:11` `tuned = "nothing"`.
- What is true: the run uses a critical amplification of 5, and that 5 was chosen so that the upper-side transition fits this very tunnel. The sister case says so: `low_speed/nlf0416_re4m/case.toml:11` ("was chosen so that the panel method's upper transition positions fit this tunnel's measured ones") and its `README.md:28, :37`. The study behind this case took the value over: `studies/cross_20261230/R3.md:27`, "ncrit 5 (as the low-speed study)". The upper-side row is therefore circular. The lower side was not used for the fit and may stay as a test.
- Correction: copy the sister page's text into `tuned`; make the upper-side row "for information"; change the sentence to "with the amplification fitted to this tunnel's upper side, transition on the lower side lies within 0.001 of the chord, but the flow never comes to rest ...". Say what the default 9 would give (the sister page: 0.04 to 0.06 of the chord too far back).

**I2. `transonic/rae2822_case6`: the "worst tap, at the shock" is a wrong sign in NASA's file.**
- Where: `README.md:30` "worst tap (at the shock) +0.892"; `README.md:49` "at one tap, which the shock has passed in our flow and not yet in the tunnel, 0.89"; `README.md:28, :29`; `reference/pressures.csv:5`; `reference/SOURCES.md:9`.
- What is true: the tap is at x = 0.0002, on the nose. NASA's `cp.exp.gen` gives cp -0.4219 there; the report's own table (AGARD AR-138, table 6.7, page A6-17) prints +0.4219, and the p/H 0.8142 beside it gives +0.4219 at Mach 0.725 (`I/i7_tap.out`). With the printed sign the mean over all taps is 0.0352 (page 0.0436), on the upper side 0.0588 (page 0.0747), and the worst tap is +0.381 at x = 0.525 (`I/i1_rae.out`). No verdict changes, but the explanation on the page is about something that did not happen.
- Correction: correct the sign of that one tap and say so in SOURCES.md, with the page of the report; rewrite lines 28 to 30 and 49. The same wrong tap is in the public file `apps/airfoil_web/data/references/rae2822_case6_cp.gen`.

**I3. `transonic/rae2822_case6`, `case9`, `case10`, `case9_time_marching`: the angle is corrected for the tunnel walls, the measured lift and moment are not.**
- Where: Case 9 `README.md:3, :24, :26, :48, :49, :50`; Case 10 `README.md:3, :24, :26, :51, :52`; Case 6 `README.md:24, :26, :46`; Case 9 time marching `:25, :27`; front page `README.md:75-78`.
- What is true: page A6-6 of the report, item 6.2.1, which the pages cite for the angle, gives corrections for lift and moment in the same item, and item 6.3.4 says the tables are not corrected. No page mentions it. With the same formula and constants (`I/i1_rae.jl`):

| Case | Measured CN, Cm | Corrected CN, Cm | Ours off, as published | Ours off, corrected |
|---|---|---|---|---|
| 6 (2.31 degrees) | 0.743, -0.0950 | 0.7276, -0.0912 | -5.82 %, +0.0097 | -3.83 %, +0.0059 |
| 9 | 0.803, -0.0990 | 0.7861, -0.0948 | -1.66 %, +0.0105 | +0.45 %, +0.0063 |
| 10 (Mach 0.750) | 0.743, -0.1060 | 0.7263, -0.1018 | +1.80 %, +0.0107 | +4.13 %, +0.0065 |

- Consequence: with like against like, Cases 9 and 10 would pass every row, and the lift of Case 6 would be inside 5 % (its shock still misses). "Only the pitching moment misses its limit" (Case 9) rests on the mixed comparison, and so does the explanation of "the missing lift and moment" in Case 9 `:48`. This error makes our solver look worse, not better, but the lift of Case 10 gets worse.
- Correction: show both comparisons, say in each page which one decides and why, and say that the choice was made after the results were known. The constant used for the moment is printed for Mach 0.725; say that too.

**I4. `transonic/naca0012_re6m_nasa_codes`: the excess of drag is laid on the mesh without the evidence, while the evidence at hand points elsewhere.**
- Where: `README.md:54` "The excess of drag is at least partly the mesh"; `README.md:56` "we did not measure the difference on this mesh". Softer in `naca0012_10deg_nasa_codes_sa/README.md:42`.
- What is true: line 54 rests on the step from 49,152 to 196,608 cells only. (Left out: results of unpublished work.) The run on 786,432 cells made for this case (`results/n0012_a10_fine`) was still on its second mesh at 21:43, so I cannot judge it.
- Correction: replace line 54 by what was measured ("the drag still fell by 4 % and 12 % with the last refinement; whether it falls further is not known"), and add the rows with NASA's form of the model. Do not name the mesh as a cause before the fine run is in.

**I5. `transonic/rae2822_case6`: "most of that points to the angle of attack" is contradicted by a run that exists.**
- Where: `README.md:3`; `README.md:46` "A run at 2.54 degrees has not been made yet; nothing is claimed for it" (but line 3 claims it).
- What is true: the run is stored (`PRIV/validation/transonic_cases_20270101/results/case6_a254`). At 2.54 degrees the lift is right (+0.12 %; +2.24 % against the corrected value), the drag +2.85 %, but the shock is still 0.0326 of the chord too far forward, where it was 0.0410. The angle explains the lift and about a fifth of the shock error.
- Correction: add the run; say "the angle explains the lift but only a fifth of the shock's error; the rest is open".

(Two findings on work for papers that are not published yet are left out here.)

### Medium

**I8. `lattice_boltzmann/box_free_shear_layer/README.md:3`, and front page `README.md:135` "a grown layer mixes as known".** True for the weak start only (+0.7 % and -0.4 %). With the strong start, the same page's `:28, :29` are 18.6 % and 23.7 % low, and `:38` says it ends below the known range. Say "with the weak start".

**I9. `code_verification/hydrofoil_made_up_flow/README.md:3`.** The sentence lists what is not second order and leaves out two failing rows: laminar friction (1.35, `:25`) and condensing vapour (1.51, `:26`). As it stands a reader takes both for second order. Add them, with "partly through the test itself".

**I10. `code_verification/hydrofoil_time_step_order`.** `README.md:3` "without its correction step the second-order scheme falls back to first order": its own `:38` has 1.95 for the vapour volume. Write "for lift, drag, density and composition". Also, the table takes the tighter limit of 0.2 but sets the one row that fails it (lift, 0.13, `:35`) to "for information"; the verdict AGREES depends on that. The text explains it (`:41, :46`); the verdict should be "partly", or the limit written beforehand (two of three loads) should be the one in the table.

**I11. "Partly" is given to cases where nearly everything fails (`tools/validation.jl:56`).** One row inside is enough: `gpu_body_wall` 1 of 13, `hydrofoil_made_up_flow` 2 of 12, `naca0012_6deg_transition_two_codes` 1 of 4, `box_free_shear_layer` 1 of 3, `odd_even_pressure` 1 of 3. Print the count in the index ("partly, 1 of 13").

**I12. `lattice_boltzmann/gpu_shock_tube_39_directions/results/errors.csv:2` "mean error between the ends of the waves".** `setup/shock_tube.jl:25` averages over |x| < 1.05 times the shock's path + 0.1 on both sides, so undisturbed gas is counted on the expansion side. Between the real ends the errors after 24 steps with the low floor are 8.12 % in density (page 5.75), 35.9 % in speed (25.1) and 13.5 % in pressure (9.69) (`I/i2_exact.out`). The verdict stays. Correct the label or the range.

**I13. `transonic/rae2822_case9/README.md:30`, `rae2822_case10/README.md:30, :37`: "worst tap (at the shock)".** In all three it is the tap at x = 0.0271, next to the nose (-0.283, -0.363, -0.328). Case 9 `:48` also says that ahead of the shock "the curves lie on the taps"; this tap does not.

**I14. `transonic/nlf0416_re4m_transonic_solver/README.md:38`.** It says the report's curve does not reach 0 degrees on the lower side. By my reading, the lower curve of figure 9(d) begins at a lift of about 0.45 at x about 0.52, and stands near 0.53 at our lift of 0.485. Ours is 0.517. The point can be compared, and it agrees.

**I15. `transonic/naca0012_6deg_transition_two_codes/case.toml:11` `tuned = "nothing"`.** Rule B4 of `studies/cross_20261230/R3.md` judged the transition rule by its nearness to JXfoil's 0.970 on the lower side, which is this case's reference. Say so.

**I16. `transonic/naca0012_re6m_largest_lift`.** The row that decides (`:24`) comes from a slowly rising angle. The only settled fresh start, at 18 degrees, gave 1.539, 5 % below the tunnel's largest lift. It stands only in the text (`:43`). Add it to the table for information.

**I17. `lattice_boltzmann/box_channel_retau2000/README.md:42` "the mean speed is right within 1 % there".** The page for 5200 has +2.6 % with 40 cells. Write "within 1 % on the finer cells, 2.6 % with 40".

**I18. `transonic/rae2822_case10/README.md:52`.** The page gives the reason for deciding at Mach 0.750, and says what 0.754 gives. It does not say that the written plan had it the other way round: `PRIV/validation/transonic_cases_20270101/limits/case10.txt` "The verdict rests on this run" (0.754), and for 0.750 "for information only"; `case10_m750.txt` "no verdict". The change goes against our own interest, so it costs nothing to say it. Besides, the report does more than give "no correction of the Mach number": item 6.2.2 says the blockage was set to zero through the width of the slots. This speaks for the tunnel's own Mach number in all three cases and should be quoted, also in Cases 6 and 9, which use +0.004.

### Small

**I19. `lattice_boltzmann/octree_sphere_re100/README.md:41`** "The error about halves ... should fall to a quarter. We do not know why." A good part is the narrow box: about 1.1 % of drag does not depend on the cells (`:28` against `:26`). Without it the error falls by 2.9, order 1.5.
**I20. `lattice_boltzmann/octree_cylinder_in_square_channel/README.md:16`** says 213,000 and 719,000 cells; `results/steady.csv:5, :6` and the raw files have 205,376 and 686,112.
**I21. `lattice_boltzmann/box_nasa_hump/README.md:40-49, :54`.** The table of published runs leaves out two eddy-resolving ones of the same source (DDES +57.2 %, DDES with made-up eddies +31.2 %) without a word. Without them ours looks more usual than it is. "All published runs that resolve the eddies" means those in the table.
**I22. `lattice_boltzmann/octree_taylor_green/README.md:34`** "about one to two per cent" at aeroplane speeds: nothing in the case shows it. Give the source or drop the figure.
**I23. `code_verification/transonic_exact_matrix`.** `README.md:3` "to 3 parts in a billion": for a single equation the worst is 4.6e-8 (`:24`). Say "all equations together". `reference_kind = "own earlier result"` is wrong: the reference is differences of the same equations.
**I24. `code_verification/transonic_time_step_order/README.md:3, :42`** give the cause (the steps do not follow the sound) as a fact. It is likely, but no run tests it. Write "probably".
**I26. `transonic/naca0012_re6m_two_solvers/README.md:17`** "six angles": seven were run; 20 degrees (lift 1.247) is left out without a word.
**I27. `code_verification/bubble_collapse_and_oscillation/README.md:3`** "the exact frequency": the period is read in steps of 0.05 % of itself, so a difference of 0 % means "within 0.05 %". The radius limit (`:28`) was set with the report; the page says so, `case.toml` does not.
**I28. `code_verification/transonic_free_stream_and_source_terms/README.md:46`** "That matters in no flow" is an opinion. Write "2e-12 is far below the other errors of the scheme".

Two remarks without a number. Where an order is above 2, the tables show a shortfall of 0 (`code_verification/taylor_green`, `octree_taylor_green`, `thermal_vortex`); all three pages say so. And the front page, `README.md:9`, "in quiet tunnels at moderate lift it is mostly within 5 %", cites `low_speed/nlf0416_re4m`, whose disturbance level was fitted to that tunnel; with the default the private records say 9 to 14 % low at 4 to 8 degrees. That line belongs to the other reviewer.

## 3. What I worked out or compared myself

| Claim | Author's figure | Mine | Verdict |
|---|---|---|---|
| RAE 2822 free-air angles from page A6-6 | 2.54, 2.78, 2.81 degrees | 2.541, 2.783, 2.807 | right |
| RAE 2822 loads, moments, shocks, mean pressure distances, from the raw files | as in the tables | the same | right, except I2, I3, I13 |
| RAE 2822, taps and table 6.2 against the page images | | the same | right, except the tap of I2 |
| NASA's tables for NACA 0012 (three cases) | | the same | right |
| Ladson, mean of three grits | 1.62 at 17.2 degrees | 1.6227 at 17.17 | right |
| OAT15A, 67 taps at 2.5 and 3.0 degrees against ONERA's file | | the same | right |
| OAT15A, our shock | 0.567, 0.578 | 0.5673, 0.5782 | right |
| NLF(1)-0416 transition, figures 9(d) and 11(d), read by eye | | the same within the stated 0.02 | right, except I14 |
| NACA 0012, two solvers: mean pressure distance, printed 0.0200 with limit 0.0200 | agrees | 0.01996 | right, by 0.2 % of the limit |
| Exact shock tubes of Sod and Lax, shock place | 0.8504, 0.8223 | 0.850431, 0.822312 | right |
| The same, mean errors of the 200-cell run | | the same to all printed digits | right |
| 39-direction tube: step, time, shock | 0.01701, 0.40825, 0.7153 | 0.017010, 0.40825, 0.7153 | right; range of the mean see I12 |
| Vortex: density in the middle | 0.4938 | 0.49381 | right |
| Wavy wall without friction, solved by another method | table of the case | mean distance 0.0155 from it, as the wall distance of its points explains | right |
| Channels: mean speed of the direct simulations | 19.99, 21.80, 24.10 | 19.98, 21.79, 24.10 | right |
| Hump: 126 pressures, 135 frictions, 392 speeds against NASA's files | | the same | right |
| Flat plate: 301 rows against NASA's files; order; value carried on | 1.06; 0.002712 | 1.06; 0.002712 | right |
| Cavity, both Reynolds numbers, against Marchi's table | | the same | right |
| Growth of the mixing layer in two cited papers | 0.012 to 0.022 | the same numbers stand in them | right |
| Laminar plate: the solver's relations | shape 2.568, friction 0.666 | 2.5681, 0.6660 | right |
| Bubble: collapse time, period | 0.9147, 3.0659 | 0.914681, 3.06588 | right |
| Orders of three made-up or exact flows, the time step and Taylor-Green | 66 values | the same to all digits I kept (4 to 9) | right |
| Twelve `code_verification` cases: stored numbers with five or more digits looked up in the raw files of October and today | 5,468 | 5,341 found. The others are logarithms, orders and ratios worked out from them, except five of `one_answer_several_ways/results/steady_mode.csv`, from a run of 23 December; its lift and drag stand in the public studies `studies/high_lift_drag` and `studies/coupled_controls` | right (`I/i9_trace.out`) |
| Cylinder, sphere, tubes: numbers in the raw logs | | the same | right, except I20 |
| `validation.jl check` on my 66 cases | 66 without fault | 66 without fault | right |

### Repeats with the commands of the cases (2 processor threads)

| Case | Time | Outcome |
|---|---|---|
| `bubble_collapse_and_oscillation` | 3 s | all five tables identical |
| `thermal_shock_tubes` | 76 s | all numbers identical |
| `transonic_free_stream_and_source_terms` | 146 s | all five tables identical |
| `laminar_layer_exact` | 112 s | all 111 numbers I compared (relations, separation, growth of the waves) are identical |
| `older_solver_small_tests`, source term only | 13 s | errors and order of the plain law identical |
| `octree_shear_wave`, `octree_taylor_green` (one common test) | stopped by my limit at 400 s, nothing printed by then | not repeated. `setup/how_to_run.md` promises about 3 minutes with the same two threads; the machine was busy |
| `poiseuille` | stopped by my limit at 400 s | 8, 16 and 32 cells identical; 64 cells not reached |
| `thermal_vortex` | stopped by my limit at 400 s, after two of five runs | one cell size, 32 and 64 cells: errors, lowest density and mass identical; the other three runs not reached |

## 4. Which case got which check

Every one of the 66 pages was read in full against its own table, `case.toml` and SOURCES.md (point 3 of the commission). The other checks:
**R** reference compared with its source, or the exact solution worked out again. **T** our numbers traced to raw files or to the printed study. **N** our derived figures worked out again. **S** set-up read and the program it runs identified. **P** repeated.

| Case | Checks | Findings |
|---|---|---|
| `transonic/naca0012_10deg_nasa_codes_sa` | R | I4, I6 |
| `transonic/naca0012_6deg_transition_two_codes` | T | I11, I15 |
| `transonic/naca0012_re6m_largest_lift` | R T | I16 |
| `transonic/naca0012_re6m_nasa_codes` | R T | I4, I6 |
| `transonic/naca0012_re6m_two_solvers` | N (one row) | I26 |
| `transonic/nlf0416_re4m_transonic_solver` | R T | I1, I14 |
| `transonic/oat15a_2p5deg_time_marching` | R | none |
| `transonic/oat15a_mean_pressures` | R N | none |
| `transonic/rae2822_case10` | R T N | I3, I6, I13, I18 |
| `transonic/rae2822_case6` | R T N | I2, I3, I5, I18 |
| `transonic/rae2822_case9` | R T N | I3, I6, I13, I18 |
| `transonic/rae2822_case9_time_marching` | R | I3 |
| `lattice_boltzmann/box_channel_retau1000`, `_retau5200` | R N | none |
| `lattice_boltzmann/box_channel_retau2000` | R N | I17 |
| `lattice_boltzmann/box_flat_plate_friction` | page only | none |
| `lattice_boltzmann/box_free_shear_layer` | R | I8, I11 |
| `lattice_boltzmann/box_naca4412_stalled` | R (12 pressures) | none |
| `lattice_boltzmann/box_nasa_hump` | R | I21 |
| `lattice_boltzmann/box_patch_consistency`, `box_tilted_wall_exact` | page only | none |
| `lattice_boltzmann/box_wavy_wall_potential` | R (own solution) | none |
| `lattice_boltzmann/gpu_body_wall` | page only | I11 |
| `lattice_boltzmann/gpu_moving_plate` | R (layer thickness) | none |
| `lattice_boltzmann/gpu_refined_viscosity`, `gpu_refinement_translation` | page only | none |
| `lattice_boltzmann/gpu_shock_tube_39_directions` | R T N S | I12 |
| `lattice_boltzmann/octree_channel_wall_function` | R N | none |
| `lattice_boltzmann/octree_cylinder_in_channel` | R T | none |
| `lattice_boltzmann/octree_cylinder_in_square_channel` | T | I20 |
| `lattice_boltzmann/octree_level_interface`, `octree_stabiliser_damping`, `octree_tilted_channel` | page only | none |
| `lattice_boltzmann/octree_shear_wave` | page; repeat not finished | none |
| `lattice_boltzmann/octree_sphere_re100` | R T N | I19 |
| `lattice_boltzmann/octree_taylor_green` | N; repeat not finished | I22 |
| `lattice_boltzmann/thermal_normal_shock` | R S | I7 |
| `lattice_boltzmann/thermal_shock_tubes` | R T N S P | I7 |
| `lattice_boltzmann/thermal_vortex` | R S P (two of five runs) | I7 |
| `code_verification/blunt_edge_mesh_check`, `cad_export_roundtrip`, `exact_sensitivities`, `far_field_vortex`, `small_disturbance_growth` | S | none |
| `code_verification/bubble_collapse_and_oscillation` | R S P | I27 |
| `code_verification/cavity_re100`, `cavity_re1000` | R T S | none |
| `code_verification/couette_distorted`, `mms_closed_box`, `mms_periodic_box`, `time_step_order` | T N S | none |
| `code_verification/flat_plate_nasa` | R T N S | none |
| `code_verification/hydrofoil_exact_derivatives` | S; 99 rows counted, largest 0.044 % | none |
| `code_verification/hydrofoil_made_up_flow` | S | I9, I11 |
| `code_verification/hydrofoil_time_step_order` | S | I10 |
| `code_verification/laminar_layer_exact` | R S P | none |
| `code_verification/odd_even_pressure` | T S | I11 |
| `code_verification/older_solver_small_tests` | S, P (source term) | none |
| `code_verification/one_answer_several_ways`, `processor_and_card` | T S | none |
| `code_verification/poiseuille` | T S P (three of four meshes) | none |
| `code_verification/taylor_green` | R T N S | none |
| `code_verification/transonic_exact_matrix` | S | I23 |
| `code_verification/transonic_free_stream_and_source_terms` | R S P | I28 |
| `code_verification/transonic_time_step_order` | S | I24 |

**Does each code test exercise the program it names, and could it have failed?** Yes as far as I can see. All set-ups load the production files named on the page; the made-up-flow tests run the scheme that the solver uses by default; the transonic free-stream test calls the production routines. Several pages show a counter-example that does fail (stabiliser, zigzag, hydrofoil switches, plain step).

**Hygiene.** No personal names of ours, mail addresses, machine paths or campaign words in the text files of the three areas, nor in the pictures' and CAD files' text. No PDF is tracked by git. ONERA's data carry their conditions of use.

## 5. What I did not check

- No flow solver was run again: no graphics card, no transonic, hydrofoil or low-speed airfoil run. Those numbers are traced, not repeated.
- "Page only" cases above: their numbers were not compared with raw files.
- The raw files of the hydrofoil cases, `exact_sensitivities`, `far_field_vortex`, `small_disturbance_growth`, `transonic_exact_matrix` and `transonic_time_step_order` were not compared number by number.
- Nagib's constants for the flat plate stand in the cited paper as a picture; I did not read them off. The stress of Almagro, and the friction and mixing of the hump, were read from figures by the builder; I did not read them again. In the NACA 4412 profiles I looked at the zones only.
- Some set-ups cannot be repeated by an outsider as they stand: the hydrofoil cases need stored flows or shapes that are not in the repository (`hydrofoil_time_step_order/setup/run.md` says its recipe is untried), `cad_export_roundtrip` needs the program Gmsh, and the one-piece mesh of `blunt_edge_mesh_check` and the turbulent pair of `far_field_vortex` came from internal tools. I did not try them.
- I searched twice for a source of Mach 0.754 in Case 10 and found none; a page of TU Berlin uses 0.75 and 2.8 degrees, which supports the page's choice.
- The runs still going for `rae2822_case6` and `naca0012_re6m_nasa_codes` were not in the tables I judged.
