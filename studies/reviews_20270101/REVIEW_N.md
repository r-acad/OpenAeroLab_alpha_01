# Review N: eleven exact-solution and XFOIL pages, numbers traced to their source

Started Saturday 2 January 2027, 06:11, Madrid time; finished 06:53. Reviewed: branch `validation-cases`, folder `Validation/` in `TEMP_DELETEABLE/val1` (commit ef580b3), eight cases of `lattice_boltzmann/` and three of `panel_method/`. Julia only, one process with one thread, no graphics card. My scripts and their printed output are in `N/`.

Paths below are relative to `Validation/`. LB = `lattice_boltzmann`, PM = `panel_method`.

## Verdicts

| Case | Verdict | Why |
|---|---|---|
| LB/octree_shear_wave | ACCEPT WITH CHANGES | numbers exact; two sentences do not fit them (findings 8, 9) |
| LB/octree_stabiliser_damping | ACCEPT | all 18 viscosities equal my theory to 5e-7 (remark 14) |
| LB/octree_tilted_channel | ACCEPT WITH CHANGES | claims wider than the test; one row cannot fail as meant (finding 3) |
| LB/octree_level_interface | ACCEPT WITH CHANGES | one false statement on the mass; the vortex check does not separate good from none (findings 1, 6) |
| LB/box_patch_consistency | ACCEPT WITH CHANGES | the checks are blind to the patch's known fault, and one row tests a wall that is not in use (finding 5) |
| LB/box_tilted_wall_exact | ACCEPT WITH CHANGES | numbers right; the statement on the version is false (finding 7) |
| LB/gpu_body_wall | ACCEPT WITH CHANGES | the main message stands; the only row that agrees rests on a reference that is too low (finding 2) |
| LB/box_flat_plate_friction | ACCEPT WITH CHANGES | the reference law is also the inflow's recipe, and this is not said (finding 4) |
| PM/xfoil_fixed_lift_and_hinge_moment | ACCEPT WITH CHANGES | one count is wrong, to our disadvantage (finding 10) |
| PM/xfoil_geometry_tools | ACCEPT | everything reproduced, in both programs (remark 15) |
| PM/xfoil_inverse_design | ACCEPT | everything reproduced, in both programs (remark 16) |

No number that carries a verdict was found to be wrong. The findings are about what the numbers are compared with and what is concluded from them.

## Findings, most serious first

### Wrong or misleading

**1. octree_level_interface: "a gentle flow gains less (0.001 % in a passage)" is false.**
- Where: LB/octree_level_interface/README.md line 45; setup/how_to_run.md lines 16 and 22 ("a small smooth flow", "a gentler flow").
- True: the repository's test uses the same flow as the judged row (density waves of 1 %, speed 0.03). It prints the mass every 32 coarse steps. One passage of the box takes 32/0.03 = 1067 fine = 267 coarse steps, so what it prints is the gain in 0.12 of a passage, and the whole test lasts 1.2 passages.
- Shown: I ran that flow with the public solver over six true passages (`N/mass_passages.txt`): 5.5e-6, 7.0e-5, 9.3e-5, 9.9e-5, 1.01e-4, 1.01e-4; largest gain in one passage 6.5e-5, the judged figure. In 32 coarse steps 1.04e-5, the page's "0.001 %".
- Also: without the density waves the gain is the same (6.5e-5), so the row's name "density waves of 1 %" points to the wrong cause. With the solver's default stabiliser (0.98) it is 4.6e-5.
- Correction: delete the half sentence; write that the public test sees only the first passage and allows 1e-4.

**2. gpu_body_wall: the one row that agrees, and with it the verdict PARTLY, rests on a reference that is too low.**
- Where: LB/gpu_body_wall/README.md line 35 ("−6.10 %, agrees"), lines 3, 45 and 50 ("good to about 3 %"); reference/SOURCES.md line 10; case.toml line 14; index line 141 ("partly (1 of 13)").
- True: plate and layers fill a part of the box (240 cells high, frictionless top and bottom, fixed inflow), so the stream beside the plate is faster than 0.08. From the raw fields, 30 to 40 cells from the surface, it is 1.07 to 1.08 times that after 1200 steps and 1.11 to 1.12 times after 2400 (`N/body_wall.txt`). The page divides by this speed when it reads the place of the wall, but not when it computes the exact friction.
- Effect on the friction from the stress tensor:

| First cell | page, 1200 / 2400 steps | reference with the speed the stream has | against the friction I read from the flow's own profiles |
|---|---|---|---|
| 1/4 | +24 / +27 % | +15 / +13 % | +17 / +16 % |
| 3/4 | +18 / +19 % | +9 / +5 % | +11 / +8 % |
| 7/8 | −6 / −3 % (agrees) | −13 / −15 % | −8 / −10 % |

  So the row at 7/8 sits on or beyond the 10 % limit, and the one at 3/4 may be inside it. Which rows agree cannot be decided with this box.
- Not affected: the place of the wall (0.64 to 1.34 cells inside the fluid, reproduced) and the finding that the default friction is far too low (0.21 to 0.76 of the page's reference, 0.19 to 0.71 of the corrected one).
- Correction: compute the reference with the speed beside the plate, or state an uncertainty of 10 to 15 % and mark the three stress-tensor rows "not decided". Without them no row agrees, and the verdict is not PARTLY.
- Small, line 46: "on every mesh" is concluded from the program's rule, not measured; case.toml line 12 says that no other mesh was run.

**3. octree_tilted_channel: "at any angle to the grid" is wider than the test, and the friction row cannot show a wall in the wrong place.**
- (a) Where: LB/octree_tilted_channel/case.toml line 15, README.md lines 3 and 6, index line 154. The plates are turned about the flow direction only, so the stream always runs along a line of the grid (`tools/tests/q19_octree_poiseuille.jl`, function `channel`; said only in setup/how_to_run.md line 14). On a wing the stream runs up and down a sloping wall, across the grid. That is not tested here. Write "at any angle about the flow direction".
- (b) Where: README.md lines 6 and 27. In a steady channel the force on the walls equals the driving force by the balance of momentum, wherever the walls act. The page's own coarsest case shows it: wall 0.059 cells off, speed 5 % off, friction error 3e-6. That remainder is what is left of the start after the run's length, 8/π² exp(−5π²/4) = 3.55e-6, and equals the stored 3.550e-6 and 3.555e-6. The row tests the adding up of the force (useful), not whether the wall "gives the right friction".
- (c) One viscosity only (relaxation time 0.8, a thick fluid); said in how_to_run.md line 15, not in the README. Interpolated walls often move with the viscosity, so it belongs under "What to keep in mind".

**4. box_flat_plate_friction: the law that judges the friction is also the recipe of the inflow.**
- Where: LB/box_flat_plate_friction/README.md lines 3, 6, 9, 43; case.toml lines 11 and 15; index line 134.
- True: `solvers/turbulence_box/inflow.jl`, function `layer`, sets the friction speed of the given layer from this very law at the layer's own momentum thickness. Read 3.5 cells above the wall, that profile gives the wall law a friction of 1.004 (400 cells), 1.006 (300) and 1.013 (200) times the law (`N/plate.txt`, part D). One chord is ten layer thicknesses. A layer that did not change at all would pass the limit of 10 %.
- So the case shows that the made-up eddies do not spoil a correct layer over ten thicknesses. It does not show that the box finds the right friction by itself. The page should say this; nothing in it does.
- In its favour: between 0.5 and 1.5 chord the momentum the layer loses is 0.96, 1.02 and 0.96 of what the wall friction takes (three new runs, my reading, pressure and eddy stresses along the stream left out). That check is independent of the law and worth adding.

**5. box_patch_consistency: the page does not say that these checks passed on a version that then failed.**
- Where: LB/box_patch_consistency/README.md lines 3, 14, 42; case.toml line 15.
- True: versions 10 and 11 met the checks with the stream, the wave and the vortex, and version 11 then gave a pressure jump of 0.13 to 0.24 at the patch's front in the run behind the drop. The project's own plan says why (`validation/lbm_hump_20261229/PLAN.md`, 31 December 01:53): "Rules P1 to P3 used thick fluid and 200 to 700 steps, so they could not see it." The page tells of the fault and that the checks run without the later damping, but not that they are blind to it, nor that the default (0.98) was not checked here.
- Line 29, the laminar channel: it runs `box.jl` with `wall=:noslip`. `test_box.jl` line 2 says of this wall that it "breaks down: vbox.jl's took its place"; `vbox.jl` and `hbox.jl` do not use it. The row says nothing about patches or about the wall in use. Remove it, or name the wall.
- Line 28: the error is that after one single step (reference/SOURCES.md says so, the README does not).
- Lenient but honest: the vortex only has to be no worse than on coarse cells alone.

**6. octree_level_interface: the vortex check cannot tell a good change of cell size from no fine cells at all.**
- Where: LB/octree_level_interface/README.md lines 26 to 28, 34, 35. With coarse cells everywhere the vortex meets all three limits too: peak +0.71 % (limit 1 %), place 0.20 cells (limit 0.64), pressure noise 0.34 % (limit 1 %, in `levels.log`, not on the page). The comparison that does say something is the other one on the page: with fine cells in the middle the errors of peak and place are 0.29 and 0.24 of that.
- Correction: one sentence under "What to keep in mind".

**7. box_tilted_wall_exact: "the public solver at 73f5227 differs from it in remarks only" is false.**
- Where: LB/box_tilted_wall_exact/case.toml line 5.
- True: the stored results are of 28 December, 22:32 and 22:33, made with code v25 (`results/vplug_v25.txt`). After that the equilibrium itself was changed (v27: the missing fourth-order part for nineteen directions, `ISO` in `box.jl`), as was the handling of a given mixing.
- Shown: I repeated six linear-shear and four uniform-stream cases with the public code. The largest errors are the same to the printed digits at 14 degrees (1.4e-3) and within 1e-5 at 45 degrees (1.9e-4 for 2.0e-4); the uniform stream stays within 1e-13. All conclusions stand.
- Correction: run both programs again (a few minutes) or write "version 25 of 28 December; ten of the 24 cases repeated with the public version, same to about 5 %".

### Small

**8. octree_shear_wave, README.md line 34:** the default stabiliser "adds 0.1 to 0.6 % of viscosity on these meshes". That holds for relaxation time 0.53. At the two relaxation times of this page it adds 0.06 to 1.0 % (32 cells, 0.505: 1.28 % in all, as the sister page prints).

**9. octree_shear_wave, case.toml line 15 and index line 150:** "within 0.1 % …, also in single precision" goes against the page's own line 35, by which 32-bit results move by 0.3 % with the start. By theory the errors are 0.074 and 0.079 %; the 32-bit figures 0.055 and 0.002 % are nearer to zero by rounding. Write "within 0.1 % in double, 0.3 % in single precision".

**10. xfoil_fixed_lift_and_hinge_moment, README.md line 3:** the moment equals XFOIL's to six decimals in 13 of 14 cases, not 11; 11 is the count with both forces included. The fourteenth differs by 0.000002 (0.98 %). Four of the 14 moments are smaller than the limit 0.002, so a result of zero would pass there; the page half says so (line 36). The quantity in the title, the angle at a given lift, has no limit, so AGREES rests on the other rows; 0.008 degrees is about 0.001 in lift and would meet the common 1 %.

**11. box_flat_plate_friction, lines 9, 31, 32, 40, 41:** the 0.823 belongs to 0.3 of the nominal thickness; our stress is read at 0.3 of the thickness at 99 % of the speed, which is 0.909 of the nominal one. Like for like the value is 0.846 (`N/plate_stress.txt`; 0.864 with my own profile, log law and Coles' wake). Then 400 cells are 0.03 too high, not 0.05, and 200 cells 0.15 too low, not 0.13.

**12. The same page, lines 27 and 41:** only the stress of the resolved eddies is read; the share of the eddy model is not in it, while the 0.823 is the whole stress. Say so.

**13. The same page, line 15:** the given layer has a momentum-thickness Reynolds number of 9,147 (run log), not about 9,900; 9,900 to 10,500 is reached near one chord. The tables' note on the setting "hump" leaves out `law=1`, which how_to_run.md names.

**14. octree_stabiliser_damping, README.md line 39:** "Waves of 16 cells and shorter are the ones that suffer" is too mild: at viscosity 0.0003 a wave of 32 cells decays 5.7 % too fast with the default, also beyond the limit of 3 % (my theory, which gives the 18 measured values to 5e-7).

**15. xfoil_geometry_tools, line 15:** five of the "37 changes of a section" change nothing (four only print numbers, one returns to the start). The counts 407 and 383 of 425 (line 35, "not repeated here") I did repeat: confirmed with the present version.

**16. xfoil_inverse_design:** at single points at the nose or the trailing edge the surface speed of the two programs differs by up to 0.010 of the stream's (`battery_qdes_jx.txt`, last line). The page gives distances only.

## What I recomputed

| Case and claim | Page | Mine | |
|---|---|---|---|
| shear wave, 64-bit, 64 cells | 0.079 % | 0.074 and 0.079 % (eigenvalue of one step, own formulas) | reproduced |
| the same, 32 cells; 16 cells | 0.315; 1.14 % | 0.315; 1.140 % | reproduced |
| the same, 32-bit | 0.055 % | read in the log only | not checked (rounding) |
| stabiliser, 18 viscosities | up to 237 % | all to 5e-7 | reproduced |
| added viscosity, 16 cells | 0.00006, ten times that | 5.9e-5 to 6.5e-5; 6.5e-4 to 7.1e-4 | reproduced |
| tilted channel, 6 and 12 cells: speed, wall | 0.0500; 0.0594, 0.0102 cells | same, from the stored profiles | reproduced |
| the same, 24 cells | 0.00196; 0.0029 | log only, profiles not stored | not checked |
| order, worst angle | 1.84 | 1.84 from the printed errors | reproduced |
| parabola as reference | 1 − d² | stored column right to 1e-5 | reproduced |
| level change, vortex: peak, place | −0.203 %; 0.049 | −0.203 %; 0.049, from the planes | reproduced |
| the same on coarse cells | 0.706 %; 0.203 | 0.706 %; 0.203 | reproduced |
| mass, two flows, one passage | 6.51e-5; 3.54e-4 | 6.49e-5; 3.56e-4, run again with the public solver | reproduced |
| mass, "gentle flow" | 0.001 % a passage | 0.0065 % | **not reproduced** |
| channel with two sizes, friction | +1.03 % | +1.036 %, run again, sign confirmed | reproduced |
| shear wave across and along the change; uniform stream; noise | 0.54, 0.15 %; 5e-16; 0.274 % | read in the log; one-size values by theory | partly |
| patch, vortex ratio | 0.686 (0.0109/0.0159) | 0.687, from the fields | reproduced |
| patch: stream, wave, edge, mass | as in the logs | read in the logs | not recomputed |
| tilted wall, uniform stream; shear | 1.1e-13; 1.4e-3 | 4 and 6 of 12 cases run again | reproduced (see 7) |
| the same: shear from another start | not on the page | the same 1.4e-3 from a uniform stream | steady state confirmed |
| body wall, place, 7 runs, 2 times | 0.68 to 1.29 | 0.68 to 1.28 (14 profiles for each run and time) | reproduced |
| body wall, friction ratios | 0.21 to 0.76; 0.94 to 1.27 | the same from `forces.csv` | reproduced; reference see 2 |
| steady layer behind the front edge | 4 and 9 % | 4.3 and 8.7 % | reproduced |
| plate, friction over the law at one chord | +3.8, +4.3, +6.7 % | +4.4, +4.9, +7.1 % (my edge speed is a mean, the page's the greatest) | reproduced |
| plate, eddy stress at 0.3 | 0.74–0.78, 0.87, 0.92–0.96 | 0.74–0.79, 0.87–0.88, 0.92–0.96 | reproduced |
| plate, law's constants | 0.384, 4.127 | the same in arXiv 2312.01184, figure 2 | reproduced |
| plate, 0.823 | 0.823 | 0.823 at the nominal thickness | reproduced; see 11 |
| given lift, 40 lines: angle, drag, transition | 0.008°; 0.407 %; 0.0044, 0.0078 | the same | reproduced |
| hinge moment: gap; equal cases | 2e-6; 11 of 14 | 2e-6; 13 of 14 | gap reproduced, **count not** |
| geometry, 114 rows | 2.52e-6, 3.96e-5, 1.64e-7, 1.32e-5, 5.0e-7 | the same, own distances | reproduced |
| inverse design, 26 and 23 designs, 35 lifts | 2.86e-6, 1.19e-5, 9.26e-5, 7.72e-5; −0.00996 % | the same | reproduced |

**Are the XFOIL figures XFOIL's?** Yes. I ran XFOIL again on every case of the three pages: 54 lines of printed output, 37 changed sections, 21 panellings, 19 point operations, 26 whole-outline and 23 partial designs (one gives no result, then as now). All are byte for byte those stored in December (`N/repeats/README.txt`). The settings are those the pages name. The present JXfoil, with `BLModelParams(equations = :xfoil)`, repeats the hinge moments, the geometry and the designs in every printed digit, and the given lifts within 0.011 degrees and 0.41 % in drag of XFOIL (two lines flagged instead of three).

**Limits.** Written before the first run where the pages say so (GATES.md of 3 November, LIMITS.md, the two PLAN.md files); "after the run" is said where it is true. Two limits cannot fail in a useful way: the friction row of finding 3 and the hinge moment's 0.002.

## Not checked

- The pictures against their tables; the December plate runs beyond the ratios above; the 27 and 46 package tests the XFOIL page counts.
- No lattice-Boltzmann case was repeated at full size. The short repeats (closed box, channel with two cell sizes, wall tests) were small, but some programs ran one and a half to three minutes in all with translation, and the channel with two sizes may have passed the one minute I was given.
- The friction I read from the body-wall profiles comes from a fit of the error function and is good to a few per cent; it serves to show the size of the reference's error, not as a new reference.
- Nagib, Chauhan and Monkewitz (2007) itself was not read, only the later paper that reproduces its table.

Nothing outside `N/` and this file was changed.
