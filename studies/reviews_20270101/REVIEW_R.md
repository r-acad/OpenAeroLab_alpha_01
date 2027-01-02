# Review R: the CPU octree lattice-Boltzmann solver, branch octree-settings (bd4ae6f) against main (8b8047f)

Begun Saturday 2 January 2027, 12:12. This text, final: 14:38 (machine clock).

**Scope.** `src/octree_q19`, its guide and its tests `tools/tests/q19_*.jl`. I worked on copies of both versions (`TEMP_DELETEABLE/rev_r/new`, `/old`), with one Julia process of two threads, without the graphics card. I formed my view from the code and from my own calculations, and read the author's plan and the earlier review O afterwards. My scripts and their printed output are in `R/`, same name, `.jl` and `.txt`. Line numbers are those of bd4ae6f in `src/octree_q19/src/` unless another file is named.

Words used: a *cut link* is the short line from an air cell to its neighbour that the surface of the body crosses. *Relaxation time* is the number that sets the viscosity of a cell size; 1 is a special value at which the stored numbers of a cell hold no stress. U is the speed of the stream.

## Verdict

**bd4ae6f: ACCEPT WITH CHANGES**: findings 1 to 3 must be mended before it goes into main.

**195e516 (the repairs): ACCEPT WITH CHANGES.** Findings 1 to 3 are closed and the repairs broke nothing that I could find. One finding is still to be mended before main: the area of a half body (finding 18). Every case file that Aero Lab writes for a half body without a given area still holds half the area (`apps/ludwig_web/src/aero/case.jl:456`), and so does the solver's own default when the body passes the plane by rounding (`config.jl:470`). All coefficients in `forces.csv` are then twice too large, without a word. The rest is small, see "Look at the repairs".

## Recomputed

| Claim | Author's figure | My figure | Verdict |
|---|---|---|---|
| Half model with a symmetry plane = full model | 1e-13 or less | 22 cases of my own (body close to and through the plane, tilted thin plate, blocks of fine cells ending on the plane, three cell sizes, mirror meeting inlet, outlet, walls and slip walls, relaxation time 1, two other subgrid models): speed off by at most 1.6e-15 U, force by at most 1e-14 (`b2_mirror`, `b3_mirror`); in 32 bits 9.2e-07 U and 2.9e-06 | reproduced |
| The same with the wall function | "the sampling point stops at the plane" (guide) | 5.0e-07 U, force 6.6e-08; with the pressure-gradient term 4.4e-04 U, force 1.7e-05 | small, guide says so for the sampling only |
| `slip` is a mirror | to rounding | quarter sphere with symmetry plane and slip wall: 8.8e-03 U, force off by 0.9 %; 32 bits 3 % | **not reproduced**, finding 5 |
| Moments summed at the place of every cut | 1.1e-15 | force and moment summed again link by link with my own code: 3.9e-16 and 6.7e-15; small body far from the moment point: moment = lever x force to 3e-16 (`c1_moments`) | reproduced |
| Turning by both angles | nose up positive | the wind seen by the body is the textbook one for alpha 10, beta 20 | reproduced |
| Stop and resume gives the unbroken run | difference 0 | 3 cell sizes, wall function with its averages and pressure gradient, three stops, means started before the stop, mass control, one cell size: flow, loads and pictures the same to the last bit (`e1_resume`). Means differ when a stop is no multiple of the output interval | reproduced, with findings 2, 11 and 12 |
| Stress near relaxation time 1 right | ratio 1.0000; flow off by 0.0026 % | only when the run STARTS from the exact flow (0.0002 and 0.001 %); from the start a real run has: 1.4 % and 6.0 % | **not reproduced**, finding 1 |
| Without that repair | 3.7 % | 4.2 % and 4.1 % at the end, whatever the start | reproduced |
| Stress at a change of cell size with eddy viscosity: 0.38 and 0.41 | 0.3805 and 0.3868 (viscosity ratio 15); 0.38 and 0.41 from review O | 0.44 and 0.42 with an eddy viscosity of 4.4 and 11.7 times the air's (`h1_modelled_shear`) | reproduced in kind and size |
| No stored case file refused | 35 files, 0 refused | the author looked in `validation` only. In `studies` and `results` there are 25 more: **4 refused** (`d2_stored`) | **not reproduced**, finding 4 |
| Stored files read as before | same but for `collision: rr` | same but for `collision: rr` (1.0 instead of 0.98, said in the log) and the start of the means (`d4_new`, `d4_old`) | reproduced |
| Step no slower | 16.0 against 19.9 ms | no difference beyond the scatter of a busy machine in three ordinary cases; near relaxation time 1 about a tenth slower (`f1_speed_new`, `_old`); memory taken in a step 41,168 against 40,784 bytes, no growth with the mesh | reproduced |
| Periodic cases, and open ones with the plain collision, unchanged to the last bit | yes | yes in 32 and 64 bits, away from relaxation time 1 (`i3_bits_new`, `_old`); an open case with the app's settings changes by 0.06 % in force | reproduced |
| Viscosity added by the stabiliser | 0.91, 0.23, 10.0, 2.5 % | 0.910, 0.230, 9.985, 2.516 % (the repository's test run by me, `faults/asis_q19_octree_step.txt`) | reproduced |

## Findings

### Wrong result

**1. Near relaxation time 1 the stress is taken from cells that the run never fills.**
- Where: `coupling.jl:99-106` (`donor_moments`, through `velocity_gradient`), used by both transfers; switched on by `near_one`, `coupling.jl:37`.
- What: the slope of the velocity in a cell reads its six neighbours. At the rim of a transfer some of those neighbours are cells under finer cells, or ghost cells, that no transfer writes. They keep for ever the speed given at the start. In the test's mesh this is so for 128 of 512 giving cells of the coarse size and 512 of 2,560 of the fine size (`r2_unwritten`).
- Case: plane shear between a wall and a moving face, the mesh of the new test G2.8, run until steady (`r1_near_one`, and `r1_near_one_old_code` for main). Largest error of the speed, in per cent of the stream:

| Relaxation time 1 in the | started from the exact flow | from the uniform stream (every real run) | from rest | main, any start |
|---|---|---|---|---|
| coarse cells | 0.0002 | **1.36** | 1.36 | 4.20 |
| fine cells | 0.001 | **5.98** | 6.27 | 4.10 |

- So with fine cells near 1 the repaired version is worse than main. Proof of the cause: starting from the exact flow and changing nothing but those never-filled cells gives the same errors (1.36, 1.36 and 8.92 % for the values 0, 1 and 4 U in the coarse case; 6.27, 5.98 and 33.9 % in the fine one); the steady state depends on a number that should play no part.
- With a body (sphere of 10 cells, slow flow, `late_a_near_one_body`): the drag moves by 1.29 % with the meaningless number when the fine cells are at 1, by 0.005 % when the coarse ones are, by nothing away from 1. A shear wave dying out through a slab of fine cells is off by 11 % (coarse cells at 1) and 42 % (fine cells at 1) of what is left of it, against 0.7 % away from 1; main is off by 60 and 59 % (`late_a_old`), and its drags are 9 and 6 % lower (1175 and 675 against 1289 and 717 on the repaired version).
- Reach: only meshes with one cell size between relaxation times 0.95 and 1.05: small, slow or test flows. Thin-air cases are not touched.
- The commit says "the same flow is right to 0.001 %" and the guide "without a subgrid model both carry the same". Both hold only from the exact start.

**2. A `--resume` that is refused has already cut the histories and replaced the mesh.**
- Where: `run.jl:119` (mesh rebuilt and written over) and `run.jl:139` (`cut_histories!`) come before the checkpoint is checked in `run.jl:141`.
- Case (`e2_resume_refuse`): a finished run, viscosity changed by mistake in its file, `--resume`. The message is right ("belongs to another case"), but `forces.csv` has gone from 45 to 20 rows and `mesh.oct` is another file. The same loss of rows with a checkpoint of the earlier format, which is what every owner of an old run will meet who tries to continue it. Main replaced the mesh too, but cut nothing.

**3. Settings are still dropped or overruled without a word.** The guide and the commit say that no setting is ignored (`d1_settings`).
- Names at the top of the file are never checked (`config.jl:155-162` looks inside `octree_q19`, `basic` and `advanced` only). `Advanced:` or `advancd:` instead of `advanced:` drops the whole block: the box is 13.0 x 8.5 x 8.25 m where about 3 m was asked, nothing in the log. So do `basics:` and a `velocity:` at the top.
- Two places that contradict each other are settled in silence (`config.jl:307-339`): `symmetric_analysis: true` with `y_min: slip` gives a mirror without doubled loads, so **half the loads** of a half body; `ground` with `y_min: freestream` gives no ground; `periodic_y: true` with `mesh.periodic: [false, false, false]` gives slip walls; `z_walls: noslip` loses against `z_min: slip`.
- `basic.aoa`, `basic.velocity` and `basic.simulation.num_steps` are named in the log, and the run goes on at angle 0, at the default speed and for 1,000 steps. This is what the guide says it does.

### Misleading

**4. Four stored case files are refused, though the solver does what they ask.** `octree_q19.sponge.faces: farfield` is missing from the list of former names (`config.jl:114`). Hit: `studies/C212/D3Q19_A14_35MS_WM_20261114` (L5_38p4mm, L5_38p4mm_no_projection, L6_19p2mm, L7_9p6mm).

**5. A slip wall is not an exact mirror where it meets an inlet or outlet** (guide: "`slip` (a mirror)", "a half model gives the loads of the full one to rounding"). Only the symmetry plane is taken out of the corner rule (`stream.jl:265`); a slip wall that meets an outlet gets the free-stream rule there. Quarter sphere with symmetry plane and slip wall, 60 steps: 0.9 % in force. Half sphere on a slip wall, 600 steps (`b4_slip`): **2.8 % in force and 0.20 U in the cells of the outlet edge**; with the outlet twice as far away 0.001 % in force, still 0.05 U at the edge. Cause proven: with the corner rule of the symmetry plane applied to the slip wall too (changed in my running process only), the same cases agree to 1.2e-15 U and 2e-15 in force.

**6. The new test cannot see finding 1.** `tools/tests/q19_octree_levels.jl`, part G2.8, starts every cell, the never-filled ones too, from the exact flow. The author's rule S10b did the same. Started from the uniform stream and run to the end, it would fail.

**7. Nobody is told that older results are wrong.** The guide says that old meshes are rebuilt and old checkpoints refused. That loads of half models, pitching moments, cases near the ground and mean loads computed before 2 January 2027 are wrong stands only in the commit messages and in the private plan, not in the guide or in the app.

**8. After a start from a coarser run the means begin with the jump of the hand-over.** The start of the means is counted from the first stage (`io_run.jl:102`), so a finer stage averages from its first step. Case (`i4_staged`): drag coefficient 1.575 in the first step, about 0.2 to 0.3 after; the mean of 60 steps, 0.271, still holds it. The guide says that the means start once the early steps are over, and, elsewhere, that the hand-over can cause a transient.

**9. Pictures on a mesh of one cell size.** The guide says that the surface pictures of a step are the mean of two steps. Only the friction is; the pressure and its coefficient, in both kinds of picture, come from the density of one step (`io_run.jl:186-198`, `io_wall_surface.jl:214`). Flat box in thin air (`i2_flip_pressure`): the pressure coefficient of a cell differs from the mean of its neighbours in time by 0.040 on average and by up to 0.096 after 400 steps (largest value 1.61); with two cell sizes by 0.000.

**10. The limit at a change of cell size** is stated rightly in kind and size, but the guide does not name the model (Smagorinsky). The default model (WALE) gives no eddy viscosity in plain shear, so a reader who repeats the example with the default settings finds no fault.

### Small

11. A stop at a step that is no multiple of the output interval adds its row to the history and to the means: 9 samples instead of 8, mean drag coefficient 0.150283 against 0.150673; on one cell size, in a very short run, 2.756 against 3.077 (`e1_resume`). In a long run nothing to speak of.
12. One cell size, output interval changed at the resume: if the step of the checkpoint was not collected, the first row after it holds the load of one step alone: 0.279 where -0.248 is right (`e2_resume_refuse`, `run.jl:50-55`).
13. The `replace` flag for pictures of the wall does not replace: `_wall_publish` (`io_wall_surface.jl:83-93`) refuses a picture that exists and differs, so a resume stops there if the earlier pictures come from another build or machine.
14. The newest checkpoint is chosen by its file name, the step is taken from its content, and the two are not compared (`io_run.jl:333-343`): a renamed checkpoint leaves a hole in the history (rows 1 to 10, then 21 to 30).
15. `advanced.slice.export_fields` is accepted, also with fields that do not exist, and has no effect (`config.jl:448-452`).
16. Accepted without a word: a second surface file, a refinement box with its corners exchanged or outside the domain, a picture plane outside the domain.
17. The guide's "a half model gives the loads of the full one to rounding" needs the same box. From two case files that differ only in `symmetric_analysis` the rounding of the box to whole cells can give two widths: 3.75 m against twice 2.00 m in my small case, drag 1.6 % apart. With equal boxes: 2e-16 (`c1_moments`, `i1_half_box`).
18. A half body without a given reference area gets half the area, while its loads are doubled, so all coefficients are twice too large (`config.jl:467`, `d3_area`; as in main).
19. In a file written by hand the moment point is counted from the box of the TURNED body. "0.25 chords behind the nose" is 0.046 chords off the chord line's quarter point at 10 degrees and 0.089 at 20 (`c1_moments`; as in main). The app computes its point rightly. The guide does not say it.

## Can the tests fail

I planted 15 faults of my own, one at a time, and ran the tests that should see them (`plant.jl`, `mutate.sh`, `faults.txt`, logs in `faults/`). The unchanged copy passes all seven test files I used.

| Planted fault | Tests run | Seen? |
|---|---|---|
| transfer: one shear stress of an image keeps its sign | outer_faces | **yes** |
| stress from slopes: cells under finer cells hand on none | octree_levels G2.8 | **yes** |
| wall function on a half model: direction of the wall not mirrored | outer_faces, wall_model | no; my `b2_mirror` shows it: error 24 times larger, 1.2e-05 U |
| one cell size: moment and friction picture are not averaged, only the force | resume, loads | no |
| stress from slopes: old time takes the new velocity | octree_levels G2.8 (a steady flow) | no |
| no damping layer at the outlet and the far sides | outer_faces | no |
| ground case: side force with the wrong sign | loads | no |
| ground case, z up: the body is mirrored instead of turned | settings, loads | no |
| friction pictures carry the loads of an earlier step | resume, wall_surface | no |
| transfer: an image cell behind the surface is used | outer_faces | no; it changes nothing in the 23 cases of `b2_mirror` either |
| **all moments with the wrong sign** | loads, outer_faces, resume | no |
| ghost cells of middle sizes keep an old velocity | octree_levels G2.8 (has no middle size) | no, and could not be |
| three faults in the sideways parts of force and moment of a half model | outer_faces, loads, symmetry | no, but harmless: those parts are set to zero |

So the new tests hold the main repairs (half against whole, force in three directions, resume, settings), and leave open: the sign of every moment (the tests only compare moments with each other), every sign in a ground case, a half model with the wall function, moments and pictures on one cell size, the far damping layers. In the code as it is I found no fault in any of these signs; my own checks cover them (`c1_moments`, `b2_mirror`, `fix/j8_ground_signs`).

## Look at the repairs (commit 195e516)

Judged on my own copy of the commit (`TEMP_DELETEABLE/rev_r/fix`) with my own scripts; output in `R/fix/`. I also ran five of the repository's tests on that copy (levels G2.8, settings, resume, loads, outer faces): no failure (`fix/tests.txt`).

| Finding | State | My check |
|---|---|---|
| 1 stress near relaxation time 1 | **closed** | Shear flow from rest, from the uniform stream and from the exact flow all end 0.0002 % (coarse cells at 1) and 0.001 % off (fine cells), also with the app's settings (`j0_near_one`). 0, 1 or 4 U in the never-filled cells change nothing (`r2_unwritten`). Dying shear wave: 0.45 and 0.37 % instead of 11 and 42 %. Drag of the sphere no longer depends on the start (`late_a`). Cell by cell, seven meshes with body, symmetry plane, wall, ground and thin slabs: no slope reads a never-filled cell (up to 2,928 cells of a mesh did), none lacks a neighbour on both sides of an axis, and the slopes of a linear flow are right to 1.5e-16, also beside walls, the ground and the symmetry plane (`j1_slopes`) |
| 2 refused resume | **closed**, one rest | Six spoilt folders: nothing changed in five. A checkpoint that is cut off in the middle still passes the check of its head; then the histories are cut and the read fails (`j5_refused`). Small: checkpoints are written under another name first, so this needs a bad copy |
| 3 settings dropped or overruled | **closed** | all cases of `d1_settings` refused by name or listed in the log |
| 4 stored files refused | **closed** | 25 of 25 read, values as before (`d4_stored`) |
| 5 slip wall | text only; true but low | The guide gives 0.9 % for a quarter sphere. That was after 60 steps; after 600 a half sphere on a slip wall is 2.8 % off. The cure is one condition (`stream.jl:265`, `symmetry` to all mirrors), and I saw it work |
| 6 test | **closed** | With the repair taken out again in a copy, G2.8 fails (speed off by 0.067 and 0.19 of the stream against 1.4e-06 and 9.4e-06), `fix/tests.txt` |
| 7 old results | closed in part | The guide now has a list and Aero Lab points to it. Missing from it: cases with **slip** sides near the body that are not half models (slip is the default side; same fault), cases with a cell size near relaxation time 1 (finding 1; main is wrong there too), and files whose settings were ignored (`wall_function: true` ran without it, `precision: double` in single precision, `collision: rr` with 0.98) |
| 8 means of a finer stage | **closed** | means begin 12.5 steps after the hand-over, as set; the stage stopped at three places gives the same flow, loads, means and samples as in one piece (`j2_stage`) |
| 9 pictures on one cell size | **closed** | in the same case the pressure coefficient differs from the mean of its neighbours in time by 0.0038 and 0.0069 on average in the two kinds of picture, before by 0.0099 and 0.0823; the picture made later from a checkpoint is the run's, byte for byte (`j3_pictures`) |
| 10, 17, 19 guide | **closed** | read |
| 11, 12, 13, 14 resume | **closed** | `e1_resume`, `e2_resume_refuse`: means and samples the same, row 21 is -0.248, the picture is replaced, the renamed checkpoint is refused |
| 15, 16 | **closed** | `d1_settings`, `j6_sensible` |
| 18 area of a half body | **not closed** | **Aero Lab:** it always writes an area into the file, and for a half body without a given one it writes that of the half, 0.25 instead of 0.5 m2 (`j9_app_area`; `apps/ludwig_web/src/aero/case.jl:456`), so the new default is never used there. The page itself shows no coefficients without an area; `forces.csv` holds the wrong ones. A whole body cut in the middle is right. **Files without an area:** right for a half body that touches the plane, stands off it, or lies on the other side. But one that passes the plane by rounding (from -0.0000001 m) still gets half the area, 0.25 instead of 0.5 m2, so coefficients twice too large (`j4_area`; `config.jl:470`, `half_body = half_y && !(lo[2] < 0 < hi[2])`). Twice the part beyond y = 0 would be right in all cases |

The gaps in the tests named above (sign of the moments, signs of a ground case, half model with the wall function, far damping layers) are still there: the tests of loads and outer faces are unchanged. In a ground case I computed the signs: the body is turned, not mirrored (determinant 1), a force up gives positive lift, a force to the body's right positive side force (`j8_ground_signs`).

**Anything broken?** Away from relaxation time 1 every number is the one of bd4ae6f to the last bit (`i3_bits`); half against whole is as exact as before, also at relaxation time 1 (at most 1.6e-15 U, `b2_mirror`). Slopes beside walls and mirrors, half bodies off the plane and the resumed stage are right, see the table. One new refusal is too strict: a picture plane at the far face whose place is rounded up in the last digit is refused (`config.jl:386`, `0 <= pos <= far`). Aero Lab allows 1e-8 beyond the face and writes 12 digits (`apps/ludwig_web/src/aero/jobs.jl:653`, `case.jl:488`), so a plane at the very end of its range can pass the app and stop the run. Refused on purpose, with a clear message, and no loss: `symmetric_analysis: false` beside `y_min: symmetry`, `z_walls: slip` beside `z_min: noslip`, a flat refinement box, a plane with a name.

## Not checked

The working copy `oq2` held changes that were not committed when I finished (nine files, among them `stream.jl`, `config.jl` and the tests of loads and outer faces). They are not mine and I did not judge them.

Accuracy of real flows, turbulence and the physics of the wall function; more than two threads; the start from a coarser case (`staged_start.jl`) beyond one small case, run through and stopped at three places; the app itself except its case files and its moment point.
