# Review O: the code of the processor octree solver (lattice-Boltzmann, three dimensions, 19 directions)

Saturday 2 January 2027, begun before 08:23, finished 11:00 Madrid time (`date`). Reviewed: `src/octree_q19` of the public repository, main 8b8047f (`PUB`), its tests `tools/tests/q19_*.jl`, and its use by the web app. I built none of it. One Julia process with one thread, no graphics card, nothing changed outside my folder. One breach of the rules: at 10:15 a command line of mine ended in a stray call of `python3`. No Python is installed under that name, so nothing ran; I checked that no such process existed.

My scripts and their printed output are in `O/` and `O/logs/`. The copies of the solver they ran on (unchanged, with planted faults, and one with a corrected mirror) are now in `02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE/rev_o/`; `O/run.sh` points there. That folder may be deleted: `make_faults.sh` makes the faulty copies again from a copy of the public source.

The commission names `apps/airfoil_web`. That app does not use this solver. The one that does is **Aero Lab, `apps/ludwig_web`**, and that is what I read.

**How the method works, in three sentences.** The air is represented in every cell by 19 numbers, the "populations", one for each direction in which a portion of it can hop to a neighbour cell in one step. Each step moves the portions and then mixes them in every cell ("collision"); how fast they mix sets the viscosity. Cells of half the size near the body take two steps for every one of the coarser cells, and values are handed over at the "seam" between two sizes.

## Verdict

**ACCEPT WITH CHANGES: the core of the method is right as written, but until findings 1 to 3 are mended no half model, no ground case and no pitching moment of this solver should be used.**

## What is right

Recomputed with my own scripts, each against an exact answer and each on something the existing tests do not cover:

| Claim of the code or guide | Author's figure | My figure | Verdict |
|---|---|---|---|
| Force on the body = momentum the air loses, all three components, one cell size (`o5`, `o5c`) | none given | equal to 8 digits, sloping box, also with the default collision and with the wall function | right |
| Sloping walls are placed right (`o10`) | tested only with the stream along a grid line | stream ACROSS the grid, slopes 1:1 and 1:2: wall off by at most 0.033 cells, speed error 0.3 to 1.7 %, force along x and along z equal to the drive to 6 digits. Order of accuracy 2.3 and 1.3 from one pair of meshes each, so second order is not shown for 1:2 | right |
| Seam keeps a plane shear flow, no eddy viscosity (`o3`, `o8`) | 1.03 % friction error in a channel | velocity right to 6e-6, stress on both sides equal to 1e-4, for relaxation times 0.53 to 1.85 except near 1 (finding 7) | right |
| Viscosity does not depend on the speed of the stream (`o4`) | not stated | too low by 0.75 % at 0.05 cells a step, 3.0 % at 0.10, 4.3 % at 0.12 (falls with the square of the speed) | as expected for the standard equilibrium the design names; should be in the guide |
| A stopped and resumed run equals the whole run (`o9`) | "continues a matching checkpoint" | exact without the wall function, **not with it** (finding 6) | partly right |
| Half model with symmetry plane = full model (`o1`, `o1b`) | "exact form" (design notes, line 198) | **up to 7 % off** (finding 1) | wrong |
| Moments of the body (`o2`) | none given | **up to 62 % off** (finding 2) | wrong |

Read and found right: the tables of directions and weights, equilibrium, moments, driving force, viscosity and relaxation time of every level, the order in time of the hand-over between levels, the factor 2 in the stress across the seam, the interpolated wall rule and the side on which its wall distance counts, the force summed over cut links with the right factor per level, and the coefficients. The force is taken in the same step as the wall rule, which is right. Pressure and friction are not split, and the summary file says so. The wall function is off by default and honestly marked as not validated. The app checks its own settings well; most of finding 5 concerns case files written by hand.

## Findings

### Wrong result

**1. Symmetry planes and slip walls reflect the air into the wrong cell. Half models get a wrong drag.**
- Where: `src/stream.jl:59-61`, and 75-77 for edges.
- What: a portion of air that hits the plane at a slant must arrive in the NEXT cell along the plane. The code gives it back to the cell it came from. Only a stream that is uniform along the plane comes out right.
- Case: a field of vortices that is exactly symmetrical, half box against full box (`o1`). The two must agree to rounding. They differ by 7.1, 4.7 and 2.0 % of the speed with 8, 16 and 32 cells: the error only falls about in step with the cell size, while the full box is right to 0.04 %. The app's own settings give the same (7.1, 4.8, 2.0 %).
- Case: sphere at Reynolds number 50, 12 cells in the diameter (`o1b`): drag coefficient 1.856 with the full model, 1.808 with the half model, **2.6 % too low**.
- Proof of the cause: in a copy where the portion comes from the neighbour along the plane, half and full box agree in every printed digit, and the half sphere gives 1.863 (+0.4 %).
- Hit: every half model in Aero Lab ("Symmetry plane"), and studies already made with one. The top and bottom faces in free air are slip walls too; there the damping layer hides most of it.
- A smaller error sits beside it: the velocity slope next to any outer face is taken with half the right size (`stream.jl:11-27`: the missing neighbour is replaced by the cell itself, but the sum is still divided by two cells). It feeds the eddy viscosity and the default collision, and leaves 0.08 to 0.24 % in the corrected copy.

**2. Pitching, rolling and yawing moments depend on how the surface was cut into triangles.**
- Where: `src/io_run.jl:125-135`. The force of a whole triangle is applied at the middle of that triangle, wherever the air really pressed.
- Case: one flat box at 12 degrees, the same cells, the same force to all digits, with 12, 48, 192 and 3,072 triangles (`o2`). Pitching moment −0.1102, −0.0815, −0.0733, −0.0680 N m: **+62, +20 and +8 %** against the finest list; centre of pressure off by 0.041 chords. A rolling moment of 0.0279 appears that is 0.0014 with fine triangles.
- Hit: models from CAD programs, whose flat parts are a few large triangles. The graphics-card solvers cut the surface to 50 mm; this one keeps the triangles as they are (`apps/ludwig_web/README.md:82`), and the app shows the moments without a warning. The place of every cut is known in the code, so the moment can be summed there.

**3. Near the ground the mesh is silently made coarse, and the gap under a body can close.**
- Where: `src/generator.jl:252-262` and `face_margin_mask`, 838-853. All finer cells within one COARSEST cell of an outer face are removed, except at a symmetry plane. For inlet and outlet that is harmless. For the ground it is where the flow matters.
- Case (`o7`): box 0.1 m above the ground, 0.025 m cells asked for. With 3 levels the gap gets a single row of 0.1 m cells. With 5 levels there is **no air in the gap at all**: the body is joined to the ground. No warning, neither in the mesh report nor in the app. At a symmetry plane the same box gets its 0.025 m cells.
- Also for walls set with `noslip`. And the ground stands still; a moving ground is in the design notes but not in the code, and the app does not say so.

**4. Across a change of cell size the shear stress is not kept where there is eddy viscosity.**
- Where: `src/coupling.jl:138-140` and `185-186`: the hand-over uses the viscosity of the air alone, although the collision on both sides used air plus eddy viscosity.
- Case (`o8`): steady plane shear flow through two seams; the stress must be the same everywhere. Without eddy viscosity: ratio fine to coarse 1.0000. With an eddy viscosity of 4 and 11 times the air's in the fine cells: **0.38 and 0.41**; the slopes are 21 to 24 % too steep in the coarse cells and 24 to 26 % too flat in the fine ones.
- How far it reaches: I used the Smagorinsky model, because the default one (WALE) gives nothing in plane shear. In a wake crossing a seam WALE does act. There most of the momentum is carried by the eddies themselves, which pass well, so the harm is smaller than in my case; I did not measure it. Two causes are mixed: the one above, and the jump of the eddy viscosity itself with the cell size. I did not separate them.
- Related (`o5b`): even without eddy viscosity, 7 % of a body's drag is lost in a seam 5 fine cells from its surface, 1 to 2 % in one at 9 cells (default 8). The force on the body hardly changes (0.5 %); the wake does. The guide speaks only of mass.

**5. Settings that are ignored or changed without a word.** All shown by `o6`; lines are of `src/config.jl`.

| In the case file | What the solver does | Line |
|---|---|---|
| `wall_function: true`, `{enable: true}` or `{enabled: on}` | wall function stays OFF | 261-263, 92 |
| `sponge: 0.1` | 0.05 | 298 |
| `precision: double` or `Float64` | single precision | 292 |
| any misspelt name, e.g. `u_latice` | default used | all |
| `body_force` under `numerics` (exists in the source, for tests) | ignored | 255-257 |
| `y_min: periodic` without `mesh.periodic` | face is called periodic but is not joined; treated as free stream | 222-228 |
| `z_walls: symmetry` | slip | 220 |
| `band_fine: 1`, `band: 0` | 3 and 3 | 247 |
| viscosity 0 or negative, density 0, sponge strength 3 | accepted | 248-250, 298 |
| `symmetry` on any face but `y_min` | accepted, but the loads are not doubled | `run.jl:46-49` |
| angle `alpha` 60 degrees, 1 m clearance asked | 0.63 m below and above: the box is sized before the body is turned | 107-135, `io_build.jl:46-52` |
| sideslip with a symmetry plane | accepted | 250 |

  Wrong values of `hrr_sigma`, `sgs`, `u_lattice`, `sampling`, the levels, the cell size, the speed and the face names are refused. Aero Lab is not hit by most of these, because it checks and writes the file itself. A reader that refuses unknown names would remove half of the table.

**6. Resuming.**
- With the wall function on, a resumed run is another run: after 10 steps the speed differs by up to 20 % of the stream and the drag is 0.25 N instead of −6.87 N (`o9`, early in the start-up, the worst moment). The running averages of the wall function are not in the checkpoint (`io_run.jl:277-293`, `wm_us` of `state.jl:83`).
- For the same reason a wall-function run that broke off after writing pictures, but before the next checkpoint, cannot be resumed at all: it stops with "Refusing to replace existing wall frame" (`io_wall_surface.jl:191`). The same stop meets a case run again in its folder with another viscosity.
- Resuming a run that had already finished overwrites its summary with drag 0 and lift 0 (`run.jl`, `coeffs` starts as zeros; seen: Cd 0.0 where the history says 0.1155).
- Steps repeated after a resume are written twice into `forces.csv` (41 rows instead of 31). `--resume` without a checkpoint quietly starts from zero (`run.jl:118-119`).

**7. Close to relaxation time 1 the seam drops the stress.** `src/coupling.jl:35` sets it to zero within 0.05 of that value. Plane shear flow is then 3.7 to 4.5 % wrong instead of 6e-6 (`o3`; fine level 0.964 to 1.036, or coarse level 0.97 to 1.03). Harmless for thin air, but small, slow or test flows can land there, on any one level. It stands in a comment in the source; neither the guide nor the log says it.

### Misleading statement

8. **The mean drag includes the sudden start.** `Cd_mean` in the summary and in `forces.csv` is averaged from step 1, because `averaging_start_ctu` is 0 unless set (`config.jl:288`, `io_run.jl:89-92`), and the app never sets it. The guide itself says the first loads "are not usable". In my 30-step run: mean 3.01, last value 0.116.
9. **The case fingerprint** is said not to depend on "continuation/output controls" (`config.jl:165`). It does: changing `checkpoint.keep` or `threads` throws the mesh away and refuses the checkpoint (`o6`).
10. **"No drift" of mass** (guide, "Transfers between levels") holds for the seam. But the wall rule itself makes mass: a closed box with a sloping body gains 0.0024 % every 200 fine steps without end, just the same with one cell size (`o5c`). It is a known property of this kind of wall, and only the comment of a test says so. It does not matter with an inlet and an outlet.
11. `README.md:138` of the repository says studies keep a "startup ramp". This solver has none.
12. `io_build.jl:56` says a positive angle puts the nose down. The code puts it up, which is right.
13. `io_run.jl:80-85` promises a message in the log about the missing split of pressure and friction. I found none; the summary file has it.

### Small

14. The free-stream face and the inlet act half a cell outside the face (`stream.jl:38-41`, seen in `o3`): 3 % of the speed difference in a 32-cell layer with coarse cells at the face, nothing to speak of in a large box.
15. Cuts whose triangle is not known are booked on triangle 1 (`stream.jl:252-254`): the total is right, the moment is not. None occurred in my cases.
16. Surface pictures of the older kind are left out without a word when a picture step is not also a force step (`run.jl:159`).
17. The test for which side of the surface is inside uses the wrong triangle's normal when a body sticks out of a periodic box (`generator.jl:142-151`, two lists of different length). My example came out right all the same.
18. `ground_up_axis: z`: the body is turned after it was placed (`io_build.jl:43-45`). Seen: 0.5 m to one side and 1.25 m to the other where 1 m was asked. The app turns the model itself and is not hit.

## Can the tests fail?

I planted faults in copies of the source and ran the repository's own tests on them, and on the unchanged copy for comparison.

| Planted fault | Seen by |
|---|---|
| Wall distance counted from the wrong side (`state.jl:139`) | tilted channels: 13 checks fail |
| A weight 1/35 instead of 1/36 (`kernel.jl:71`) | table test and kernel test |
| Seam stress without its factor 2 (`coupling.jl:140`) | shear wave across the seam, 25 % off |
| Force of the fine cells with factor 4 instead of 8 (`coupling.jl:241`) | channel with a seam, 98 % off |
| Outlet with 2 % too much density (`stream.jl:37`) | uniform stream beside a symmetry plane |
| Values for the fine cells' half step taken from the full step (`coupling.jl:247`) | **by luck only.** Shear wave, vortex and mass test pass. One check in `q19_kernel`, that the drag is positive after six steps, fails. |
| **Force across the stream with the wrong sign** (`stream.jl:254`) | **nobody** |
| **Lift and side force swapped** (`io_run.jl:106`) | **nobody** |
| **All forces in newtons halved** (`run.jl:43`) | **nobody** |
| **Angle of attack with the wrong sign** (`io_build.jl:60`) | **nobody** |
| **Ground that lets the air slip** (`stream.jl:57-59`) | **nobody** |
| **Symmetry plane turned into a free stream** (`stream.jl:59`) | **nobody** |
| **Damping layer that pulls towards rest instead of the stream** (`stream.jl:292`) | **nobody** |
| **Stabiliser of the default collision with the wrong sign** (`stream.jl:97`, 360) | **nobody** |

The last eight were planted together in one copy. All 14 lattice tests I ran on it pass (kernel, positivity, symmetry, uniform start, levels, generator, fingerprint, refinement start, wall surface, wall pictures, wall function, extremes, sealing, and the two short parts of the step test), and the channel, vortex and wall-function figures are the same digit for digit as with the unchanged source. Not run on it: the accuracy parts of the step test and the mesh-geometry test, which by reading switch the stabiliser off and compute no force, and the app's tests, which by reading print the drag without checking it.

Why: the accuracy tests switch off the stabiliser and the eddy model, which every user has on. Only the force along x is ever compared with anything. No test calls `forces_newton`, `moments_newton`, `coefficients`, `placed_triangles` or `mass_control!`, or uses a ground or a `noslip` face. The symmetry test uses a stream that is uniform along the plane, the one flow in which finding 1 cannot show.

Checks that cannot fail or were widened:
- `q19_kernel.jl:121` and `q19_octree_app.jl:157` end in `|| true`.
- `q19_kernel.jl` mostly compares the fast form of the step with the slow form of the same step. A fault in both passes.
- `q19_octree_levels.jl:170` allows a mass change of 1e-4; the remark beside it says that 1e-6 had been registered (also in review N).

Missing tests, most useful first: half model against full model in a flow that varies along the plane (`o1`, 1 minute); the moment of a box with coarse and fine triangles (`o2`); force in three directions against the momentum lost (`o5`); a channel across the grid (`o10`); lift sign of a plate at an angle, in newtons; the cell size found under a body near the ground (`o7`); stop and resume with the wall function (`o9`).

How it was run: the repository's test files, unchanged but for two things. The tilted-channel test ran with two mesh sizes instead of three, to save time; its two checks on the order at 30 and 45 degrees then fail on the unchanged source as well (1.65 and 1.61 against 1.8), so I compared figures, not verdicts. For four single faults I ran only the parts of the level test that matter.

## Not checked

- The accuracy of real flows, turbulence, stall, and the wall function's physics. The validation pages were reviewed before (reviews G, H, N).
- Several threads at once, speed, memory estimates. All my runs had one thread.
- The full shear-wave and Taylor-Green tests (`q19_octree_step`), the three-size channel test (I ran two sizes), `q19_octree_geometry`, and the app tests that start several processes (`q19_octree_app`, `q19_output_cadence`, `q19_memory_admission`).
- `io_wall_vtp.jl` and the two export scripts; the staged start only by reading.
- How much finding 1 changes the half-model studies already made, and how much finding 4 changes a real wake.
