# Review Q: closed trailing edges in the panel method (part 1) and the restart of its derivatives (part 2)

Begun 2 January 2027, 10:28 (machine clock), finished 13:56.

**Verdicts**
- **Part 1, `closed-edge` (6716e5a): ACCEPT WITH CHANGES.** The new line is right and the lift of closed edges with friction was wrong by far more than the README says. To change: the README's figures for drag and lift, the hinge moment, the source for the 0.0005, a word on the older iteration, one more section in the test.
- **Part 2, `panel-derivatives` (ed6c0f7): ACCEPT WITH CHANGES.** All 87 derivatives checked are right, where the version before had 5 wrong in 69. To change: close the one way the check leaves open, one sentence in the plan, the README's example once both branches are in.
- Both together merge without a conflict, and the whole panel suite passes on the result (28 sets, 1,062 checks).

**What was judged**
- Part 1: branch `closed-edge`, commit 6716e5a (worktree `TEMP_DELETEABLE/ce1`), against `main` 8b8047f.
- Part 2: branch `panel-derivatives`, commit ed6c0f7 (worktree `TEMP_DELETEABLE/pd1`), against its parent 0f75b49.
- Scripts and printed output: folder `Q/`. Nothing outside `Q/`, this file and my copies in `TEMP_DELETEABLE/rev_q` was written.

## Part 1: the closed trailing edge

### The row, by hand
For a closed edge the last equation is not a condition on the wall. It asks that the fluid is at rest at a point just inside the corner, along the bisector. The velocity there is the sum of the free stream, the vortices on the wall, the sources on the wall (displacement by the boundary layer) and the sources along the wake. The last ones begin at the edge, next to the point, so they are not small: on a 16 degree edge they give 0.058 of the free stream there for a typical wake, twice the share of the body's sources (0.030). Nothing in the physics allows leaving them out. The remark in XFOIL's source that is used to do so speaks of an extrapolation of the vortex strength, which was the last row of older versions; the version notes say that it was replaced in 6.9.

### What I recomputed

| Claim | Author | Mine | Verdict |
|---|---|---|---|
| The new line is the wake's velocity at the point, right in sign and size | tested only through the lift | My own integration, without the package's influence function, four sections, edge angles 2 to 30 degrees: largest difference 7.7e-6 of the largest entry. Velocity at the point 0.00000 with the term, 0.056 to 0.060 of the free stream without (`q1_exact.txt`) | right |
| Lift does not climb with the panels any more | 0015, 0012, C97 | 4415, 23021, two other edge angles, 0012 with flap, C97 at other angles: lift at 160 and 320 panels within 0.0015 (C97 0.005). Without the term still 11 % (4415, strips) and 45 % (30 degree edge) low at 320 panels (`q2_viscous.txt`, `q2_read.txt`) | right |
| The result is that of a slightly open edge | 0.0001 opening | lift within 0.003 of an opening of 0.00015 on all those sections; C97 0.006 to 0.010 below, 1 to 3 % | right |
| The original XFOIL has the fault | 0015, 0012, C97 | On two closed sections nobody had used (4415, 30 degree edge; three angles) the program and `equations = :xfoil` agree to 0.0001 in lift and 0.00001 in drag, and both are far too low (`q8_xfoil.txt`, `q8_jx.txt`) | right |
| Open edges, no friction and `equations = :xfoil` unchanged | same bit for bit | 30 of 34 printed lines the same as `main`; only the four with a closed edge and the default setting differ (`q4_same_*.txt`) | right |
| More lift, 1 to 8 %, up to a quarter on C97 | README 187 | up to 37 % (23021), a factor of 2.6 (30 degree edge), and less lift at negative load | too narrow |
| With transition fixed the drag changes by less than 1 % | README 187 | -4.5 to +2.3 % | wrong |
| XFOIL's manual advises 0.0005 chord | README 188 | not in the manual of this version | wrong source |

### Lift with friction on sections the author did not use (160 panels)

| Case | with the term | without | opened by 0.00015 |
|---|---|---|---|
| NACA 4415, free, -4 degrees | 0.0309 | 0.0342 | 0.0313 |
| NACA 4415, free, 2 degrees | 0.6464 | 0.5924 | 0.6452 |
| NACA 4415, free, 8 degrees | 1.2583 | 1.1952 | 1.2590 |
| NACA 4415, strips, 2 degrees | 0.6022 | 0.5064 | 0.6018 |
| NACA 4415, strips, 8 degrees | 1.1395 | 0.9584 | 1.1410 |
| NACA 4415, strips, Mach 0.4, 2 degrees | 0.6603 | 0.5334 | 0.6602 |
| NACA 23021, strips, -3 degrees | -0.1934 | -0.1564 | -0.1929 |
| NACA 23021, strips, 6 degrees | 0.6885 | 0.5015 | 0.6871 |
| edge angle 4 degrees, 4 degrees | 0.7378 | 0.7279 | 0.7383 |
| edge angle 30 degrees, 0 degrees | 0.0127 | -0.1078 | 0.0120 |
| edge angle 30 degrees, 4 degrees | 0.3552 | 0.1344 | 0.3540 |
| NACA 0012, flap down 8 degrees, 4 degrees | 0.9238 | 0.8399 | 0.9265 |
| C97, -1 degree | 0.3152 | 0.2378 | 0.3244 |
| C97, 3 degrees | 0.7413 | 0.6461 | 0.7510 |

Re 1 million for 4415, but 3 million in the line with Mach 0.4; 3 million for 0012, 23021 and the two edge angles; 8.2 million for C97. Strips at 0.05 chord on both sides.

### Is it right, or only different?
- **Given sources, exact solution** (Karman-Trefftz sections, `q1b_local.txt`). The exact speed by the sources grows like a logarithm towards the edge. On the 16 degree edge with 160 panels it is 0.039 and 0.046 one node before the edge. The best straight line over the last panel then has 0.089 at the edge (by hand: the value at the node plus 2.5 times the factor of the logarithm, 0.020 and 0.018). With the term the edge node has 0.0903. Without it 0.0230, less than its neighbours, and the value does not move with the panels.
- At the first nodes beside the edge the term does not bring the speed nearer to the exact one: the error is 0.002 to 0.0035 with it, and 0.0001 to 0.0035 without it on 80 and 160 panels. With more panels it stays the same with the term and grows without it (edges of 10 degrees and more, up to 0.005 at 320 panels). So the gain is in the edge node alone, and that is the node the boundary layer and the wake start from.
- The lift by *given* sources is the same with and without the term, to 6e-5 or better. The lift changes only through the boundary layer, which reads the speed at the edge.
- **Place of the point and start of the wake** (`q3_knobs.txt`; point 0.01 to 0.4 of a panel inside, wake from 2e-5 to 4e-4 chord). With the term the lift moves by 0.6 % at most, on the 30 degree edge by 3 %. Without it the lift falls as far as 0.343 where 0.631 is right (4415), changes its sign (30 degree edge), or there is no answer. The wake's first panel is treated rightly.
- **At the limit** (opening 0.000095, closed, to 0.000105, open) a jump stays, of 0.5 % in lift or less at 160 panels (0015 0.43993 to 0.43799, 4415 0.63151 to 0.62869), 2.2 % on the 30 degree edge. At 320 panels it is 0.2, 0.04 and 1.1 %. Without the term it is 5 %, 15 % and a factor of 15 at 160 panels.

### What changes for a user
| Closed edge, with / without the term / opened by 0.00015 (`q7_user.txt`) | NACA 0012 | NACA 4415 |
|---|---|---|
| Largest lift | 1.515 / 1.450 / 1.515 | 1.575 / 1.502 / 1.580 |
| Hinge moment of a flap at 0.75, 4 degrees | 0.00102 / 0.00053 / 0.00098 | +0.00373 / -0.00041 / +0.00371 |
| Angle for lift 0.6, degrees | 5.41 / 5.58 / 5.42 | 1.71 / 2.60 / 1.72 |

- The derivatives carry the term: thickness, edge angle and incidence agree with differences on 4415 and the 30 degree edge (`q9_designer.txt`).
- The moment follows the lift: 4415, strips, 2 degrees -0.083 with the term and slightly open, -0.062 without.
- Free transition moved by 0.01 chord or less on 4415. On C97 at 3 degrees the upper one goes from 0.049 to 0.026, as with a slightly open edge.
- Inverse tools without friction, and sections with an open edge, do not change.

### Findings, part 1 (in the order of their weight)

**1.1 The drag statement in the README is wrong, and the sizes are those of three sections** (`third_party/JXfoil/README.md` 187; also `src/viscous_solver.jl` 3107 ff., "by 2 to 20 %").
- With transition fixed the drag changes by +2.3 % (NACA 0012, flap down 8 degrees, 4 degrees), -2.9 % (23021, 6 degrees), -4.5 and -3.6 % (30 degree edge, 0 and 4 degrees), not by less than 1 %. With free transition -5.7 % on 4415 at 8 degrees.
- The lift changes by +19 % (4415, strips), +24 % (the same at Mach 0.4), +37 % (23021, 6 degrees), a factor of 2.6 (30 degree edge, 4 degrees).
- "More lift" holds for positive load only: 4415 at -4 degrees has less, 23021 at -3 degrees is 24 % more negative.
- Say instead: "The lift curve turns steeper and its zero moves. At 160 panels the change grows with the thickness, the camber and the angle of the edge: 1 % on an edge of 4 degrees, 2 to 10 % on NACA 0012 and 0015, 20 to 40 % on 4415 and 23021 with early transition, more on thicker edges. Drag with fixed transition: up to 5 % either way."

**1.2 The hinge moment of a flap changes most and the README does not say so.** At 4 degrees it doubles on a closed 0012 and changes its sign on a closed 4415 (table above). The largest lift rises by 4.5 and 4.9 %, and the README says 15 lines earlier (172) that it is already too high on most sections.

**1.3 The new test sees six of eight planted faults, and in `closed-edge` alone it does not test the package as delivered** (`test/runtests.jl` 729; `Q/q6_faults.txt`, the author's own test text with `check = :never`).
- Seen: sign turned, half the term, point a whole panel inside, first two wake nodes left out, wrong direction, derivatives of the term lost. Not seen: 80 % and 120 % of the term (0.43728 and 0.44161 against 0.43987, inside the limit of 1 %).
- One more section cures the first point: closed NACA 23021 at 6 degrees, strips, Re 3 million, 160 panels, against an opening of 0.0002 with the same limit of 1 %. Right term -0.2 %, 80 % of it -2.4 %, 120 % +1.5 % (`Q/q6b_factor.txt`).
- On this branch the set stands behind the set that switches the package to double precision (153). In my merged copy (finding under part 2) it stands before the switch, as it should. The branch should therefore not go in alone.

**1.4 The older iteration behind `solve_coupled_case` (the coordinator's question): the missing term does not matter, its answers are unusable anyway** (`src/viscous_solver.jl` 3050, zero row at 3080 to 3082; called at 7454 and 8447; fall back at 9697 ff.; `Q/q5_old.txt`, `q5b_forced.txt`).
- Called alone (`legacy = true`) on closed and slightly open 0015 and 4415 at 4 degrees it does not settle, and its lift is the same with and without `edge_wake`: 0.476 and 0.969, where the main solver has 0.426 and 0.887. Its drag is 0.0061 and 0.0039 in place of 0.0071 and 0.0070. It does the same on open edges. The term is the smallest of its faults.
- It is hard to reach: 16 points with closed edges, up to 25 degrees and down to Re 60,000, and 16 more at 4 and 10 degrees with the main solver held to two steps or not. The older iteration gave none of the answers. Five did not converge, four of them held to two steps; all five came from the main solver and were marked so.
- So no change of the code is needed for this merge. For the README: "If the solver does not converge, `solve_coupled_case` may return the values of an older iteration (`provenance.backend` begins with `legacy`). These do not contain `edge_wake` and are not to be used, whatever the edge." Better still, later: take the older iteration out of `solve_coupled_case`.

**1.5 The manual is quoted for something it does not say** (README 188; `validation/panel_count_20270102/PLAN.md` 79). The XFOIL manual of this program version (6.9, 30 November 2001, the copy on disk and the one of MIT) has neither the 0.0005 chord nor the words "ad hoc". By a summary of a web search, which I could not check in the document itself, the advice is in the primer of version 6.5 (1995) and speaks of the older extrapolation row. Write "by an opening of 0.0002 to 0.0005 chord" as the project's own advice, or quote the primer after reading it.

**1.6 Pages and tools that the merge makes outdated or leaves behind.**
- `designs/hydrofoil_C97/README.md` 63 says of the panel method that it "is known to ask for too much angle on sections like this one". With the term that reason is gone (author's own `c97_six.txt`).
- `solvers/transonic/design/jx_equations.jl` uses XFOIL's equations unless told otherwise. So the design tools there keep the fault on every closed edge. That is the rule for `:xfoil`, but nobody is told. One line in that file or its README.
- I found no run of the app's own tests on this branch in the records, only the panel suite (26 sets, 1,033 checks). The app's answers for closed sections change, so its tests have to run on the merged state.

**1.7 Small.** The docstring (`src/viscous_solver.jl` 3107 ff.) calls the result "the limit of small openings". There is a jump of up to 0.5 % in lift at the limit, 2 % on a 30 degree edge. "close to" is right.

## Part 2: the restart of the derivatives

**What I did.** 88 points in ten groups, all plain answers converged (`Q/p2_points.jl`): NACA 2412, 4415 (Re 300,000), 0012 with strips, 23018, 0015 with a closed edge, 4412 with a flap down 8 degrees, 0012 with one up 12 degrees, 4418 with strips at 0.3 and 0.6, 6409 at Re 100,000, 2412 at Mach 0.5; from -7 degrees to beyond the largest lift. At each point I called the function of ed6c0f7 and that of 0f75b49 (`p2_scan.txt`), with three directions: thickness, a bump on the lower side, incidence. The reference is the copy wholly in double precision: plain solves only, tolerance 1e-10, fourth-order differences with two steps (`p2_ref.txt`).

| | 0f75b49 | ed6c0f7 |
|---|---|---|
| Points with a derivative | 69 of 88 | 87 of 88 |
| Of these, taken on another solution than the given one | 5 (1 in 14) | 0 |
| Derivatives that agree with the differences within 1 % (floor 2e-4) | | 261 of 261 |

- 64 points have the same printed digits in both versions. 19 had none and have one now.
- One lost it: closed 0015 at 7.15 degrees. That one was wrong (by incidence 0.1529, by differences 0.1455).
- Four changed, and now they are right: 4415 at 10 degrees (thickness -0.059 before, -0.0798 now), 23018 at 13 (-0.302, -0.4705), closed 0015 at 6.25 (bump 0.036, 0.0181), 0012 with its flap up at -2 (incidence 0.0917, 0.0929).
- 239 of the 261 agree to 1e-3 of their value or better, 197 to 1e-4, near the stall too (2412 at 15 degrees, thickness 2.0922 against 2.0921).
- How the 261 are made up: 242 agree at both steps, 12 at one step (at the other the difference jumped to another solution), 2 near the stall only with smaller steps (`p6b_steps.txt`). The last 5 were a fault of my own test: 0012 with its flap has two foremost points, and the package and the copy each took another one for my thickness direction. Along one and the same direction all five agree, to 3e-4 or better (`p8_same.txt`, `p8b_rest.txt`).

### Answers to the questions
1. **Can it still return a wrong derivative as converged?** I found none in 87 points, 31 of them with transition at the edge on one side. One way stays open (finding 2.1).
2. **Does it refuse right answers?** In the scan, no. In a finer walk through a change of station (44 more angles, 2412 and closed 0015, `p9_place.txt`) it refused one: closed 0015 at 7.00 degrees. There the lower transition passes from one station to the next, and the plain answer itself has it a hair outside its station. A refusal is right at such a point.

### Findings, part 2
**2.1 The check lets every state pass that says "laminar to the edge"** (`src/viscous_derivatives.jl` 45, in `_transition_in_place`: `(k >= p.iblte[is] || k <= 2) && return true`; `Q/p4_hole.txt`). I moved the transition of 50 settled states from its station to the edge, and the check called all 50 in place. In nature I met no such state: in all 31 sides with transition at the edge the largest amplification before it was below the critical one (the nearest 8.90 and 8.85 of 9.0). Two cures, both short: also ask that the amplification before the edge stays below `ncrit`; or compare the transition of both sides with that of the given `result`, which the function has and does not use.

**2.2 "The plain solver does not return such states" is too wide** (`validation/panel_thickness_derivative_20270102/PLAN.md` 58). It does, in narrow windows: closed 0015, 7.00 degrees, Re 3 million, converged, lower side marked turbulent from station 67, no transition in that interval, lift 0.679859 where the double-precision copy has 0.679801. `no_transition.jl` cannot see it, because it looks for a missing transition point in the exported answer, and that prints 0.9503. The harm is small (6e-5 in lift). Correct the sentence, and use `_transition_in_place` on the state if the count is to mean something.

**2.3 The lift alone does not find a wrong restart.** The five wrong ones of 0f75b49 lay 7e-5 to 1.3e-3 from the given lift; right ones now lie up to 3.6e-4 away. So the limit of 2e-3 (`cl_match_tol`) proves nothing by itself, and the transition check carries the whole weight. That is one more reason for 2.1. A limit of 5e-4 would have kept all 87 right ones.

**2.4 Small.** `cl_mismatch` now also contains the step from single to double precision (1e-5 to 4e-4, before about 1e-7); the docstring still calls it the difference of the restart. The README's "at one point in 17" can now say "at 1 in 17 and at 5 in 69 points of two samples".

## The two branches together (my copy, `TEMP_DELETEABLE/rev_q/merged`)
- They merge without a conflict (three-way merge of every changed file against 8b8047f). Both calls of `_qdcalc_full` in `viscous_derivatives.jl` (lines 101 and 130) then pass `model.edge_wake`. The argument has no default, so a call that lost it in the merge would stop with an error.
- The new set for closed edges stands at line 723 of `test/runtests.jl`, before the three sets that switch to double precision (from 760 on). That cures the second point of 1.3.
- Closed 0015 with both changes (`Q/p3_merged.txt`): derivatives at all four angles tried, 2.35, 4.15, 4.55 and 7.15 degrees, where 7.15 has none without the term. By thickness at 4.15 degrees -0.0304.
- The README of `panel-derivatives` (`third_party/JXfoil/README.md` 227) gives closed 0015 at 4.15 degrees as its example (+0.33 where -0.03 is right). After the merge these figures belong to `edge_wake = false`. Say so, or drop the example.
- Whole panel suite in the merged copy, one process, 13:33 to 13:52 (`Q/merged_suite.txt`): all 28 sets that the three test files hold ran, 1,062 checks, none failed. That is the 1,058 of `panel-derivatives` and the 4 of the new set, which now runs in the precision that is delivered.

## What I did not check
- The app (its pages, its own tests, its checksums) and the transonic design tools on either branch.
- C97 at its six conditions against the flow solver, and the largest lift against measurements with the term on. Nothing here says that the new largest lift of closed sections is nearer to a tunnel's; it is the lift of the same section with a slightly open edge, no more.
- The moment's derivatives against differences; derivatives of the hinge moment; derivatives of a closed edge with a flap.
- Panel counts above 320, Mach numbers above 0.5, angles between 8 degrees and the stall on the 30 degree edge.
- The XFOIL 6.5 primer itself.
- One slip of mine: I once typed `python3 --version` in a shell line, against the rule. It printed nowhere and changed nothing. All calculations are in Julia, and XFOIL's own program ran for `q8_xfoil.txt`.
