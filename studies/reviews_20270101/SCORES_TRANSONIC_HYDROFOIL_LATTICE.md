# Maturity audit, 1 January 2027: transonic, hydrofoil, wing, lattice-Boltzmann

Independent auditor; I built none of this. Started 22:53 Madrid, 1 January 2027. Another auditor scores the other rows (`AUDIT_LOW_SPEED.md` beside this file).

**Rules used.** Those of `_records/2026-12-30_rescore/AUDIT_RESCORE_20261230.md`, element definitions of `2026-12-11_MATURITY_PLAN.md` lines 19 to 75.
1 = informal evidence, gaps known. 2 = documented and registered evidence on the main cases and some independent review saved on disk (registered = the rule was written before the data). 3 = comprehensive, reviewed, uncertainty quantified, automated regression, reproducible.
The level measures the evidence, not whether the agreement is good. A fault known to act on delivered numbers, neither quantified nor cured, counts against its element.

**§** = the level would be lower if only public main (8b8047f) counted; the lower level is given. Paths: PRIV = `02_PRIVATE_PROJECT_DEVELOPMENT`, PUB = `01_PUBLIC_PROJECT_REPOSITORY`, DOCS = `PRIV/memory/project_docs`, REV = `DOCS/_records/2027-01-01_reviews`, VF = the folder `Validation` of branch validation-cases at f646001 (read from a `git archive` copy, because the working folder was being changed).

Not opened, as ordered: the two maturity reports of 31 December and 1 January.

## 1. The levels

Old level, then new level where it changed.

| Row | G | P | CV | SV | V | U | GV | OR | SQ |
|---|---|---|---|---|---|---|---|---|---|
| C1 transonic analysis and design | 2 | 2 | 2 | 1 | 2 | 1 | 2 | 2 | **1→2** |
| C3 hydrofoil design without vapour, inception limit | 2 | **1→2§** (main: 1) | 1 | **1→2** | 1 | 2 | 2 | 2 | **1→2** |
| C4 cavitating analysis | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| C7 section to wing | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| C9 lattice-Boltzmann solvers (new row) | 1 | 1 | 1 | 1 | 1 | 1 | — | 1 | 1 |

Four cells rise, none falls, none is at 3. Three of the four rises are narrow; section 2 says why.

## 2. Cells that change

### C1 SQ, 1→2
The reason for 1 was: "adjoint and optimiser, half of the capability, are private, untested and partly uncommitted. No CI" (`_records/2026-12-11_maturity/AUDIT_LEVELS.md:215` and following). None of it holds any more.
- The transonic solver and its design programs are in public main since 724a6fc (31 December 01:25), with a user page (`PUB/solvers/transonic/README.md`).
- `PUB/tools/tests/transonic_design.jl` checks the march, the slow start, the exact matrix and two design steps. It and the group of 28 transonic tests ran on every push. Main 8b8047f: all nine groups green (GitHub run 53149204545; my `high_speed/gh_jobs.out`).
- Saved reviews of the kernels: `PRIV/validation/review_packed_cgs2_20261113`, `review_recovery_rollback_20261113`, `review_rans_provenance_20261113`.

**Missing for 3:** no version is tagged or released; no test proves that the defaults still give the same bytes; the design test makes two steps on a very small mesh; the case library is not in main.

### C3 P, 1→2§ (main: 1). Narrow
The audit of 30 December named two desk items as all that was missing (`AUDIT_RESCORE_20261230.md:90-91`). Both are done.
- *Tunnel values of the inception test checked at the source:* `VF/hydrofoil_and_cavitation/naca0015_inception/README.md:44` and its `reference/SOURCES.md`, 1 January. This page is on the branch only, hence §.
- *Independent review of the readings:* REVIEW_D recomputed all 18 margins of the first solver and those of the second at conditions 3 and 5; the two differ by 0.0067 (`REV/REVIEW_D.md:61`). The two-model comparison and the inception case were reviewed on 11 December (`_records/2026-12-11_maturity/REVIEW_W19_2_C3P_SASST_HSVA.md`).

Why it is narrow:
- The second solver at conditions 1, 2, 4 and 6 (`PRIV/validation/cross_20261230/R2.md:45-62`, registered 12:07, read 14:45) has no review. I reproduced its margins (section 4, check 1).
- In water tunnels our drag is 24 to 47 % too low. The cause is "likely", not shown, and not reviewed (`PRIV/validation/hydrofoil_cases_20270101/DRAG_QUESTION.md`). This touches drag, not the inception limit.
- No solver has wall roughness. The water surface at 0.6 chord is named on the C97 page but not computed.

**Missing for 3:** those three, each with a size.

### C3 SV, 1→2. Narrow
For the first time a delivered hydrofoil number has a registered family of similar meshes.
- Plan written at 11:31 before the runs, rules R1 to R3 (`PRIV/validation/mesh_family_20270101/PLAN.md:18-21`); 56,212 / 127,232 / 287,616 cells, growth 1.187 / 1.120 / 1.078.
- R2 met: the margin at the required lift stays positive by far more than the mesh uncertainty at conditions 3 and 5 (`PLAN.md:40`), 1, and 2 (`PLAN.md:138`, added at 12:10 before its run).
- A fourth mesh was forecast and confirmed; the limits 10.83 and 62.42 counts were recomputed by REVIEW_F (`REV/REVIEW_F.md:106-107`) and REVIEW_G (`REV/REVIEW_G.md:77`).
- The result for conditions 1, 3 and 5 stands in main (`PUB/designs/hydrofoil_C97/README.md`, "Mesh check"), so no §.

Why it is narrow:
- Nothing for conditions 4 and 6, and nothing on C97 in the second solver, where the room is least (0.0017, `R2.md:57-62`). Its one finer mesh is on the earlier section C and moved the margin by as much as 0.0017 (`R2.md:41`).
- The lift has no order (my values 0.30, 0.27, -0.14, -0.77), and R1 is missed for lift by the letter.
- The family departs from the standard: 320 wall cells a side for 400 (`PLAN.md:7`), and the nose interval.
- The Fine mesh of C97 fails the app's own growth check, 1.2022 to 1.2045 against 1.2 (`REVIEW_F.md:18, 25`). The public C97 page does not say so.
- The friction is about one count low from the wall value of omega (section 3, C1 CV).

**Missing for 3:** all six conditions in both solvers, the two standard rules met, the check run by the app itself.

### C3 SQ, 1→2. Narrow
The reasons for 1 were: private, uncommitted, tests print without asserting, no runner, no CI (`AUDIT_LEVELS.md:357-360`).
- Public main since 724a6fc, with a user page that states limits (`PUB/solvers/hydrofoil/README.md`).
- `PUB/tools/tests/hydrofoil_solver.jl`: 22 asserted checks, among them the flow to 1e-9, the exact matrix with vapour and the derivatives against settled flows. Green on GitHub.
- REVIEW_G read the wall term's code and ran this test itself, 22 of 22 (`REVIEW_G.md:90`), and calls the tests "too narrow" (`:62`).

**Missing for 3:** the design program is not in the automatic tests; no fixed settings; and the published recipe is not yet reproducible from nothing: at Mach 0.05 the start of C97 failed (drag 2.16, residual NaN, `PRIV/validation/hydrofoil_cases_20270101/hydrofoil_c97_two_solvers_from_nothing.out`). The cure (`run_c97_fix.sh`, a first flow at Mach 0.15) was under test while I wrote: the first of its four stages had settled, the second was running.

## 3. Cells considered and left

### C1
- **SV stays 1.** The new check on RAE 2822 Case 9 does not meet the standard. The mesh of 786,432 cells is not a refinement of the one of 196,608: the nose interval is only 5 % finer, the trailing edge 13 %, mid-chord 2.0 to 2.6 times; growth off the wall is 1.14 on both (my `spot3.out`, `spot4.out`). This is the fault for which the cell fell to 1 on 18 December. The halved level inside the same run, which *is* similar, gives lift 0.78608 and drag 0.016932 (0.47 % and 1.4 % away), and it was stopped at its cap of 400 steps with `loads_settled = false` (`PRIV/validation/transonic_cases_20270101/results/case9_fine/summary.toml`). No order, no index. The sentence "The mesh is not the reason for what is left" (`VF/transonic/rae2822_case9/README.md:53`) is wider than its evidence. *Next:* step 2 of section 5.
- **U stays 1.** Spreads exist (two turbulence models on Case 6, flux forms, the angle that gives the measured lift), but "for information": no rule before the data, no band on a design.
- **V stays 2.** Strengthened: 12 cases on the branch, all marked reviewed, raw figures traced by REVIEW_I; limits fixed by checksum before the runs (`PRIV/validation/transonic_cases_20270101/LIMITS_LOG.txt`). Four runs have no limits file (case6_a254, and NACA 0012 a10_1994, a15_1994, a10_fine). Not 3: no uncertainty of test or program in the verdicts, and the Mach number for the verdict on Case 10 departs from the written plan (finding I18, `REVIEW_I.md:88`).
- **CV stays 2, at risk.** The transonic solver holds omega in two cells at the wall. On the builder's flat layer this makes friction 1 to 2.6 % low, about 1 to 1.5 % at Case 9's first cell (`PRIV/validation/wall_omega_20270101/results/layer_pin2.txt`). The correction is built and off; no delivered transonic number was re-read with it, and nobody reviewed it. If it is still so at the next score, mark 1.
- **GV stays 2.** A shocked state is now checked (OAT15A at 3.5 degrees: Mach to 8e-6, angle to 2.8 % in lift), but informally, in `SPEED.md:12`. 2.8 % wants an explanation. *Next:* register and review it, all variable classes, automated.
- **G, P, OR stay 2.** Nothing new that reaches 3: geometry and design tests are small; Case 6 (shock 0.041 chord too far forward, lift -5.8 %) and OAT15A (shock 3 to 4 % too far back) show a model error without a band; unattended designs were not repeated.

### C3
- **CV stays 1, a near miss.** The study of made-up flows is registered and REVIEW_I read its page (finding I9). But as delivered the turbulence quantities are of order 1 or none on slanted cells and the walls about 1.3 to 1.6; the switches that cure most of it are off; the wall density stays near 1.6 even with them, cause open (`VF/code_verification/hydrofoil_made_up_flow/README.md:49-51`). The effect on a finished design is given for lift and drag, not for the lowest pressure, the number this row delivers. The page itself says that the study was not reviewed (`:53`).
- **V stays 1.** Registered and reviewed: only forces (missed) and inception. The comparison with the measured pressures of the 9 % section, the item named on 18 December, is now read but not reviewed. 15 of the 20 pages are marked `reviewed = false`, and most are judged by common limits laid down on 1 January after the runs. **One saved review away from 2.**
- **U stays 2.** Better founded: second solver at all six conditions, mesh share, angle ±0.25 degrees. Not 3: depth, waves, roughness and nose tolerance carry no band.
- **GV stays 2.** 99 rows, largest difference 0.044 %, limits before, method reviewed; a small check runs on GitHub. Not 3: flap and transition variables are not automated.
- **G, OR stay 2.** STEP, IGES and outline of C97 reproduced by REVIEW_D. Not 3: see SQ for the start that failed.

### C4, all 1
- **G:** no standing rule for the analysis sections. **SV:** one page says "no second mesh"; the finer Clark-Y mesh has no steady solution. **U:** scatter known, no band. **OR:** runs fail to settle (the two lowest cavitation numbers of the thin plate, half of the Clark-Y points). **GV:** derivatives with real-water vapour hold only very near the design.
- **P:** the comparison with Acosta's theory has registered limits (length met, lift missed). The page says "the set-up, the formulas and the reading were reviewed" (`VF/hydrofoil_and_cavitation/flat_plate_partial_cavity_theory/README.md`). The saved reviews (`PRIV/validation/acosta_wn4b_20261212/REVIEW_ACR*.md`) are all of 12 December; the arms were read on 17 and 18 December (`_records/2026-12-10_cross_transfer/ACOSTA.md:772, 881`). **I found no review of the reading; the page's sentence and its `reviewed = true` should be corrected.** With such a review P still wants the nonlinear theory asked for on 18 December.
- **V:** cavity lengths 0.48 to 0.85 of the tunnel's, pages unreviewed, limits after the runs.
- **CV:** forming of vapour is of order 1.51 by my reading; the page blames the test itself in part.
- **SQ:** the program is the one of C3, now public. I hold 1 because the only automatic check of a cavity asks that it grows within wide bounds, and the cavity cases need stored flows that are not in the repository (`REVIEW_I.md:216` and its section 5).

### C7, all 0
No lifting-line, vortex-lattice or other wing program in `PUB/solvers`, `PUB/src`, `PUB/tools`, `PUB/apps`, `PUB/studies` or `PRIV/tools`.

### C9, first score
One level for the three together; the weakest governs. GV has no meaning here: no derivatives exist.

| Element | Level | Evidence | Where one differs |
|---|---|---|---|
| G | 1 | The common section definition does not reach these solvers (`DOCS/2026-12-11_ONE_GEOMETRY_PLAN.md:77`, stage not done) | Card: a body's wall acts 0.6 to 1.3 cells inside the fluid (`_records/2027-01-01_validation_folder/BUILT_lattice_boltzmann.md:50`; half cell of 0.75 in `PUB/src/geometry/domain_generation.jl:76`). Octree: cells at its box walls are never refined (`:46`) |
| P | 1 | Registered, but the models fail where they matter | Octree: channel with wall function 12.5 and 23.5 % low. Box: the layer that reaches the hump is too agitated |
| CV | 1 | 27 cases, limits stamped before the runs (`PRIV/validation/lattice_boltzmann_cases_20270101/LIMITS.md`), 19 of the 27 marked reviewed (`REVIEW_I.md`, section 1) | **Octree alone 2§ (main 1)**, box alone 2§ (main 1). Card 1: viscosity four times too large in coarse cells by default (`BUILT:45`), sideways repeat silently lost (`:51`) |
| SV | 1 | No registered family on a delivered number | Box: hump bubble 0.16 to 0.44 chord when the edge cells were halved, no further step. Octree: drag of round bodies first order, cause unknown (`:47`) |
| V | 1 | Rules before the runs, good | **Box alone 2§ (main 1)**: direct simulations, hump, stalled NACA 4412. The hump agrees in part; the stalled section fails all four marks (`PRIV/validation/lbm_section_20261231/REPORT.md:9-12`). Card: no comparison with an experiment in the folder |
| U | 1 | Halves of the averaging time and mesh pairs, informal | same for all |
| OR | 1 | Runs blew up: tilted channel at 5186, finest wavy wall (`BUILT:49, 53`); the card's faults give no message | same for all |
| SQ | 1 | Box and octree are tested on GitHub (17 octree tests) | **Card: no automatic test at all**; the group `gpu` holds one test of the low-speed solver and is not run on GitHub (`PUB/tools/tests/run_all.jl:4, 34`). I found no saved code review of the box or the octree |

## 4. Spot checks

Scripts and outputs in `high_speed/` (Julia, one process, two threads; no solver run).

| # | What | Result |
|---|---|---|
| 1 | C97 margins in the second solver, from 18 stored flows | Reproduced; drag equal in all digits. At condition 4 I read 0.0004 to 0.0007 more, at condition 2 0.0001 to 0.0003, because I take the lowest wall face and the author fits a parabola through its neighbours. The published values are the lower, safe ones |
| 2 | C97 mesh uncertainty of the lowest pressure at the required lift, conditions 1, 2, 3, 5 | 0.00056, 0.00038, 0.00079, 0.00080. "0.0008 or less" reproduced. Margins less this: 0.0151, 0.0125, 0.0121, 0.0124 |
| 3 | RAE 2822 Case 9 on four times the cells | The numbers are right (lift 0.789781 and 0.789734, drag 0.017191 and 0.017168). **The conclusion is not supported**, see C1 SV |
| 4 | Wall omega in the hydrofoil solver | Ten drags reproduced. Not quoted in the plan: on the 9 % section at 4 degrees the option raises drag by 6.9 % (0.010539 to 0.011268) |
| 5 | Drag in less compressible water against the tunnel | -26.6, -29.0, -43.9, -46.7 % reproduced |
| 6 | NACA 0015 inception, loads of three raw runs | 0.46061, 0.68095, 0.89042 reproduced, all settled |
| 7 | Orders for made-up flows | Reproduced from `errors.csv` (1.96, 1.93, 1.35, 1.51; turbulence -0.07 and 0.11; outlet 1.52; far field 1.42). My script failed on the wall rows; by hand the wall density gives 1.57 |
| 8 | Box: stalled 4412 and hump | +35.6 %, -33.6 %; bubble 0.4154 chord, -4.5 %: reproduced |
| 9 | Octree: sphere at Re 100 | 1.1040 against 1.087, +1.56 %: reproduced |
| 10 | GitHub | 31 runs: 24 passed, 2 failed (branches), 5 cancelled; main 9 of 9. Two requests used |

## 5. The three cheapest steps

1. **One saved independent review of the hydrofoil pages.** Measured pressures of the 9 % section, C97 in the second solver at conditions 1, 2, 4 and 6, condition 2 of the mesh family, the orders, the reading of Acosta's theory. Desk work, no run. Raises C3 V to 2, secures C3 P and SV, removes one of two obstacles of C4 P and one of C3 CV.
2. **One true transonic mesh family.** RAE 2822 Case 9, or better a design: three levels taken from one finest mesh by leaving out nodes, growth at most 1.057 on the finest, every level settled (raise the cap of 400 steps). Write first the limits and a band for model and angle. Then order, index, review. Raises C1 SV and C1 U to 2.
3. **Make the reviewed second-order switches of the hydrofoil solver the default**, re-read the lowest pressure of C97 with them, and add one cavity with a stored length to the automatic tests. Raises C3 CV to 2; C4 CV and C4 SQ come within reach.

Next after these, cheap too: for the card solver, default viscosity `physical`, the marking of solid cells, one test in `run_all.jl`. It lifts what holds C9 CV and SQ down.

Publishing the branch validation-cases removes the § of C3 P.

## 6. Remarks

- **Two sentences on public pages to correct before the merge:** the Case 9 mesh sentence, and "the reading [was] reviewed" on the flat-plate page. And one to add: the C97 page should say that its mesh fails the app's growth check.
- **Departure from my instructions:** I once changed into the public repository to read files and ran a read-only `git log` there, where `git -C` was asked. Nothing was altered.
- **Not checked:** the hydrofoil cases' raw files beyond section 4; the transonic cases other than Case 9 (I rely on REVIEW_I); the source page of the inception test (I rely on the page); the run of NACA 0012 on the finer transonic mesh, unfinished at 22:55.

## 7. Files relied on (md5, 23:02)

| File | md5 |
|---|---|
| DOCS/2026-12-11_MATURITY_PLAN.md | 0bef81549d93662f8ed665f690f6820d |
| DOCS/_records/2026-12-30_rescore/AUDIT_RESCORE_20261230.md | 0ee43868fdc3636468ae21e126521976 |
| REV/REVIEW_D.md | a29d45bf26a359a59eecb62100f7c88d |
| REV/REVIEW_F.md | 40c0173f2a8002e855de33c4281bb9f7 |
| REV/REVIEW_G.md | db67f4e039dfb8291d904361e23a209b |
| REV/REVIEW_I.md | 19430415c8371834db6570b334272e4b |
| PRIV/validation/mesh_family_20270101/PLAN.md | 2e4accdafbd51d99926783834bcf466d |
| PRIV/validation/wall_omega_20270101/PLAN.md | 7146ee22e1a9bce87386235ec3482b82 |
| PRIV/validation/hydrofoil_cases_20270101/DRAG_QUESTION.md | 6c43c0933ca608a214870edb3bbf847e |
| PRIV/validation/transonic_cases_20270101/LIMITS_LOG.txt | 05f04c07ff29e3eef10b523241640a00 |
| PRIV/validation/transonic_cases_20270101/results/case9_fine/summary.toml | 50c3769d3461f48aa5d6157ab90dc4bf |
| PRIV/validation/transonic_cases_20270101/results/case9/summary.toml | 8263a08e0f68f0ee18a40c3ccd50d7fe |
| PRIV/validation/cross_20261230/R2.md | bf51f238c153646a4b05d400e6e058cd |
| PRIV/validation/lattice_boltzmann_cases_20270101/LIMITS.md | 5cc81b3da90f0b19af2c9abeea7761fa |
| DOCS/_records/2027-01-01_validation_folder/BUILT_lattice_boltzmann.md | a2e5b5474c96f51b8d0acfb44622d400 |
| PRIV/validation/lbm_section_20261231/REPORT.md | f8c18be23d79a41806eacd4cf00505e5 |
| PUB/designs/hydrofoil_C97/README.md | 3dc8433e4a26dd87a0560a5fc57760b8 |
| PUB/.github/workflows/tests.yml | 8fc18e9a3496343af42b86273f07ed3d |
| PUB/tools/tests/run_all.jl | 435a437ea8c61a9d62645f747ddb618e |
