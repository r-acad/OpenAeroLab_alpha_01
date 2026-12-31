# 2D section solver fidelity and robustness

22 December 2026 · Airfoil Lab and the design engine · 3D deferred

## Design decisions

Use JXfoil and XFOIL for fast comparisons within a demonstrated range. Do not rank close designs solely on small predicted drag differences. On this one measured NACA 0012 set the mean absolute drag errors span 2.27–2.49% and individual errors reach 6.10%. The differences between these means are small relative to the errors. This is neither a universal uncertainty estimate nor a statistical tie test.

Check the required force before using a pressure margin. The six fixed-angle calculations reproduce the old fixed-angle results. They undershoot the required lift at every point. P1 is the clearest example. Its apparently positive margin at fixed angle is accompanied by a 0.102 lift coefficient shortfall. Keep the matched-load decision and the existing two-phase restrictions. The two-phase startup test below does not establish onset on a design section.

## Air at measured angles

PLAN.md, PROTOCOL.md, REVIEW.md, PROTOCOL_REVIEW.md and IMPLEMENTATION_REVIEW.md cover the design and independent reading. study1 stopped before any measurement on Windows path comparison. measure_b1.jl and study1.sha256 remain. The only driver repair before study2 was file identity and path diagnostics. The 95 frozen candidate sources and data in study2/sources reproduce the staged portion of study2.sha256. The first archive helper stopped with zero files because of a path separator difference. preserve2 verified all 95 by hash.

All 15 Ladson points from the earlier AIR_CHECK selection, at their own angles, Re 6 million, Ncrit 9, trips 0.05 chord both faces, one NACA 0012 definition. There are five angles per grit. JXfoil starts with 161 points and returns 160 projected samples. XFOIL starts with 401 and uses 240 nodes. Neither the meshes nor transition models are identical. The nominal trips approximate the grit. Mach zero tests incompressible screening. XFOIL at 0.15 uses the experimental Mach. The earlier matched-lift experiment answers a different question.

Study2 as registered found JXfoil usable on 15/15, both XFOIL groups on 0/15 and no common set. Each executable solve returned a polar, a successful exit and 240 pressure rows. The old split shared the first of two nose stations with identical printed x and distinct pressures. This introduced a duplicate on the lower face and a count of 241 in the summary. All original outputs remain under study2. audit.out verifies node counts, station minima and coverage separately. Its printed maximum over an empty XFOIL pressure set defaults to zero and is undefined for the original reading.

NOSE.md, NOSE_REVIEW.md, nose.sha256 and nose.jl describe a **retrospective file correction**. The second reading reconstructed all 240 original ordered pairs in every file, verified the polar coefficients and retained the original eligibility and scoring rules. No simulation was repeated. All 15 keys are common and usable for all three settings. No retries, pressure-load warnings or late trips on these 45 rows. Full results are in nose.json and nose.out. These rows were already observed when the reader was corrected.

| Solver | Mach | Mean absolute CL error | Max | Mean absolute CD error, % | Max, % | Max normal load discrepancy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| JXfoil | 0 | 0.0371 | 0.0594 | 2.49 | 6.10 | 0.03724 |
| XFOIL | 0 | 0.0371 | 0.0592 | 2.38 | 5.92 | 0.00145 |
| XFOIL | 0.15 | 0.0478 | 0.0781 | 2.27 | 5.57 | 0.00222 |

| Grit | Solver | Mean CL error, absolute | Max | Mean CD error, absolute % | Max, % |
| --- | --- | ---: | ---: | ---: | ---: |
| 80 | JXfoil | 0.0401 | 0.0594 | 2.39 | 5.11 |
| 80 | XFOIL M0 | 0.0401 | 0.0592 | 2.18 | 4.66 |
| 80 | XFOIL M0.15 | 0.0509 | 0.0781 | 1.60 | 2.67 |
| 120 | JXfoil | 0.0365 | 0.0505 | 3.29 | 6.10 |
| 120 | XFOIL M0 | 0.0365 | 0.0503 | 3.14 | 5.92 |
| 120 | XFOIL M0.15 | 0.0471 | 0.0692 | 3.00 | 5.57 |
| 180 | JXfoil | 0.0348 | 0.0554 | 1.80 | 3.52 |
| 180 | XFOIL M0 | 0.0348 | 0.0552 | 1.83 | 3.76 |
| 180 | XFOIL M0.15 | 0.0455 | 0.0744 | 2.22 | 4.47 |

The printed pressure integral is a consistency check. It excludes shear and uncovered edges. Reconstructed JXfoil panels may include inviscid fill. Recomputing 1 − ue² on the retained viscous stations reproduced all 15 air minima. The stricter native coverage check passed only 11/15. Review 80 grit at 8.30° and 10.12°, 120 at 10.10°, and 180 at 10.18° for limited leading-edge coverage. These warnings do not retroactively change the force comparison. See study2/coverage.json.

## Hydrofoil replay

Same 161-coordinate profiles as the pinned catalog. All six points passed native status, pressure integrity and strict viscous sampling, and reproduced each prior fixed-angle CL, CD and station minimum within 1e-7 absolute. The achieved transition exceeded the requested 0.01 by more than 1e-5 chord on one face at P1, P2, P3, P5 and P6. The maximum overrun was about 0.00011 chord. Check station coordinates and strip activity. These are diagnostic flags.

| Point | Required CL | Fixed CL | Margin at fixed angle | W margin at load | Screening comparison with ±0.01 band |
| --- | ---: | ---: | ---: | ---: | --- |
| 1 | 0.500 | 0.3985 | +0.04846 | −0.02155 | Clear vs below |
| 2 | 0.260 | 0.2338 | +0.00955 | −0.00083 | Both sensitive |
| 3 | 0.190 | 0.1684 | +0.00689 | −0.00023 | Both sensitive |
| 4 | 0.370 | 0.3234 | +0.01866 | −0.00273 | Clear vs sensitive |
| 5 | 0.180 | 0.1612 | +0.00658 | −0.00016 | Both sensitive |
| 6 | 0.130 | 0.1177 | +0.01576 | +0.01268 | Both clear |

The screen uses station Cp minimum plus sigma. A positive or negative margin alone cannot predict vapour, damage or ventilation. The replay used exact catalog geometry. Transferring a deflected outline through the Lab DAT importer can renormalize it.

## CFD and water

The two archived compressible RAE 2822 pressure traces integrated within 0.00025 and 0.00027 of the reported normal coefficient. The existing mean absolute Cp errors against measurement were 0.0329 and 0.0390 over 101 and 102 samples, with peak errors 0.283 and 0.328. Consistent integrated forces can coexist with substantial local pressure errors. These were archived comparisons. No new RAE simulation was made. Low-speed tests address boundary conditions, turbulence controls and the linear solve. A new measured low-speed pressure and force comparison remains open.

WATER.md, WATER_REVIEW.md, startup.sha256, startup.out, the three startup CSV files and WATER_UI_REVIEW.md cover the controlled CPU diagnostic. Same two-block blunt foil, uniform start, sigma 0.8, CFL 0.3. All three reached solver time 1.028109285705625e-6 from reset and passed the mass, species, finite state, bounded vapour and flux interface checks. No open interface pair was observed. The logged last rejection on every affected step was the stage 2 source time limit. A step may be retried multiple times.

| Proposal factor | Accepted steps | Retried attempts | Total attempts | Steps with rejections | Relative mass residual | Change in CL | Change in CD |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.99 | 60 | 59 | 119 | 57 | 6.47e-16 | baseline | baseline |
| 0.90 | 38 | 8 | 46 | 6 | 3.94e-16 | −5.67e-5 | −1.69e-6 |
| 0.75 | 42 | 4 | 46 | 2 | 2.68e-16 | −2.30e-5 | +3.20e-6 |

The baseline passed the fixture limit of 60 total retries. Peak vapour fraction stayed near 9.34e-6. Species residuals were below 2e-29. These large startup drag values have no settled physical interpretation. This is one short initial transient and counts attempts only. Default 0.99 stays. Try 0.90 manually where repeated retries occur and compare at equal physical time with adequate averaging. Keep the original solver limits and clock checks. No changes to W, B, C, SF1, flux, model constants, TF2, production evidence or publication decisions.

## Next evidence

1. Test the low-speed solver against measured loads and both pressure traces at matched incidence, transition and Reynolds number, then repeat at the required lift. Keep incomplete coverage and stalled cases visible.
2. Check water robustness through a representative physical interval and a time-step refinement on a measured hydrofoil before applying any automatic proposal rule. Check local pressure minima, averaged loads, vapour and mass balance. The failed two-phase starting-field checks remain open.
3. For compressible flow, compare pressure peak and shock location on an independent case and refined mesh. For the experimental free surface, demonstrate pressure stability and conservation over resolved wave periods. Hold 3D work.

## Software release and verification

The installed changes cover the five 2D Airfoil Lab backends. JXfoil gains prescribed positions on both faces and the Design transfer. XFOIL checks pressure file integrity and assigns each rounded nose value to its proper face. Low-speed and compressible solvers can opt into guarded continuation. A missing, failed, unsteady or unqualified previous result forces a cold start. Existing worker identity and acceptance checks still apply. The water step factor is available for free-fluid two-block water cases with a finite trailing edge. CFD pressure snapshots are kept separate from mean loads. The review list and CSV expose pressure, transition, station coverage and water diagnostics. The existing physical models, solver tolerances, solver budgets and defaults are unchanged.

WATER_UI_REVIEW.md accepted the optional setting. The first install preflight stopped before touching any file because the test names the repository's standard private scratch root. The preflight now recognizes only that exact fallback line and checks the rest of the two new files for project-specific content. preflight2 verified all inputs. Ten local changes were moved into place from the candidate after checking original file hashes and test receipts. candidate.sha256 and installed.sha256 hold the path set. Prior files were retained under TEMP_DELETEABLE/fidelity_2d/previous. No commit, push or edits to the pre-existing spline test.

| Record | Passed | Scope |
| --- | ---: | --- |
| water1.out | 49 | Species free stream and conservation, mass diagnostics |
| flow1.out | 194 | Low-speed controls, boundaries, turbulence and linear solver |
| air1.out | 573 | Compressible mesh, transition, physical time, flux, Newton and turbulence controls |
| lab2.out | 517 | Final staged Lab controls, workflows, markup, design and diagnostics |
| checkui.out | 29 | Water factor transfer to the worker, range, control identifiers and browser script syntax |
| post.out | 110 | Repeat of the dedicated solver checks against the installed source |
| service.out | 30 | Installed hashes, live app and design catalog, preview and static controls |

Counts are Julia assertions from passing summaries. The post-install repeat is already represented in lab2. The browser component fixture also reported 705 internal assertions inside its Julia harness. These are software checks. The solver fixtures use CPU code and do not certify GPU behavior or convergence in each operating regime. The physical checks above have their own evidence limits.

In an isolated in-app browser tab the default NACA 2412 hydrofoil design ran for three operating conditions. **Recheck in JXfoil** applied the DAT, Re 7,496,190.48, angle −0.69327°, Mach 0, Ncrit 9, trips 0.01 and sweep off. The submitted Lab point converged. The displayed upper and lower transitions were 0.0100 and 0.0099. The displayed pressure integral was 0.1559 and normal coefficient 0.1558. The Design minimum Cp displayed −0.4959 and the re-imported section displayed −0.4958. This software exercise used normalized geometry. It is separate from the exact profile replay. The water factor appeared in free fluid, defaulted to 0.99 and accepted 0.90. Guarded continuation appeared off when the low-speed sweep was enabled. No second water simulation was submitted from the browser.

The updated local Workbench listens on 127.0.0.1 port 8058. The previous idle server was replaced after checking process identity and work. An older open page retains its scripts until refresh. Save any unsaved comparison before refreshing. Details in pids.txt.
