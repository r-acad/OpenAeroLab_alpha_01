# High-lift drag on a NACA 0012 section

**HL1 · Private engineering study · 23 December 2026**  
[Interactive comparison](Drag_review.html) · [Force table](report_combined/conditions.csv) · [Paired changes](report_combined/sensitivity.csv) · [Registration](REGISTRATION.md) · [Study log](STUDY_LOG.md) · [Protocol](PLAN.md) · [Binding clarifications](RESOLUTION.md)

**Decision.** Keep the current defaults. At 14° the production solver again predicted too much drag, by 12.81% at equal lift against the primary reference. Lower incoming turbulence had little effect in the archived sweeps. The new refined mesh ran out of time, so the size of the mesh effect at 14° remains unknown. Do not fit a drag correction or use the unfinished field to select a section.

## What a designer can use

These are tests at individual operating points. A small lift error did not ensure useful drag at the same load. A **screen** requires an absolute lift coefficient error no larger than 0.05 and drag errors no larger than 10% at both equal angle and equal lift. The calculations must first pass the solver and consistency checks.

| Angle | Recommendation for the archived CFD settings |
|---|---|
| 10° | Use for screening. Both incoming turbulence settings passed with all three surface preparations. Small predicted improvements still deserve a matched comparison. |
| 12° | Treat as sensitive to surface preparation. The 80-grit result passed close to the limit. Both other curves failed. |
| 14° | Check high-lift drag independently. The older solver exceeded the drag limit at both equal angle and equal lift with every grit. |
| 16° | Avoid relying on absolute drag or ranking close designs. Both archived calculations missed and the panel solver failed to achieve the requested lower trip. No current CFD refinement test at 16°. |

## Current 14° check

The installed Standard and Fine presets give the same grid. The second grid used a separate private configuration. Both meshes initially triggered column redistribution and passed all nine final checks. Both marches reproduced the parent and remapped coordinates of their corresponding preflights. The same sharp section, Reynolds number, inlet conditions, model, cold start and iteration limits applied in both runs.

| Numerical result | Lab mesh | Refined mesh, A2-M* |
|---|---:|---:|
| Cells | 73,728 | 127,232 |
| Solver outcome | STEADY | INCOMPLETE |
| Accepted steps out of 3,500 | 2,083 | 1,298 |
| March time | 2,424 s | 7,201 s |
| Momentum residual, limit 10⁻⁶ | 1.78 × 10⁻⁷ | 0.118 |
| Larger turbulence residual, limit 10⁻⁷ | 9.99 × 10⁻⁸ | 0.342 |
| Median / maximum wall distance in wall units, y+ | 0.74 / 3.29 | 0.11 / 0.47 |
| Rejections due to the coupled linear solve | 28 of 259 | 165 of 166 |
| Median numerical step size, last 100 accepted steps | 0.25 | 0.00441 |
| Median linear iterations, last 100 accepted steps | 60 | 850.5 |

The [Lab run](lab/result.toml) passed [numerical admission](admission.out). CL was 1.43331 and CD was 0.018284. The integrated normal force from pressure differed from the reported normal load by −0.00153. At 80 grit the interpolated measured CL was 1.41894. Measured CD was 0.016015 at angle and 0.016207 at the calculated lift. [Errors at all three surface preparations](report_lab/conditions.csv) follow.

| Grit | Lift error at angle | Drag error at angle | Drag error at equal lift |
|---|---:|---:|---:|
| 80 | +0.01437 | +14.17% | +12.81% |
| 120 | +0.00136 | +16.86% | +16.61% |
| 180 | +0.00836 | +20.29% | +18.74% |

The [refined run](dense/result.toml) reached its 7,200-second limit at the end of a step. Conservation and pressure integration passed, but the flow and turbulence residuals were still far above the registered limits. Its last forces remain in the raw record for diagnosis only. There is **no qualified current mesh pair**. The different wall resolution, wake spacing and point distribution also preclude attributing the slowdown to a single grid feature.

**Next practical test.** Before spending another two hours on this grid, isolate the coupled flow solver's convergence on the same saved state. [The step history](cost.out) shows that small accepted advances and expensive linear solves persisted through the final 100 steps. The [coupled solver](../../../01_PUBLIC_PROJECT_REPOSITORY/solvers/pbcav_s1030/src/pbcav/linsolve_coupled.jl) records a failed linear solve when its inner iteration misses convergence. A short, separately reviewed comparison of the existing solver controls should measure rejected steps, work per unit of numerical advance and true residual at unchanged tolerances. Require a clear speed benefit on the refined case and no deterioration on the Lab control before proposing another full run. The current evidence identifies a computational bottleneck. It does not explain the physical drag bias.

## Archived inlet sensitivity

The archived sharp-section runs used the same geometry, parent and remapped coordinates, solver revision and starting pattern. The 10° point began cold. Each later point started from the preceding qualified angle within its own series. The inlet turbulence intensity and viscosity ratio changed together, from 1% and 10 to 0.1% and 0.1. This cannot separate the effects of those two inputs or reproduce a roughness strip.

| Angle | Original lift error | Original drag error at angle | Original drag error at lift | Calculated drag change with lower inlet turbulence | Lower-inlet drag error at lift |
|---|---:|---:|---:|---:|---:|
| 10° | +0.01538 | +0.45% | −0.48% | −0.25% | −0.74% |
| 12° | +0.01515 | +9.66% | +8.08% | −0.22% | +7.78% |
| 14° | +0.01439 | +14.11% | +12.75% | −0.18% | +12.51% |
| 16° | +0.00634 | +15.28% | +13.51% | −0.13% | +13.23% |

The measured reference above uses 80 grit. At 14°, the calculated pressure component decreased by 0.0000413 and skin friction increased by 0.0000091. Neither component is measured separately in this reference. The total change is too small to account for the discrepancy. Changing inlet conditions just to improve agreement has little justification here.

At 12°, the original drag error at equal lift rose to 13.23% for 120 grit and 11.48% for 180 grit. At 14° those errors were 16.54% and 18.67%, and at 16° they were 23.91% and 17.80%. Moving between the available surface preparations does not remove either high-angle miss. These are differences between test curves. They do not define confidence intervals.

[Archived and A2 force comparisons](report_old/conditions.csv) · [Paired changes](report_old/sensitivity.csv) · [Convergence and geometry checks](report_old/details.json)

## Historical grid evidence

An independently recorded A2 grid family supplies a control at 10° and a high-lift point at 15°. For the latter, use the three accepted reruns under [Amendment 3](../../memory/project_docs/2026-10-28_A2_NACA0012_TMR_READINGS_AMENDMENT3.md). The original study compared numerical methods. Here the raw, uncorrected lift and drag are compared with the wind tunnel. The original verdict is unchanged.

| Angle | Change in drag from medium to fine | Fine error at angle, 80 grit | Fine error at equal lift, 80 grit |
|---|---:|---:|---:|
| 10° | −0.88% | +3.79% | +3.24% |
| 15° | −0.55% | +18.87% | +19.65% |

A2's coarse mesh had a spacing exception. Its changes to fine of −3.31% and −2.61% are diagnostic only. The medium and fine results support the same decision at both angles. Their small difference at 15° coexists with a large experimental discrepancy. Different inlet settings, solver revisions and grid families prevent applying this change as a correction to the app.

## What the transition tests establish

All 24 XFOIL targets produced a native converged result. Only 13 met the full checks, yielding nine usable pairs out of 24. One finite-edge case at 14° used the built-in continuation retry. All eleven excluded targets reported lower-face transition aft of the requested limit. The limit permits natural transition earlier along the flow.

- None of the eight 1% settings achieved the requested transition on both faces. This leaves the direct 1% versus 5% comparison unanswered. The [14° log](panel/s01m15_14/xfoil/point_001_+14.000000_67a677c4/direct/output.log) reports that the stagnation point had passed the lower strip. This is where the incoming flow divides around the nose.
- At 5%, the sharp section at Mach 0.15 passed the numerical checks at 10°, 12° and 14°. The upper transition positions were 1.53%, 1.14% and 0.93% chord. The lower position was 5% in each case. At 16° all three forced 5% settings failed the transition check. The [sharp 16° log](panel/s05m15_16/xfoil/point_001_+16.000000_4a2b92ff/direct/output.log) records the same stagnation warning. Natural transition at 16° does not substitute for the missing comparison.
- Moving from zero Mach to 0.15 at the 5% limit raised computed sharp-section drag by 2.26%, 3.43% and 4.16% at 10°, 12° and 14°. These changes exceed the 2% practical threshold. Their sign and magnitude apply only to this panel model.

### Why equal lift matters at 14°

| XFOIL case at Mach 0.15 | Calculated lift coefficient | Calculated drag coefficient | Error at angle | Error at equal lift |
|---|---:|---:|---:|---:|
| Sharp, 5% limit | 1.4186 | 0.01578 | −1.46% | −1.44% |
| Sharp, natural | 1.4930 | 0.01516 | −5.34% | −17.08% |
| Standard finite edge, 5% limit | 1.5350 | 0.01667 | +4.09% | −17.28% |

All three appear plausible from drag at angle alone. The natural and finite-edge cases change lift by enough to miss both the lift and matched drag criteria. The finite-edge comparison changes the section definition as well as its closure. Only the sharp, 5% case represents a useful comparison here. Its good agreement at 14° cannot establish that imposing the same trip in CFD would remove the CFD discrepancy.

[Panel forces and exclusions](report_panels/conditions.csv) · [Panel sensitivities](report_panels/sensitivity.csv) · [Actual transition and attempt records](report_panels/details.json)

## Interpretation and traceability

The [independent final review](FINAL_REVIEW.md) accepted the report for screening. The [combined reading](combined.out) admitted 28 of 40 cases and 17 of 33 pairs, including two coarse-grid comparisons retained only for context. The [211 software checks](check2.out) confirmed the output against the sealed records. They do not establish physical accuracy.

The [Ladson wind-tunnel data](https://ntrs.nasa.gov/citations/19880019495) use Mach 0.15, nominal Reynolds number 6 million, and several strip preparations. The primary curve is the local [80-grit series](../../../01_PUBLIC_PROJECT_REPOSITORY/apps/airfoil_web/data/references/naca0012_ladson.dat). The [transcription](../../memory/project_docs/_records/2026-10-01_naca0012/references/ladson_tm4074_rows_transcribed.txt) notes small Reynolds number differences and the Table IX heading ambiguity. The CFD uses the [TMR sharp geometry](https://tmbwg.github.io/turbmodels/naca0012_val.html), incompressible flow and fully turbulent SST. Its trip source is unimplemented. These data have no matched pressure distribution or measured drag split. No comparison from a different Reynolds number was substituted.

Signed errors use calculation minus measurement. The equal-lift reference is interpolated on the increasing part of each measured lift curve through its first maximum, without extrapolation. Each computed point has its own measured reference at its achieved lift. A change in that error is a percentage-point difference. The two designs may carry different loads. Across pairs, the 2% flag concerns changes in predicted total drag at a fixed angle. An experimental screening decision change is flagged independently.

The earlier low-angle mesh failures and the untested interval through 6° remain outside this study. No change to public solver defaults, AC75 decisions or 3D work.
