# Design Studio follow-up review

Independent Codex review, 22 December 2026 Madrid. Source and existing records only. No calculations or new measurement readings by the reviewer.

## Additional air comparison

**Accepted before measurement.** AIR_CHECK.md SHA-256 9e55ead3e1c12a0e492db5c65fb5da697bd18ccc4b9c8af9f7b26d674c991ede is a suitable descriptive check. Ladson reference metadata identifies Re 6 million, Mach 0.15, tripped transition, the three relevant grit groups and angle, lift and drag columns. Keep one design case per selected observation, including repeats. Set dc and the optional minimum transition constraint to zero, with the nominal shape only. Use prediction minus measurement for signed errors and measured positive drag as the relative error denominator. Label any incomplete group. Retain the difference in Mach number and roughness assumptions in every interpretation. No extension of the result to other shapes, fluids or the entire operating range.

## Implementation changes

- engine.jl now checks the native state before granting a retry, including branch rejection, surface coverage, transition bounds, positive drag and finite residual. Only cl_not_reached can request one replacement. core2.out reports 19 recovery and stability checks passed, 9 history checks passed and the real three-start P6 check passed. The added negative controls deny retries for missing residual, two rejected branches and an unknown status. The previously identified recovery blocker is closed.
- The print stylesheet now preserves table identifiers. The saved JSON remains the complete record of the fluid and numerical settings. I recommend printing the fluid properties and minimum geometry constraints in the summary as well.
- server.jl now prepares a separate AC75 presentation copy, strips the dummy q, c and drag fields, and separates withinGapAllowance from samePressureDecision. The browser includes library identity in the AC75 download. Preserve the original evidence file as archived. Use the corrected export for decisions.

No remaining pre-measurement blocker. The numerical outputs remain screening evidence. Live operation and the final server tests are separate checks by the builder.

## Geometry, dispatch and Ladson evidence code

Follow-up source review on 22 December 2026 Madrid. Read geometry3.out and server1.out. No new calculations, solver jobs or pressure or load readings.

- Both candidate and outer calls through Base.invokelatest pass the same chosen solver or design function, operating inputs and mode. No change to numerical budgets or qualification rules was identified.
- Original AC75 export verifies each A1 definition against the pinned Foil Desk identity. Foil Desk prepare.jl checked knots and control points against the sampled source. The degree-four, unit-weight STEP path uses the original curve through the Lab CAD writer, subject to its sharp trailing edge convention. The 41-control-point fit for editing carries a source identifier, maximum sampled distance and re-analysis warning. This distance describes fitting only. Other modified geometries retain the segmented export.
- Airfoil Lab JSON input uses the existing clamped B-spline reader, normalization and contour checks. One additional input guard is advisable. Lab definitions expect lower trailing edge first. A reversed control polygon can still satisfy the data schema and intersection checks. Require positive signed area after sampling in XFOIL order, or reject with an orientation message before solving or deflecting the flap. Cover this with a reversed-definition test. This concern does not affect the six pinned original sections or the Ladson comparison.
- geometry3.out reports 51 successful geometry, CAD, input and selection checks, including the six editable fits. server1.out reports 25 successful private UI and reporting controls and two checks on the live demonstration evidence. These tests inspect generated files and application behavior. No third-party CAD round trip was reviewed.
- air_check.jl implements the reviewed reference identity, zone and row selection, nominal 0012 case, forced transition, two-start Design mode, complete retention of unqualified rows and per-grit and pooled reporting. Eligible rows use the first accepted angle and largest accepted drag coefficient. Signed errors use prediction minus observation, with observed drag as denominator. No calibration or physical pass is implied.

The builder subsequently added the positive signed-area check in source(x) and a reversed control-point and reflected-knot test for each editable fit. I verified those changes in source. The earlier geometry3.out predates these extra tests. No further source-review blocker for the scoped private workflow.
