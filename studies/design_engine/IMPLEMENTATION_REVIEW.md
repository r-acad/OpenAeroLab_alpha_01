# Design Studio implementation review

Independent Codex review, 22 December 2026 Madrid. Scope includes apps/design_studio, the AC75 and RAE readers, and core1.out, design1.out, ac75a.out and aeroa.out. Compared to the reviewed PLAN.md and PROTOCOL.md. Source inspection and reading of existing logs only. No new calculations or interactive testing by this reviewer.

## Initial disposition

Hold the live screening recommendation until recovery is restricted as specified. Preserve the observed logs. Three corrections are needed before relying on output in design reviews.

1. **Recovery.** In engine.jl, analyse retries any result with converged=false. This also covers a redacted or nonfinite solution. JXfoil operating_modes.jl can return cl_not_reached while preserving a rejected branch in provenance.selection. A later successful start can therefore replace an invalid state. Limit retry to explicit admissible nonconvergence, checking finite valid operating data, residual and outputs, surface evidence and rejection flags first. Keep missed lift distinct from corrupted evidence. Add negative controls in which the next start would otherwise succeed. Retain the successful retry test.
2. **Print.** The print stylesheet hides all buttons, including candidate IDs and operating speed or target lift. Render table button labels as text in print. Include the fluid, constraints and units required to interpret the table.
3. **AC75 export.** ac75.jl supplies unit placeholders for q and c, so the matched drag field is a coefficient rather than a dimensional line load. Omit q, c and drag in the served and exported AC75 data. Also distinguish pressure difference within 0.01 from identical band decisions. P6 has W +0.012682 and matched JXfoil +0.007353, so the existing consistent flag is inappropriate as decision agreement. Preserve the library identity on download.

## Evidence and limits

- core1.out reports 14 recovery and stability controls, 9 history controls and the P6 three-start test passed. The P6 starts all report final_state and clear. The controlled recovery example uses a test double. No evidence that recovery has been validated over broad difficult operating ranges.
- design1.out reports 14 design controls passed. All three live thickness choices, including the reference, remained in the practical tie. The three flap options also tied. Forced and free transition runs returned all three requested lift points. The full 27-geometry control uses a test double. These are demonstrations of discrete screening.
- ac75a.out reports all six matched pressures reproduced the earlier rounded values. Only one of 30 original pitch samples meets both the new load and pressure screens. P1 shows a large lift discrepancy at fixed angle and a large shift on matching load. The comparison cannot establish physical cavitation margin or clear the previous two-phase stop.
- aeroa.out reports 12 of 14 qualified pairs. The missing stock results at Mach 0.734 with target 0.880 and Mach 0.750 with target 0.824 prevent a full-range ranking. The interface withholds a verdict for incomplete selections. Pressure comparisons cover 101 of 102 taps for case 9 and 102 of 103 for case 10. Only lift and drag histories are available. The archive comparison does not enable new transonic calculations on arbitrary sections.

Use the saved study JSON for reproducibility. A DAT reimport goes through Airfoil Lab normalization and may shift or scale a deflected outline. STEP is a segmented section wire. Neither export establishes manufacturing tolerances.
