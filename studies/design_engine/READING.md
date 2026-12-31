# Engineering release assessment · Design Studio

22 December 2026 · Private two-dimensional design work

**Use the application to narrow the field and plan the next test.** The private engine supports real design comparisons. Absolute pressure, cavitation onset and performance of a full boat still require separate evidence. The earlier W, B, C and starting-field decisions stand. All scientific defaults and public sources were left alone.

[Open the user guide](../../apps/design_studio/README.md) · [Start Studio on Windows](../../apps/design_studio/Start%20Studio.cmd) · [Test plan](PLAN.md) · [Clarifications](PROTOCOL.md) · [Independent review](REVIEW.md) · [Implementation review](IMPLEMENTATION_REVIEW.md) · [Resolution](DELTA_REVIEW.md)

## 1. Engineering analysis

An acceptable result must pass the native solver's checks. For matched lift the engine rechecks the requested load and Reynolds number, finite residual, positive drag, transition, pressure coverage on both sides and solver provenance. If an otherwise valid attempt misses lift, the engine can try one new initial angle at the same conditions. Exceptions and rejected states stop that case. No retry can override disagreement between valid solutions. The new rules leave native tolerances and iteration limits unchanged.

Explore uses one start. Design adds half a degree to the initial guess for a second start. Verify adds the opposite offset as a third check. Recovered cases disclose the missed start. These are checks on sensitivity to initialization. A repeated result can still be wrong. The practical limits are 1% in lift, 2% in drag, 0.002 in quarter-chord moment coefficient, 0.01 in minimum pressure coefficient and 0.1° in incidence. The CFD history check also requires native completion, scheduled diagnostics, positive drag, finite raw residuals and absolute mass imbalance at most 0.001 across the last 40 samples and final state. Archived records only support stability claims on lift and drag.

The numerical tolerances are decision aids. No accuracy percentage is promised for an arbitrary geometry. Recovery has controlled failure tests and the normal calculation has real multi-start evidence. Success rates on difficult operational recoveries remain unknown.

## 2. A common workspace

The local interface connects Foil Desk's private data, Airfoil Lab's geometry and CAD code, the matched-load JXfoil solver, operating-range comparisons and the stored transonic results. Users can save the inputs and results, reopen the brief, export CSV, print the current comparison and export geometry. Full CFD launch and the full Airfoil Lab editor remain separate.

The original AC75 curves exceed the editor's limit of 200 control points. The pinned curves feed STEP directly. The separate 41-control-point editable fits have maximum sampled distances from about 0.000109 to 0.000811 chord across the six shapes. This distance is a fit diagnostic. Analyse each fitted copy before relying on its performance. Altered and coordinate-only shapes export a segmented wire. The importer refuses inverted Lab contours. The original source identity and per-shape hashes are available for tracing results.

## 3. Hydrofoil search

The search enumerates the requested centre and both endpoints for each nonzero variable. It uses worst drag per metre over all accepted starts, profile variants and sampled loads. Every required condition and geometry constraint must pass. Local minimum pressure must exceed the shallow pressure threshold plus the allowance. Drag differences within 2% of the best eligible result form a practical tie. The method is a bounded grid search. A better shape may lie outside the neighbourhood or between samples.

Example from [the live solver tests](design1.out) using the P6 outline at a 450 mm reference chord and 11 kN/m. The water speeds are 34, 36 and 38 knots. The nominal depth is 1.2 m with a 0.3 m excursion. The coefficient allowance is 0.01. The thickness tolerance is ±1% of each proposed thickness. The operating point differs from the original iteration 42 study.

| Thickness versus source | Samples | Worst drag, N/m | Minimum shallow margin | Decision |
|---|---:|---:|---:|---|
| 100% | 9/9 | 651.62 | 0.2403 | Shortlist |
| 96% | 9/9 | 645.37 | 0.2508 | Shortlist |
| 104% | 9/9 | 658.21 | 0.2294 | Shortlist |

These data alone provide no reason to sacrifice thickness. A separate NACA 2412 example at 21–23 knots, 4 kN/m and flap settings of 0°, −2° and +2° also produced a three-way tie. Its nine operating points were complete. This demonstrates that flap shape and build sensitivity enter the decision. Structural feasibility still requires its own engineering analysis.

## 4. AC75 iteration 42

[Six comparisons and all 30 pitch samples](ac75a.json) · [Recorded summary](ac75a.out)

The six original matched-lift pressure margins were reproduced to the precision of the prior table. The first column below uses the zero-pitch B record, verified against W to within 0.000001 by the archived library builder. Positive margin means predicted pressure above the vapour threshold. The new screen requires more than +0.01 and lift within 1% of the target.

| Point | W margin | JXfoil at W angle | JXfoil at target lift | Lift error at W angle, CL | Qualifying B samples |
|---|---:|---:|---:|---:|---:|
| 1 | −0.02155 | +0.04846 | −0.26120 | −0.10153 | 0/5 |
| 2 | −0.00083 | +0.00955 | −0.01186 | −0.02623 | 0/5 |
| 3 | −0.00023 | +0.00689 | −0.00928 | −0.02163 | 0/5 |
| 4 | −0.00273 | +0.01866 | −0.03215 | −0.04662 | 0/5 |
| 5 | −0.00016 | +0.00658 | −0.00786 | −0.01882 | 0/5 |
| 6 | +0.01268 | +0.01576 | +0.00735 | −0.01225 | 1/5 |

**The main discrepancy at point 1 appears when matching lift.** Holding the original angle gives a margin difference of +0.070008. Restoring the missing lift changes the quick model's margin by −0.309655. The net difference is −0.239647. Before using the fast method to select shapes near this limit, check how the geometry, reference angle, lift integration and pressure peaks compare between the two methods. A decomposition of the gap does not identify which model is physically right.

Nine B samples clear the pressure band, eight are sensitive and 13 are below it. Six meet the load requirement. Only P6 at the original pitch meets both in B. At that same design condition the independent quick method gives +0.00735 at target lift, which is sensitive. No physical release follows. The raw diagnostic JSON uses unit placeholders for q and c and therefore contains a coefficient in its matched drag field. Use CD for this comparison. The app removes those placeholder fields and reports class agreement separately from numerical proximity.

No new two-phase simulation was run. The earlier starting-field investigation stopped without qualifying the two-phase check. Physical validation still requires an appropriate liquid model and measured lift, surface pressure and inception data for the relevant foil and conditions.

## 5. Airfoil design

The low-speed and natural-transition NACA 2412 demonstrations each produced three complete Design points. For a separate NACA 0012 wind-tunnel comparison, the model used two starting angles and matched measured lift at Reynolds number six million. All 15 points qualified numerically.

| Test surface | Points | Mean absolute angle error | Mean absolute relative drag error | Largest absolute relative drag error |
|---|---:|---:|---:|---:|
| 80 grit | 5 | 0.366° | 4.075% | 8.646% |
| 120 grit | 5 | 0.332° | 4.148% | 6.603% |
| 180 grit | 5 | 0.318° | 2.257% | 5.289% |
| All | 15 | 0.339° | 3.494% | 8.646% |

[Protocol](AIR_CHECK.md) · [Recorded differences](air1.out) · [Attempts and statistics](air_check.json)

The measured Ladson data are from NASA TM 4074 via the NASA Turbulence Modeling Resource. The measurements used Mach 0.15. The model was incompressible with a prescribed 5% trip, so the discrepancies include differing physical assumptions. These results argue for caution when using small predicted performance gains. They do not measure error in the hydrofoil method, the natural-transition prediction or the difference between two nearby designs.

**Transonic comparisons.** Twelve of 14 stock versus optimized RAE 2822 pairs have adequate evidence. The stock calculation did not reach its native load criterion at Mach 0.734 with target CL 0.880 or Mach 0.750 with target CL 0.824. The complete envelope has no winner. On the 12 qualified pairs alone the optimized shape has a lower worst drag coefficient, but at Mach 0.700 and CL 0.824 it increases drag by 12.86%. Selection depends on where the aircraft operates.

| RAE 2822 baseline | Covered pressure taps | Mean absolute Cp error | Peak absolute Cp error |
|---|---:|---:|---:|
| Case 9 | 101/102 | 0.03291 | 0.28325 |
| Case 10 | 102/103 | 0.03902 | 0.32849 |

The baseline comparisons use Cook, McDonald and Firmin, AGARD AR 138, Appendix A6, with corrected computational conditions. Each tap was compared on its own surface by interpolation inside coverage. Large local errors coexist with small average errors. These measurements do not validate the optimized shape. The interface uses archived CFD and never approximates transonic flow with the low-speed solver. [Archive, measurement records and source hashes](aeroa.json) · [Summary](aeroa.out). Change percentages printed for failed pairs in the developer log are raw diagnostics and are excluded from the application.

## Release checks and remaining work

The final runs passed [29 engine checks](core3.out), [57 design and CAD checks](geometry4.out) and [31 server and evidence checks](server2.out). The server tests include access restrictions, invalid cases, the AC75 export, the transonic refusal and the recorded low-speed comparisons. Failed development tests and fixes are retained in geometry1.out through geometry3.out and the implementation reviews. The first browser build loaded the solver on opening the page. That work now starts when analysis is requested. The first solve still incurs Julia compilation.

Next, prioritize the point 1 lift disagreement and measured pressure evidence. For aerodynamic deployment, resolve the two missing stock solutions and run matched tests on a new design. The present release supports engineering screening. A fully validated cavitating-flow workflow, arbitrary live transonic optimization within Studio, continuous optimization, and section-to-wing analysis remain open.
