# Measurements and design limits for two-dimensional sections

## Low-speed air

The four fine-grid NACA 0012 results at Reynolds number 6 million met the numerical checks for this comparison. These are PBCav results from an earlier version (a43013d1). The reference uses the 80-grit measured curve in Ladson, NASA TM 4074, with Mach 0.15 and a forced trip. The calculation is fully turbulent, incompressible, and uses the NASA TMR sharp trailing edge. The data support a force comparison at the four tested angles only. The physical basis for the comparison gets weaker near separation.

| Incidence | Lift coefficient difference | Drag difference | Drag difference at equal lift |
| --- | ---: | ---: | ---: |
| 10° | +0.01538 | +0.45% | −0.48% |
| 12° | +0.01515 | +9.66% | +8.08% |
| 14° | +0.01439 | +14.11% | +12.75% |
| 16° | +0.00634 | +15.28% | +13.51% |

Calculated minus measured, with linear interpolation only between measured values. The four-point mean absolute errors were 0.01281 in lift coefficient, 9.87% in drag and 8.70% in drag at equal lift. The two higher incidences miss the 10% drag screen by either comparison. For 120 and 180 grit, mean absolute lift errors were 0.00609 and 0.00783. Mean absolute drag errors at angle rose to 13.26% and 13.38%, and at equal lift to 13.94% and 12.79%. Surface preparation matters. Avoid a blanket drag correction.

The earlier 0–5° mesh failed the quality criteria. Four of those points also ran out of time, and 6° has no completed record. The original points remain in archive.json, including their status and mesh failures. They contribute no accuracy credit. There was no calculation at the 15° Gregory pressure condition. At 10° the comparison across different Reynolds numbers gave an upper-surface mean absolute pressure error of 0.067, rising to 0.174 over the first tenth of the chord. The computed suction peak was 0.307 stronger in Cp at common taps, outside the 0.25 screen. This mismatch is motivation to check the flow at the actual measured Reynolds number.

### Matched-Reynolds pressure check at 10°

The production sharp-section PBCav run reached STEADY from cold in 1,481 of 2,000 steps. The worker reported 2,776 seconds of march time. Its mesh generator redistributed the columns to handle a spacing warning. All final mesh checks passed. The momentum, k and omega residuals were 7.93e−8, 9.68e−8 and 4.60e−9. Integrated pressure normal load differed from the reported normal force by −0.00114. No saved field or second attempt was used.

At Reynolds number 2.88 million the calculated lift and drag coefficients were 1.05638 and 0.013652. The separately digitized Gregory lift curve gives about 1.081 near Reynolds number 3 million. This is context only. No matching drag data accompany the pressure record.

The Gregory & O’Reilly upper-surface pressure comparison met all three review limits. Of 24 digitized taps, 22 were bracketed (91.7%). The two endpoints remain unmatched. Mean absolute Cp error was 0.07685, signed bias +0.03834 and maximum absolute error 0.39504. The first 10% chord contributed seven covered taps out of eight, with mean absolute error 0.19809. At common taps the predicted minimum was −5.439 at x/c 0.00218, versus −5.241 at 0.00873 measured. Peak difference was −0.198. The model overpredicted the local suction and placed it closer to the leading edge. Average pressure agreement does not justify using this local peak as a precise cavitation-onset prediction. The full unsampled CFD trace reaches −5.454. Only the upper face was measured, and the digitization, trip, physical Mach number and sharp trailing edge limit the comparison.

## Cavitation in the Caltech tunnel

The archived N60 and N80 runs were on the correct 9% thick NACA 66(MOD) geometry at 4°, Reynolds number 2.05 million, channel height five chords. The readings use 40 frames over passes 9 through 12 from each uniform start, with full physical vapor inventory. The original series reader supplies the twelve mean upper pressure taps and cavity lengths. Earlier runs with a different foil were excluded. The complete historical verdict strings and bands are retained.

| Run | σ | Lift, computed / measured | Drag, computed / measured | Mean absolute Cp error | Cavity length / chord | Vapor spread |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 132 | 0.842 | 0.644 / 0.713 | 0.01720 / 0.01980 | 0.0793 | 0.423 | 2.54% |
| 134 | 0.765 | 0.648 / 0.712 | 0.02372 / 0.03140 | 0.0833 | 0.597 | 103.83% |

Run 132 settled by the vapor check. It still missed lift, the measured cavity extent and the pressure test. Run 134's cavity length fell inside the measured bracket while vapor was still changing. Lift, drag and pressure missed. Conservation passed in both records. Neither history establishes reliable absolute cavitation loads. The newer app reproduces the two archived four-pass summaries, with 10 checks in ctu.out. It separately reports time-aligned station averages from a new tunnel calculation where available. Today's ten nominal pressure stations differ from the historical twelve-tap readings.

For free-fluid Species calculations the app integrates current vapor volume from conserved mass, vapor mass and local pressure at the recorded force times. Its first staged implementation used reference composition and was superseded before installation. Disregard watcheck.out for physical volume. The corrected watcheck2.out covers nine checks on actual CPU cells, including agreement with the production movie field extraction and independent interior sums. Both readers share the thermodynamic inversion. The averaging diagnostic compares four equal parts of the force window and flags spreads over 15%. Short duration, under-sampling, phase closure problems and missing inventories remain review items.

## Compressible air

The Case 6 standard and shear flux trials ran from cold on the same three grids. All three node hashes agreed. Both fine levels qualified numerically and covered 102 of 103 taps. Their intermediate to fine shock shifts were 0.00713 and 0.00220 chord. The coarsest shear run exhausted its load convergence budget. Pressure metrics include the original missed tap in coverage. Upper peak errors use the measured positions, which may miss a between-tap extremum.

| Case and method | Mean absolute Cp error | Upper peak difference | Predicted shock x/c | Measured shock x/c | Shock displacement |
| --- | ---: | ---: | ---: | ---: | ---: |
| 6, SST standard | 0.04464 | +0.07879 | 0.53276 | 0.57786 | −4.51% chord |
| 6, SST shear 0.15 | 0.04344 | +0.06727 | 0.53686 | 0.57786 | −4.10% chord |
| 9, historical shear 0.15 | 0.03291 | +0.01460 | 0.58060 | 0.59718 | −1.66% chord |
| 10, historical shear 0.15 | 0.03902 | −0.02001 | 0.63782 | 0.62275 | +1.51% chord |

Positive peak differences indicate weaker predicted suction. Case 6 maximum absolute local errors were 0.896 and 0.892 despite acceptable mean errors. Both shock positions miss the screen. The mean improvement of 0.00120 is below the registered 0.005 decision floor. Keep the current flux. Cases 9 and 10 clear the pressure and shock screens at the sampled conditions but have local errors as large as 0.283 and 0.328 respectively. They are historical controls with different operating settings. The Case 6 3% trip is a modeling assumption.

### Separate turbulence model sensitivity

Spalart–Allmaras on the standard flux reduced the Case 6 mean absolute Cp error to 0.04139. Upper peak error was +0.06222 and the shock was 3.63% of chord too far forward. Shock displacement between intermediate and final meshes was 1.47% of chord, outside the 1% sensitivity screen. The improvement in mean pressure error over the SST control was 0.00325, below the 0.005 floor. These results rule out a general switch on this evidence. The largest remaining practical uncertainty in Case 6 is where the pressure rises, even when both force convergence and average pressure look reasonable.

## Current water startup sensitivity

Same elapsed physical time (8.37204 × 10⁻⁶ in fixture units) and fixed CFL 0.30. Every cap reduced both mean and maximum accepted step from the previous setting. The corrected repeats reproduced all six histories byte for byte, including the original steps, retries and final loads. At the smallest cap, maximum physical vapor fraction was 0.00056186535 at 0.99 and 0.00056186539 at 0.90. Both differ materially from the original reference composition near 0.000119. Here the differences are relative to the smallest cap for the same setting.

| Proposal factor | Cap | Steps | Retries | ΔCL | ΔCD | Δ peak physical fraction | Δ integrated volume |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.99 | None | 240 | 110 | −6.18e−5 | +7.84e−7 | +3.69e−10 | +1.54e−12 |
| 0.99 | Half | 259 | 106 | +7.45e−5 | −1.00e−6 | +1.18e−11 | +6.37e−13 |
| 0.99 | Quarter | 332 | 77 | 0 | 0 | 0 | 0 |
| 0.90 | None | 211 | 19 | +5.66e−5 | −2.05e−6 | +4.03e−10 | −6.92e−13 |
| 0.90 | Half | 226 | 13 | −1.11e−4 | +1.51e−6 | −6.87e−11 | −4.74e−13 |
| 0.90 | Quarter | 303 | 6 | 0 | 0 | 0 | 0 |

The 0.90 setting reduced retries while the final quantities were insensitive at this startup duration. The largest phase closure error was below 1.0e−10. The exercise only covers the initial response, with high transient drag. Leave the default alone pending tests on developed flow. The wall-clock and GPU cost of the new observation are unmeasured.

## Panel solvers and comparison scope

The previous fidelity_2d measured-angle study supplies the JXfoil and XFOIL data, including its retrospective correction to the pressure split at the nose. On 15 selected NACA 0012 angles across three grit curves, mean absolute drag errors were 2.49% for incompressible JXfoil, 2.38% for incompressible XFOIL and 2.27% for XFOIL at Mach 0.15. Individual errors reached 6.10%. Use these figures for perspective on close design choices within the sampled regime. They do not predict errors for other shapes, surface finish, water, three-dimensional effects or conditions near stall.

## Delivered workflow and verification

Open [Solver evidence](http://127.0.0.1:8058/airfoil-lab#evidence) in the local Workbench. Select a comparison, pressure record and range. The numerical and physical checks are separate. New results add operating limits for JXfoil, XFOIL, low-speed CFD, compressible CFD and cavitation. A pressure mismatch, incomplete sampling, unverified geometry or uncertain operating point cannot establish a design envelope. The sharp section downloads as a DAT. Its import was verified against all 1,201 solver coordinates. Use a fresh Lab tab to pick up the new scripts. Existing studies and raw solver statuses were preserved.

FINAL_REVIEW.md accepted the comparison. The production Lab installation includes 17 files. Private measurements remain in the local engineering catalog. See installed.sha256, baseline.sha256, post.out, contrast.out and finalsvc.out. The final CSS change improved measured-marker contrast in dark mode. All four dashboard topics, the grit selector, pressure zoom, model and face changes were exercised in the browser.

The final run counts 589 Lab checks, 194 low-speed checks, 573 air checks, 49 water checks, 10 historical reconstruction checks, 9 physical volume checks, 28 package and transport checks and 46 installed Workbench checks. Total 1,498, excluding duplicate runs. These are software checks. Only the described experimental comparisons count as physical evidence.

The next physical priorities are a matched trip and mesh study at high lift, a developed-flow cavitation comparison using the current solver on the verified Caltech shape and channel, and a resolution study of the Case 6 shock. Use the same geometry and load when comparing design changes. The free-fluid volume sampler was exercised on CPU. Verification on a GPU remains open. No three-dimensional work, solver default changes or release certification were part of this study.
