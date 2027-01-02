# NACA 66(MOD) 9 % in a water tunnel, without vapour

**In one sentence:** the computed wall pressure agrees with the tunnel, but the lift is 5.5 % too high and the drag 28 % too low; the grains on the nose of the tunnel's model, which our solvers leave out, are enough for between half and all of the missing drag up to 4 degrees.

## What is tested
The flow before any vapour appears, on the section that we also use [with a vapour sheet](../naca66mod_9pc_sheet/README.md). Two results are checked: the pressure, which decides when vapour forms, and the forces.

## The reference
Tests of 1987 in the High Speed Water Tunnel of the California Institute of Technology, on a 6-inch model: pressures at thirteen taps, lift and drag, with a roughened and with a smooth nose. We compare with the rough one, because our flow is turbulent from the nose. An earlier test of the same model in the same tunnel, printed in 1982, shows how well such a test repeats. Every run without vapour of both tests is in [one table](reference/loads_other_angles.csv). See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver, steady, turbulence models SST (the standard) and SA |
| Stream | 4 degrees, Re 2.05 million, cavitation number 8, which makes vapour impossible |
| Mesh | 384 x 64 cells between two smooth walls 5 chords apart, inlet 5 chords ahead; for the mesh check 70 to 85 cells across, the first one 16 times thinner |
| Runs | all settled to 2e-9 of the starting imbalance or better |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Pressure coefficient, upper side, rough nose | see figure | see figure | 0.0402 (mean of 12 points) | 0.0500 | agrees |
| Lift, rough nose | 0.633 | 0.668 | +5.47 % | 5.00 % | **does not agree** |
| Drag, rough nose | 0.0147 | 0.0105 | -28.3 % | 10.0 % | **does not agree** |
| Cavitation number at first vapour | 1.71 | 2.12 | +24.3 % | for information |  |
| Pressure coefficient, upper side, worst tap (the first, at 0.03 of the chord) | see figure | see figure | -0.0991 (largest of 12 points) | for information |  |
| Pressure coefficient, upper side, smooth nose | see figure | see figure | 0.0557 (mean of 12 points) | for information |  |
| Pressure coefficient, upper side, rough nose, second run (135, called free of vapour) | see figure | see figure | 0.0479 (mean of 12 points) | for information |  |
| Lift, smooth nose | 0.597 | 0.668 | +11.8 % | for information |  |
| Drag, smooth nose | 0.0132 | 0.0105 | -20.2 % | for information |  |
| Lift with the SA model, finest wall cells, rough nose | 0.633 | 0.686 | +8.39 % | for information |  |
| Drag with the SA model, finest wall cells, rough nose | 0.0147 | 0.0108 | -26.8 % | for information |  |
| Pressure coefficient in less compressible water, upper side, rough nose | see figure | see figure | 0.0257 (mean of 12 points) | for information |  |
| The same against the second run (135) | see figure | see figure | 0.0314 (mean of 12 points) | for information |  |
| Lift in less compressible water, 4 degrees, rough nose | 0.633 | 0.649 | +2.53 % | for information |  |
| Drag in less compressible water, 4 degrees, rough nose | 0.0147 | 0.0104 | -29.0 % | for information |  |
| Lift in less compressible water, 2 degrees, rough nose | 0.419 | 0.442 | +5.43 % | for information |  |
| Drag in less compressible water, 2 degrees, rough nose | 0.0132 | 0.00968 | -26.6 % | for information |  |
| The same against the second run at 2 degrees (149, first vapour) | 0.0114 | 0.00968 | -15.0 % | for information |  |
| Lift in less compressible water, 6 degrees, rough nose | 0.786 | 0.842 | +7.12 % | for information |  |
| Drag in less compressible water, 6 degrees, rough nose | 0.0217 | 0.0122 | -43.9 % | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)). Before the run a lift of 0.59 to 0.65 had been written down; that is missed as well.

![Pressure and forces](results/pressure.png)

## What to keep in mind
- **Drag: the roughness that our solvers leave out is enough for between half and all of the gap up to 4 degrees.** We make the flow turbulent from the nose, but no solver of this project knows the drag of the grains themselves. A wind tunnel measured a [near twin of this section](../../panel_method/naca66209_langley_panel/README.md) with grains on the nose. The table sets its result, at the same lift, beside what we miss, in two ways:

| Angle, run | Water tunnel | Ours | Gap | 1. Drag added by the grains in the wind tunnel, nothing scaled | Share of the gap | 2. The wind tunnel's rough curve, brought to this Reynolds number | Share of the gap |
|---|---|---|---|---|---|---|---|
| 2 degrees, run 155 | 0.0132 | 0.0097 | 0.0035 | 0.0017 | 48 % | 0.0114 to 0.0129 | 50 to 92 % |
| 2 degrees, run 149 (first vapour) | 0.0114 | 0.0097 | 0.0017 | 0.0017 | 96 % | 0.0114 to 0.0128 | 98 to 182 % |
| **4 degrees, run 128 (first vapour)** | 0.0147 | 0.0105 | 0.0042 | 0.0036 | 86 % | 0.0139 to 0.0153 | 82 to 115 % |
| 6 degrees, run 120 (first vapour) | 0.0217 | 0.0122 | 0.0095 | 0.0053 | 55 % | 0.0165 to 0.0182 | 46 to 63 % |

  - The first way takes the wind tunnel's rough curve at Re 6 million minus our panel method for a smooth wall that is turbulent from the nose. The second lets the whole curve grow with a falling Reynolds number, with the powers 1/9 to 1/5 that are usual for friction. That scaling is ours; the drag of grains may not follow it. At 6 degrees the curve ends below our lift, so its last point is used. Our values at 2 and 6 degrees are those in less compressible water. Formulas: [`setup/roughness.jl`](setup/roughness.jl); all runs: [table](results/roughness.csv).
  - "Enough" does not mean "proven". The grains differ: 0.00046 of the chord over the first 8 % of the surface in the wind tunnel, 0.00067 over 1.5 % in the water tunnel of 1982; of those of 1987 our notes hold no description. The sections differ in camber and mean line.
  - **Open: 6 degrees and the smooth nose.** At 3 and 4 degrees the smooth model has 41 to 92 % more drag in this tunnel than the smooth twin in the wind tunnel, one run at low speed excepted (5 %). The reason is not known. Candidates are a small separation at the nose, the gaps at the model's ends and the layers on the side walls, which stand one chord apart. Near the stall part of it may be ours: [there](../../low_speed/naca4412_re3m/README.md) our other solver keeps the flow attached too long.
- **The gap depends on the run.** At 2 degrees it is 27 % against run 155, but 15 % against run 149. At 3 degrees, which we have not computed, runs 144 and 143 read 0.0135 and 0.0095; for a smooth turbulent wall our [panel method](results/panel_turbulent_wall.csv) gives 0.0107 and 0.0095 at the same two speeds. Run 143 is probably the odd one: the test of 1982 gives 0.0143 there, and the report warns that at high loads the mounting plate could touch the wall, which made the drag read too low. With a smooth nose at 0 to 2 degrees it is the other way round: most runs lie below a turbulent wall, because part of the real flow is laminar.
- **The tunnel repeats itself only roughly.** Same model, 1982 and 1987: at 3 degrees with a rough nose the lift is 0.496 against 0.524 and 0.531, at 4 degrees with a smooth one 0.614 to 0.621 against 0.597; the drag there 0.0148 to 0.0159 against 0.0132. So lift is known to about 7 %, drag to 6 to 20 %, at some points worse. Our error in lift at 4 degrees is no larger than that. In 1982 the grains lowered the lift by 0.02 to 0.04; in 1987 the rough model has more lift than the smooth one (0.633 and 0.597 at 4 degrees).
- An older solver of this project, written separately, gave the same low drag, so a slip in one program is unlikely.
- **Lift.** The water of the calculation is a stand-in that can be compressed a little: the stream runs at 0.25 of its speed of sound. At 0.05 the lift at 4 degrees is 2.5 % above the tunnel instead of 5.5 %, the drag stays ([table](results/less_compressible.csv)). At 2 and 6 degrees the lift is then still 5 and 7 % too high. The limits above are judged with the run made first. The cause of the rest is not known. The trailing edge is none: it was 0.6 % of the chord thick and is sharp in our calculation, but with the true edge our [older solver](../naca66mod_9pc_older_solver/README.md) and the [panel method](results/panel_turbulent_wall.csv) give more lift, not less.
- **First vapour** comes too early: the suction peak at the very nose, ahead of the first tap, gives an inception number 24 % above the tunnel's. The same happens on the [NACA 0015](../naca0015_inception/README.md).
- The pattern of the pressure: too much suction over the front half (by 0.10 at the first tap), too much pressure behind 0.8 of the chord (by 0.03 to 0.07). In less compressible water the front half comes right: between 0.11 and 0.56 of the chord the curve lies within 0.01 of the taps of run 128 and within 0.025 of those of run 135. The excess behind 0.8 stays (0.04 to 0.07). Too much pressure there goes with too little drag.
- **Run 128 is judged because its drag is corrected.** It is the run at first vapour. Run 135, the same nose and angle, is the only one of 1987 that the report calls free of vapour at 4 degrees, but its drag lacks the correction for the mounting plate. Against its taps our distance is 0.048 instead of 0.040: still within the limit. The tunnel has one tap on the lower side, at 0.09 of the chord; ours is 0.05 to 0.07 too high there. It is not in the mean.
- The first cell at the wall is coarse in the standard mesh (4 to 5 wall units). Cells up to 16 times thinner change the lift by less than 1 % with SST and 2 % with SA. The mesh along the wall was not refined.
- **One setting of the turbulence model shifts the lift.** The other tunnel cases here switch on a guard that keeps the turbulence of the free stream from dying out (`sst_guard=2`); this one does not. With the guard the lift is 0.659, which is 1.3 % lower and would be inside the limit (4.1 % too high). The drag hardly changes ([table](results/guard.csv)).
- The turbulence in the tunnel's stream, and where the tunnel took its reference pressure, are not given in the report.
- Runs of ours of 22 to 27 November 2026 under the name of this tunnel used a 12 % thick section by mistake. They are void.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, worked out the pressure distances and the drag against the wind tunnel again with programs of their own, and traced a sample of our numbers to the raw files. The tunnel's numbers were compared with our transcription of the reports, not with the reports. The corrections asked for were made the same day and have not been reviewed again. The forces and the mesh check had been recomputed by another reviewer on 11 December 2026.

## Repeat it
[`setup/run.sh`](setup/run.sh) computes the flow with the SST model from nothing with the public solver; the coordinates lie beside it. Run exactly as written on 1 January 2027, it gave the stored lift and drag to the last printed digit, in 28 minutes on four threads of a busy machine. Our own runs were made before the solver was published. Continued with the public version, they keep their lift and drag as well ([table](results/public_version.csv)).

**Keep the key `kwlag=2`.** It holds the turbulence back in each step until the flow is near its answer, and does not change the answer. Without it none of our six tries from nothing settled.

The table of the grains' drag: `julia --startup-file=no Validation/hydrofoil_and_cavitation/naca66mod_9pc_wetted/setup/roughness.jl`, one second, from the tables of this folder.

For the less compressible water add `mach=0.05` to the line that sets `W`, and change the angle in the line `for a in 4`; at 2 degrees also `re=1.5e6`.
