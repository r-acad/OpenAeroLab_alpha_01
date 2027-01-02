# NACA 0012 with grit strips, Re 6 million, to the stall

**In one sentence:** up to 12 degrees the low-speed solver gives lift within 2 % and drag within about 5 % on average of three series of measurements; near the stall the answer hangs on the first few per cent of the chord: turbulent from the nose, the largest lift is 1 % too low but the drag too high; laminar up to the strips, as in the tunnel, the largest lift is 11 % too high.

## What is tested
The best-measured symmetric section. The layer is made turbulent by strips of grit at 5 % of the chord, so transition should not matter, and yet near the stall it does.

## The reference
NASA TM 4074 (Ladson, 1988): lift and drag from printed tables, with three sizes of grit, Mach 0.15. The three series show the scatter. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, no transition prediction |
| Turbulent from the nose | the app's setting for sections with strips: the turbulence model acts everywhere |
| Laminar up to the grit | the tunnel's case: the upper side turns turbulent where the layer would by itself (2.4 % of the chord at 8 degrees, 0.7 % from 18 degrees on, found with the panel method), at the latest at the grit; the lower side at the grit |
| Stream | Re 6.0 million |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells, sharp trailing edge, far boundary open |
| Runs | 0 to 8 degrees on 24 December, laminar nose on 28 December, the others on 30 and 31 December 2026; all settled except the corrected one at 19 degrees |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Turbulent from the nose: lift at the same angle, 2 to 12 degrees, attached flow | see figure | see figure | 1.41 % (mean of 5 points) | 5.00 % | agrees |
| Turbulent from the nose: lift at the same angle, worst up to the measured stall at 17.2 degrees | see figure | see figure | +3.37 % (largest of 10 points) | for information |  |
| Turbulent from the nose: largest lift | 1.62 | 1.61 | -1.08 % | 5.00 % | agrees |
| Turbulent from the nose: angle of the largest lift | 17.2 degrees | 18.0 degrees | +0.833 degrees | 1.50 degrees | agrees |
| Turbulent from the nose: drag at the same lift, 0 to 12 degrees, attached flow | see figure | see figure | 4.88 % (mean of 6 points) | 10.0 % | agrees |
| Turbulent from the nose: drag at the same lift, whole polar up to the largest lift | see figure | see figure | 13.5 % (mean of 12 points) | for information |  |
| Turbulent from the nose: drag at the same lift, worst point of the polar | see figure | see figure | +53.7 % (largest of 12 points) | for information |  |
| Laminar up to the grit: lift at the same angle, 2 to 12 degrees, attached flow | see figure | see figure | 2.00 % (mean of 3 points) | 5.00 % | agrees |
| Laminar up to the grit: lift at the same angle, worst up to the measured stall at 17.2 degrees | see figure | see figure | +5.83 % (largest of 7 points) | for information |  |
| Laminar up to the grit: largest lift | 1.62 | 1.81 | +11.4 % | 5.00 % | **does not agree** |
| Laminar up to the grit: angle of the largest lift | 17.2 degrees | 20.0 degrees | +2.83 degrees | 1.50 degrees | **does not agree** |
| Laminar up to the grit: drag at the same lift, 0 to 12 degrees, attached flow | see figure | see figure | 5.50 % (mean of 3 points) | 10.0 % | agrees |
| Laminar up to the grit: drag at the same lift, whole polar up to the largest lift | see figure | see figure | 10.9 % (mean of 6 of 10 points) | for information |  |
| Laminar up to the grit: drag at the same lift, worst point of the polar | see figure | see figure | -24.5 % (largest of 6 of 10 points) | for information |  |
| Laminar up to the grit, stall correction: lift at the same angle, 2 to 12 degrees, attached flow | see figure | see figure | 1.48 % (mean of 3 points) | for information |  |
| Laminar up to the grit, stall correction: lift at the same angle, worst up to the measured stall at 17.2 degrees | see figure | see figure | +3.70 % (largest of 7 points) | for information |  |
| Laminar up to the grit, stall correction: largest lift | 1.62 | 1.70 | +4.73 % | for information |  |
| Laminar up to the grit, stall correction: angle of the largest lift | 17.2 degrees | 18.0 degrees | +0.833 degrees | for information |  |
| Laminar up to the grit, stall correction: drag at the same lift, 0 to 12 degrees, attached flow | see figure | see figure | 4.96 % (mean of 3 points) | for information |  |
| Laminar up to the grit, stall correction: drag at the same lift, worst point of the polar | see figure | see figure | -23.9 % (largest of 6 of 8 points) | for information |  |
| Mesh check at 14 degrees, turbulent from the nose: lift on 127,232 cells against 73,728 | 1.43 | 1.42 | -0.901 % | for information |  |
| Mesh check at 14 degrees, turbulent from the nose: drag on 127,232 cells against 73,728 | 0.0183 | 0.0192 | +4.79 % | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)), set after the runs. Both ways of treating the nose are judged; the stall correction is an option and is shown for information.

![Lift and drag](results/polar.png)

![The flow at 16, 18 and 20 degrees with a laminar nose, without and with the correction](results/flow.png)

## What to keep in mind
- **The turbulent nose meets the largest lift partly for a wrong reason.** It adds drag and thickens the layer from the start: at the same lift the drag is 13 to 25 % too high at 15 degrees. The errors of an early turbulent start and of a late separation cancel in the lift.
- **With the tunnel's own transition the default stalls three degrees late** and 11 % too high, as on other sections. The drag is then 6 to 8 % too low at 10 degrees and up to 25 % too low near the top.
- After the stall the tunnel's lift drops at once to 1.00 to 1.19 at 18 degrees. Neither setting shows that: ours falls two to four degrees later. The corrected flow breaks down between 18 and 20 degrees.
- The grit itself adds some drag, which no calculation here contains.
- **Points without a partner.** The drag can only be compared where the tunnel has the same lift. Ours is higher than the last point of its drag curve (lift 1.63) at 17, 18, 19 and 20 degrees (laminar up to the grit); 17 and 18 degrees (the same with the correction), so the table counts these angles as missing.
- **Not settled:** 19 degrees (laminar up to the grit, with the correction). These angles stand in [the table of results](results/loads.csv) with empty values, and nothing is compared there.
- The lift is compared from 2 degrees on: at 0 degrees it is zero, and the tables of the three grits begin near 2.
- The report calls the tunnel's own turbulence unknown and probably raised. It also holds a series with grit wrapped round the nose, with about twice the drag at high lift; it is left out here because it is a rough nose, not a strip.
- Mesh: at 14 degrees on 127,232 cells the lift falls by 0.9 % and the drag rises by 4.8 %. A family of meshes is being computed.
- Three of these runs (0, 10 and 15 degrees, turbulent from the nose) were repeated on 1 January 2027 with the code of this repository: lift and drag are the same to every digit stored.
- Comparisons with other programs for the same section are [here](../naca0012_nasa_codes_sst/README.md).
- An independent reviewer read the runs with the laminar nose again and confirmed the largest lifts.
- **Why the correction is not the cure.** On the NACA 4412, where the layer itself was measured, it separates far too early, so where it gives the right largest lift it does so for a wrong reason ([there](../naca4412_re3m/README.md)).
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files.

## Repeat it
From the repository's folder, with an NVIDIA card (about a minute an angle, up to three near the stall):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/naca0012_re6m_tripped my_results
```

This gives the runs that are turbulent from the nose. **The runs with a laminar nose cannot be repeated with the app:** it takes either a predicted transition or a turbulent nose, not a given place. They were made with the solver's own driver, which has a setting for the two places.
