# Why the computed drag is below the tunnel's, and whether a run in real time helps at the stall (28 December 2026)

User, 28 Dec ~14:18: "The drag deficit must be the consequence of underestimating the momentum loss, revise the flow field and try to find the root cause. Would an unsteady or les simulation capture the stall region better?"

All figures are at the measured lift. Flow solver: `stall_test_set_20261227` (model `plain`, transition computed with N = 9). Panel method: JXfoil. Measured drag: `../stall_test_set_20261227/measured_drag.csv`.

## Read before the runs of this study (written 28 Dec, 14:35)
1. **The solver does not mislay momentum** (`momentum.jl`, `results/mom_*.txt`, eleven stored flows). Along the upper surface the momentum thickness grows as friction and pressure rise ask for, within 2.5 %; along the lower side within 5 % (S814: 9 %). The drag read in the wake 1 chord behind the tail is the drag summed over the wall, less 1.4 to 4.4 %.
2. **Given the same transition points and the same lift, solver and panel method agree** on drag within 1 to 4 % (S814, S805: 6 to 7 %), and on the momentum thickness up to 80 % of the chord within 2 to 6 %. The solver's friction on the upper side is 3 to 7 % the lower one.
3. **Where transition was measured, putting it there removes most of the deficit.** NLF(1)-0416, Re 4e6, lift 0.675 (`meas_trans.jl`): panel drag 11.0 % low with N = 9, 2.4 % low with transition midway between the last laminar and the first turbulent orifice (from +1.1 to -4.2 % at the two orifices).
4. **The transition number that matches the measured drag** (`which_n.jl`): median 4.1 in the Langley test of the NLF(1)-0416, 3 to 5 for the NACA 4412 up to a lift of 1.03, below 3 for the 63(3)-618 in Alber's tunnel. In the quiet tunnel at Delft (S814, S805) no lower number helps at small lift. On 26 Dec, N = 5 was read for Langley from measured transition points alone, not from drag.
5. **Near the stall transition is not enough.** NACA 4412 at lift 1.17 and 1.32: drag 15 and 22 % low even with N = 3.
6. **There the layer over the rear is too thin, measured directly.** NACA 4412, 13.87 degrees, Re 1.52e6, tripped, hot-wire profiles of Coles and Wadcock (`profiles.jl`): NASA's code with the same turbulence model has 14, 15 and 13 % less momentum thickness than measured at 84, 90 and 95 % of the chord, starting 7 % above it at 68 %.

## Runs (`chain_drag.sh`, then `chain_unsteady.sh`; solver mg1), expectation and rule written before them
- **R1** `cw_plain`, `cw_griffin`, `cw_m2900`: the flow of point 6 with our solver. Read: momentum thickness at the six stations against the measured one. *Expected:* plain like NASA's code, 10 to 17 % low at the last three stations; with the published correction the deficit there is at least halved or turns to an excess (its lift at this angle is 18 % low).
- **R2** `*_plain_n5`, `*_griffin_n5` (NLF(1)-0416, NACA 4412, 63(3)-618 at 4, 6, 8 degrees with N = 5). *Expected:* NLF drag error from about -13 to about -5 %; NACA 4412 from about -20 to about -8 % at 4 and 6 degrees; 63(3)-618 remains more than 10 % low at 6 degrees.
- **R3** `unsteady.jl`: the steady flow at 13 degrees is given 13.87 degrees and marched in real time for 20 chords (step 0.02; a second run with 0.01 for 10 chords), plain and corrected; plain from 16 to 17 degrees for 30 chords. *Expected:* where the steady run settles, the run in real time ends on the same lift within 0.5 %, so unsteady RANS does not cure the stall. *Rule:* if the lift at the end differs from the steady run by more than 1 % or keeps swinging by more than 1 %, that expectation is refuted.
- Second reading by the agent that read the drag (blind to computed values): tripped drag of the same sections and measured transition. Tripped polars leave only the turbulent part of the error.

## Reading 7: drag with transition fixed at the tunnel's strips (28 December, 15:13)
Panel method (`jx_trip.jl`, `results/trip_*.csv`) with transition at the strips, against the tripped polars of the second blind reading, at equal lift. The place of transition is out of the question here.
| section, Re | mean | how it goes with rising lift |
|---|---|---|
| NLF(1)-0416, 4.0e6, 3-mm strips at 0.075 | -5.2 % | within 2.4 % up to lift 0.99, then -6 to -8 % (1.11 to 1.53), -13, -14, -5 % at 1.61 to 1.75 |
| S805, 1.0e6, strips at 0.02/0.05 | -8.2 % | -3 to -8 % up to 0.74, -8 to -13 % above; the report calls the measured drag probably too high (grains taller than the layer) |
| S814, 1.5e6, strips at 0.02/0.10 | -13.9 % | -9 to -11 % up to 0.86, then -13 to -29 %; same warning |
| NACA 63(3)-618, 1.5e6, zig-zag tape at 0.05/0.10 | -19.9 % | -7 to -11 % up to 0.86, then -14 to -53 % |
| NACA 4412, 6.0e6, grains over the first 8 % | -31.9 % (transition at 0.08), -28.2 % (at 0.01) | -13 to -19 % at 0.38, growing to about -52 %; the grains themselves add drag and thicken the layer, so this is no clean test |
What it says: the cleanest case (NLF, small strips sized for the Reynolds number) has the turbulent drag right within 2.4 % while the pressure rise is mild, and 6 to 14 % low once it is steep. The others have the same trend on top of an offset that contains the strips' own drag, which the calculation leaves out. So with transition settled, what remains is the growing shortfall in momentum loss under a steep pressure rise: the second of the two causes given to the user on 28 December.

**28 December, 15:50, `cw_plain` did not settle (15:35) and does not count.** With the tunnel's trips (0.025, 0.103) the start from the coarser mesh, itself settled at lift 1.650, ran away on the Standard mesh (lift swinging between 0.6 and 2.0, drag to 0.3). On 27 December the same angle, turbulent from the nose, settled in a minute (1.648). Change before any further run of this kind: climb from 11 degrees one degree at a time (`cw_plain_up`, `cw_griffin_up`, `chain_drag2.sh` after the real-time runs; `cw_m2900` changed in place, not yet begun). `unsteady.jl`, not yet begun either, reaches its starting angle the same way from two degrees below, and stops if one of these steps does not settle. Expectations and rules stay as written.

## Reading 8, R1 for the published correction (28 December, 16:16): expectation REFUTED
`cw_griffin` settled (13.87 degrees, Re 1.52e6, trips 0.025/0.103): lift 1.3644, drag 0.05004; measured lift 1.67. `ours.jl`, `results/ours_cw_griffin.txt`, on the hot-wire lines:
| station | displacement x1e3: measured, NASA SST, ours corrected | momentum x1e3: measured, NASA SST, ours corrected | corrected against measured, momentum |
|---|---|---|---|
| 0.675 | 11.3, 11.2, 33.6 | 4.72, 5.04, 4.49 | -5 % |
| 0.731 | 15.6, 16.0, 46.3 | 5.96, 6.15, 4.84 | -19 % |
| 0.786 | 22.9, 23.1, 60.5 | 7.65, 7.20, 5.21 | -32 % |
| 0.842 | 33.5, 32.3, 76.0 | 9.15, 7.90, 5.64 | -38 % |
| 0.897 | 46.1, 43.7, 92.7 | 9.98, 8.45, 6.04 | -40 % |
| 0.953 | 59.3, 57.2, 109.9 | 10.29, 9.00, 6.06 | -41 % |
I expected the correction to at least halve the 13 to 15 % shortfall in momentum thickness. It makes it three times as large. The corrected layer already flows backwards at 0.675, where the measured one is still attached (first backward flow measured at 0.897), and is two to three times too thick. **So the correction lowers the largest lift by letting the flow leave early, not by restoring the missing momentum loss.** Where it hits the tunnel's largest lift it does so for another reason than the real flow's. This speaks against the default as well, beside the Fine mesh check.

## Reading 9: where the measured layer gets its extra momentum loss (`balance_cw.jl`, `results/balance_cw.txt`)
Between 0.675 and 0.953 the measured momentum thickness grows by 5.57e-3, NASA's by 3.96e-3. The simple balance (friction and pressure rise) asks 4.93 and 5.20e-3. Left over: +0.64 measured, -1.24 calculated; the calculation's own -1.24 is what the simple balance misses in so thick a layer (pressure changes across it). Against that the measured layer has 1.9e-3 more loss than friction and pressure rise explain, and gains it ahead of and around separation (0.73 to 0.84). There the turbulence's normal stresses are known to feed the momentum loss, and an eddy-viscosity model has none that count. By size (stress difference of 0.01 to 0.015 over a layer of 0.06, my estimate, no normal stresses in the file) they would give a third to a half of it; the rest could be flow that is not two-dimensional in the tunnel. A pointer, not a proof. It is what a calculation that resolves the eddies (the box) would bring and a changed constant in the model would not.

## Reading 10, R2: earlier transition, N = 5 instead of 9 (written 28 December, 18:17; `read_n5.jl`, `results/n5.txt`): expectation MET for the plain model
Drag against the measured drag at equal lift, 4, 6 and 8 degrees:
| section | model | N = 9 | N = 5 |
|---|---|---|---|
| NLF(1)-0416 | plain | -9.1, -13.5, -12.2 (mean -11.6 %) | +2.2, -4.0, -4.1 (mean -2.0 %) |
| NACA 4412 | plain | -20.9, -24.8, -27.8 (mean -24.5 %) | -6.6, -8.4, -23.1 (mean -12.7 %) |
| NACA 63(3)-618 | plain | -20.5, -22.2, -29.6 (mean -24.1 %) | -16.5, -10.9, +0.6 (mean -8.9 %) |
| NLF(1)-0416 | published correction | mean -9.9 % | mean +0.2 % |
| NACA 4412 | published correction | mean -18.5 % | mean -4.2 % |
| NACA 63(3)-618 | published correction | mean -14.6 % | -14.7, -7.8, +56.1 % |
So at moderate angles a good part of the missing drag is the transition point assumed for the tunnel, not the turbulence model: nearly all of it on the NLF(1)-0416, more than half on the 4412 at 4 and 6 degrees. What is left at 8 degrees on the 4412 (-23 %) is not transition. On the 63(3)-618 the drag at 8 degrees jumps with N = 5; with the correction it is 56 % too high (early separation), so that mean says nothing. N = 5 is a property of these tunnels (the measured drag chose it, `which_n.jl`), not a new default: the two quiet Delft cases want 9.

`cw_m2900` (hot-wire condition, climbing from 11 degrees) settled at all four angles: lift 1.411, 1.468, 1.483, 1.439 at 11, 12, 13, 13.87 degrees; measured 1.67 at 13.87. Climbing in steps of one degree works where the start from the coarser mesh ran away.

**The four runs in real time (R3) did not run:** `unsteady.jl` used a constant before it was set and all four stopped within seconds at 18:11 to 18:12, and the chain wrote "ended" all the same. Repaired (order of two lines, a dry run DRY=1 of the settings passes), queued again as `chain_unsteady2.sh`, which now writes "ended" only if all four finish with exit 0.

## Reading 11: the hot-wire condition again, climbing from 11 degrees (`cw_plain_up`, `cw_griffin_up`; written 28 December, 18:59)
Lift / drag at 11, 12, 13, 13.87 degrees. Plain: 1.484 / 0.0194, 1.550 / 0.0219, 1.551 / 0.0293, and **not settled at 13.87** from either start (from the coarser mesh it runs away to lift 1.94, drag 0.24; from 13 degrees it stands at 1.534 / 0.0396 after 300 s without settling). Published correction: 1.323 / 0.0262, 1.365 / 0.0315, 1.372 / 0.0402, 1.364 / 0.0500, all settled; the last equals the earlier run (Reading 8), so that reading does not depend on the start. Measured at 13.87: lift 1.67. So the comparison of the plain model's profiles with the hot wire (R1) has no settled state of ours at this angle; NASA's stands in for it.
The first real-time run (plain, 13 to 13.87 degrees) is under way and goes through a large swing (lift 2.26 at 4.9 chords, 0.79 at 6.9, 1.52 at 10.9); to be read when it ends, with the smaller step beside it.

## Reading 12, in part: runs in real time (written 28 December, 19:31)
All with the mesh, trips (0.025, 0.103) and model settings of the steady runs, step 0.02 chords, NACA 4412.
- **Control** (`chain_control.sh`): settled steady flow at 11 degrees, no change, 3 chords: lift 1.483848 to seven digits throughout. The march in time and the steady run have the same solution.
- **Correction (Griffin), 13 to 13.87 degrees at once:** the sudden turn throws off a large eddy (lift up to 2.26 at 5 chords, down to 0.76 at 7), then the flow settles: at 20 chords lift 1.377, drag 0.0515, against 1.366 and 0.0499 for the steady run (+0.8 %, +3.3 %, still drifting). R3's limit is 0.5 %: near, not met yet at 20 chords.
- **Plain model, the same:** the first swing is alike (2.34 at 4.7, 0.93 at 7.9), then lift climbs back through the steady value (1.506) without stopping, to a second swing of 2.27 at 15.1 chords, where the time allowed ran out (15.9 of 20 chords). Whether it goes on for ever is open.
A step of 0.87 degrees at once is a harsh disturbance; it says how the flow answers a large push, not whether the steady flow is stable. Added therefore (`chain_control2.sh`): both models from the settled flow AT 13.87 degrees with nothing changed, 20 chords; and the plain model's swing followed for 36 chords.

## Reading 12, continued (written 28 December, 20:15): is the settled steady flow at 13.87 degrees stable in real time?
`chain_control2.sh`, step 0.02 chords, started from the steady flow at 13.87 degrees, nothing changed, 20 chords:
| model | steady lift, drag | in real time |
|---|---|---|
| plain | 1.5065, 0.0404 | holds for 4 chords, then leaves it by itself: first swing to 2.32 at 9.5 to 10 chords, down to 0.88 at 12, back through 1.5 at 15.5, second swing 2.31 at 20. Mean of the last 10 chords: lift 1.52, drag 0.25 |
| Griffin's correction | 1.3637, 0.0501 | stays: 1.36370 to 1.36371 over the last 5 chords, drag 0.05012 |
So the plain model's steady answer at 13.87 degrees is one its own flow does not hold; with the correction the steady answer is stable, and after a sudden push of 0.87 degrees the flow comes back to within 1 %. The swings are those of a two-dimensional calculation: whole-span eddies as large as the chord, drag six times the steady value; a tunnel shows nothing of the kind at this angle. **In two dimensions the real-time march does not mend the plain model; it makes it worse.** Pending: half the step (dt 0.01), the long swing (36 chords).
`u_plain_17`: no reading. It stops in the preparation: the steady run at 14 degrees from a cold start did not settle (lift 1.628, drag 0.074 at the time limit), consistent with the plain model having no stable steady flow from about 14 degrees.

### Reading 12, third part (written 28 December, 21:12): the longer and the half-step run
- Plain model, sudden 13 to 13.87 degrees, step 0.02: reached 30.9 of the 36 chords asked for (stopped by its wall-clock cap; INCOMPLETE): it never settles; over the last 5 chords lift 0.713 to 2.343, mean drag 0.352.
- The same with half the step (0.01), 10 chords: over the last 5 chords lift 0.912 to 2.248, mean drag 0.259. So the swing is not made by the time step. Its size at equal times is to be compared from the two files (`results/unsteady/cw_plain_plain_13.00_13.87_dt0.01.csv` against `..dt0.02.csv`).
- What stands: with the plain model the steady flow at 13.87 degrees is unstable in time and the two-dimensional swing is far larger than anything measured; with Griffin's correction it is stable. Two-dimensional unsteady RANS does not mend the plain model.
- Compared at equal times: lift peak 2.22 (step 0.02) and 2.25 (0.01) at 4 to 5 chords, trough 0.84 and 0.98, lift at 10 chords 1.40 and 1.45; the drag peak 0.68 and 0.71. The same swing.
