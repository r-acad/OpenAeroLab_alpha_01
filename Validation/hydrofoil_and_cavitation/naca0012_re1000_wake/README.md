# NACA 0012 at Reynolds number 1000: the swinging laminar wake

**In one sentence:** mean lift and drag at 10 and 20 degrees and the frequency of the wake at 10 degrees agree with published computations; the swing of the lift at 10 degrees was still dying down when the run ended: 0.081, where others find 0.02 to 0.05.

## What is tested
At this low Reynolds number the flow stays laminar, and above 8 degrees the wake swings from side to side by itself. No turbulence model is involved. The test asks whether an unsteady flow, its forces and its frequency come out right.

## The reference
Published two-dimensional computations by other authors and programs ([sources](reference/SOURCES.md)). Most values are read from figures.

## Our calculation
| | |
|---|---|
| Solver | the older cavitation solver, which marches in time; version of 14 September 2026 |
| Fluid | liquid only, Mach 0.2 |
| Mesh | 384 x 96 cells between two frictionless walls 8 chords apart |
| Time | 10 degrees: 40 passages of the stream, mean over the last 10; 20 degrees: 20 passages, mean over the last 10 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift at 10 degrees | 0.420 | 0.422 | +0.00240 | 0.0400 | agrees |
| Lift at 20 degrees | 0.900 | 0.912 | +0.0120 | 0.0800 | agrees |
| Drag at 10 degrees | 0.165 | 0.169 | +0.00380 | 0.0200 | agrees |
| Drag at 20 degrees | 0.440 | 0.454 | +0.0140 | 0.0400 | agrees |
| Swings in the time of one chord, 10 degrees | 0.863 | 0.859 | -0.00430 | 0.0500 | agrees |
| Swing of the lift, 10 degrees (not settled) | 0.0450 | 0.0808 | +0.0358 | 0.0300 | **does not agree** |
| Swings in the time of one chord, 20 degrees (ours read to 0.1 only) | 0.530 | 0.500 | -0.0300 | for information |  |
| Swing of the lift, 20 degrees | 0.500 | 0.539 | +0.0390 | for information |  |
| Swings at 10 degrees before the run was continued | 0.863 | 1.29 | +0.426 | for information |  |
<!-- end of results -->

Limits: for lift and drag written before the runs; for frequency and swing at 10 degrees written before the run was continued from 20 to 40 passages.

![Frequency and swing](results/wake.png)

## What to keep in mind
- **10 degrees was not settled.** After 20 passages the wake had no clear frequency, and the start of the run still dominated. The run was continued. The frequency then agreed, but the swing of the lift was 0.08, where others find 0.02 to 0.05. It was still shrinking.
- At 20 degrees the natural swing is ten times stronger and settles within 8 passages. Our frequency there is known only to 0.1, so it is given for information.
- **The limits are wide**, because most references are read from figures: to about 0.02 in lift and 0.01 in drag. The common limits for a comparison of programs (1 % in lift, 2 % in drag) would be met by the lift at 10 degrees only.
- Our flow is slightly compressible and lies between walls. The published ones are incompressible and nearly unbounded. Both effects were estimated at 1 % or less before the runs.
- **The raw runs are deleted.** The numbers come from our notes of 14 September 2026. There is no mesh check.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables. The published values were not compared with their sources, and our numbers rest on the notes alone. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
With an NVIDIA card: [`setup/run.sh`](setup/run.sh), about 3 hours for 20 passages.
