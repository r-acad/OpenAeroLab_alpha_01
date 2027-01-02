# NACA 0012 at 0 degrees: the older cavitation solver against NASA's programs

**In one sentence:** the older solver gives the drag, the wall friction and the pressure of NASA's programs within 1.5 %, provided the cells at the wall are very thin; the run at 10 degrees was never finished.

## What is tested
The repository holds two cavitation solvers. This case is about the older one, which marches in time on the graphics card. It was used for the first cavitating flows ([its own pages](../naca66mod_9pc_older_solver/README.md)). Here it computes a flow without vapour that NASA has computed with three programs and the same turbulence model.

## The reference
NASA's Turbulence Modeling Resource, NACA 0012, SST model ([sources](reference/SOURCES.md)).

## Our calculation
| | |
|---|---|
| Solver | the older cavitation solver, versions of 1 and 9 October 2026; 32 bit |
| Fluid | liquid only, Mach 0.15; the pressure is kept far above the vapour pressure |
| Mesh | 384 x 128 cells; the flow is enclosed by two frictionless walls 20 chords apart |
| Cells at the wall | 2, 13.3 and 27.4 millionths of the chord |
| Run | 8 passages of the stream from a potential flow; forces are the mean of the last one, which differs from the one before by 0.02 % at most |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Drag at 0 degrees | 0.00809 | 0.00798 | -1.32 % | 2.00 % | agrees |
| Wall friction, 0.05 to 0.95 chord | see figure | see figure | 1.42 % (mean of 19 points) | 3.00 % | agrees |
| Pressure coefficient, 0.01 to 0.99 chord | see figure | see figure | 0.00170 (mean of 110 of 114 points) | 0.0200 | agrees |
| Drag, 0 and 10 degrees together (10 not finished) | 0.00809 | 0.00798 | 1.32 % (mean of 1 of 2 points) | for information |  |
| Drag, wall cells 6.6 times thicker | 0.00809 | 0.00762 | -5.71 % | for information |  |
| Drag, wall cells 13.7 times thicker | 0.00809 | 0.00784 | -3.03 % | for information |  |
| Wall friction, wall cells 6.6 times thicker | see figure | see figure | 5.70 % (mean of 19 points) | for information |  |
<!-- end of results -->

Limits: 2 % in drag was written before the run. Friction and pressure use the common limits for a comparison of programs.

![Wall friction and pressure](results/wall.png)

## What to keep in mind
- **Thin cells at the wall matter.** With cells 6.6 times thicker the solver loses 4.4 % of the drag, with 13.7 times only 1.7 %: the error does not fall evenly. Both losses were predicted from a one-dimensional calculation before the runs (4.7 and 1.7 %). The water-tunnel runs of September had the middle thickness.
- **10 degrees is missing.** The run of 1 October was stopped, because the solver refused one time step after the other at the trailing edge. So nothing is shown here about lift.
- Only the cells at the wall were varied, not the number of cells along the section.
- The raw runs are deleted. The values for each cell of the wall survive and are used here.
- The newer hydrofoil solver has [its own comparison with the same programs](../naca0012_nasa_codes/README.md), with lift at 10 degrees.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and compared NASA's values with our transcription. The raw runs are deleted. No correction was asked for. Two earlier reviews had checked the numbers and the reading of 9 October.

## Repeat it
With an NVIDIA card: [`setup/run.sh`](setup/run.sh), about 80 minutes.
