# NACA 0012 against NASA's comparison programs, hydrofoil solver

**In one sentence:** without vapour the hydrofoil solver gives the lift and wall pressure of NASA's comparison case, and the drag at 0 degrees, within 1 %; at 10 degrees its drag is 4 % too high with the SST model and 6 % with SA.

## What is tested
Whether the equations of the flow without vapour are solved rightly. With Spalart and Allmaras' model all programs solve the same equations. With the SST model they use not quite the same form: ours is the one of 2003, NASA's results use the older one (SSTm). NASA writes that the forms give very close results for this section. So a difference is mainly one of numerics; how much the form of the SST model adds was not tested. This says nothing about how well the models describe a tunnel.

## The reference
NASA's Turbulence Modeling Resource publishes this case for checking programs. We compare forces with the mean of its programs (three with SST, seven with SA) and the wall pressure with one of them, CFL3D. The programs differ among themselves by up to 1 % in lift and 2 % in drag at these angles. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver, steady, no vapour, turbulence models SST and SA, turbulent everywhere |
| Stream | Re 6 million, 0 and 10 degrees |
| Mesh | 448 x 128 cells, 256 of them along the section, outer boundary 30 chords away with a vortex correction at 10 degrees |
| Runs | all settled to 2e-9 of the starting imbalance or better |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Drag, 0 degrees, SST | 0.00809 | 0.00805 | -0.466 % | 2.00 % | agrees |
| Lift, 10 degrees, SST | 1.08 | 1.08 | +0.156 % | 1.00 % | agrees |
| Drag, 10 degrees, SST | 0.0125 | 0.0130 | +3.97 % | 2.00 % | **does not agree** |
| Lift, 10 degrees, SA | 1.09 | 1.09 | -0.149 % | 1.00 % | agrees |
| Drag, 10 degrees, SA | 0.0124 | 0.0131 | +5.64 % | 2.00 % | **does not agree** |
| Wall pressure, 0 degrees, SST, upper side | see figure | see figure | 0.00105 (mean of 99 points) | 0.0200 | agrees |
| Wall pressure, 10 degrees, SST, upper side | see figure | see figure | 0.00353 (mean of 99 points) | 0.0200 | agrees |
| Wall pressure, 10 degrees, SST, lower side | see figure | see figure | 0.000435 (mean of 99 points) | 0.0200 | agrees |
| Wall pressure, 10 degrees, SA, upper side | see figure | see figure | 0.00257 (mean of 99 points) | 0.0200 | agrees |
| Lowest pressure coefficient, 10 degrees, SST (CFL3D) | -5.60 | -5.61 | -0.141 % | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)). Before the runs wider ones had been written: lift 3 %, drag 5 % at 0 and 6 % at 10 degrees. SST met them. SA missed the one for drag by 0.9 points against the single value then used (0.01221).

![Wall pressure](results/pressure.png)

## What to keep in mind
- **The drag at 10 degrees is the open point.** Both models give too much, by a similar amount, on a mesh with a quarter of NASA's cells. A coarse mesh usually does this, and our low-speed solver shows the same on its [coarser meshes](../../low_speed/naca0012_nasa_codes_sst/README.md). But no finer mesh was run here, so it is not proven.
- The stream is that of a slightly compressible liquid. Its Mach number in these runs was 0.18, where NASA's programs had 0.15. By the usual rule (Prandtl and Glauert) this raises lift and pressures by 0.5 %.
- SA was not run at 0 degrees. 15 degrees, which NASA also gives, was not run with either model.
- The wall friction along the section has not been compared.
- Runs of this section before 27 November 2026, in a tunnel-like mesh, were faulty and are void.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared the forces of the SST model with our transcription of NASA's values, not with NASA's page, and traced a sample of our numbers to the raw files. The rows of the SA model were not checked at the source. No correction was asked for.

## Repeat it
[`setup/run.sh`](setup/run.sh) holds the commands for the public solver; the coordinates lie beside it. Our runs were made before the solver was published. With the public version of 1 January 2027 we went on from the stored flows: lift and drag stay the same to the fifth digit ([table](results/public_version.csv)).
