# Transonic solver: uniform stream, linear and smooth fields, source terms

**In one sentence:** the transonic solver keeps a uniform stream uniform to rounding, carries smooth fields to the cell faces with second order on distorted meshes, and has the source terms of the published turbulence model; a single number, an error of 2e-12 where 1e-12 was asked, misses its limit.

## What is tested
Four properties that a correct program must have whatever the flow:

1. A uniform stream stays uniform on a curved, stretched mesh.
2. A field that changes linearly in space is carried from the cell centres to the cell faces without error, on a distorted mesh.
3. For a smooth field the error of this step falls with the square of the cell size.
4. The source terms of the Spalart-Allmaras turbulence model are those of the published formulas.

## The reference
Exact answers, and the formulas on NASA's turbulence site ([sources](reference/SOURCES.md)).

## Our calculation
| | |
|---|---|
| Uniform stream | mesh of 512 x 64 cells around the RAE 2822 as the implicit method uses it; Mach 0.15 and 0.73; 0, 4 and 12 degrees; double and single precision; no friction; Airfoil Lab's face flux |
| Known fields | a stretched and sheared rectangle of 20 x 16 up to 320 x 256 cells, two rows of cells at the edge left out |
| Source terms | a settled flow about a NACA 0012 on 1,440 cells, Mach 0.3, and Mach 0.75 with the compressibility term |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Uniform stream on a curved mesh, double precision: largest imbalance of a cell | 0 | 1.49e-15 | +1.49e-15 | 1.00e-12 | agrees |
| The same in single precision | 0 | 7.96e-07 | +7.96e-07 | 1.50e-05 | agrees |
| Linear field carried to the cell faces of a distorted mesh, no limiter: largest error, density and temperature | 0 | 6.66e-16 | +6.66e-16 | 1.00e-12 | agrees |
| The same, largest error of the velocities | 0 | 2.25e-12 | +2.25e-12 | 1.00e-12 | **does not agree** |
| Smooth field, no limiter: order of accuracy at the faces, density, two finest meshes | 2.00 | 2.00 | -0.00130 | 0.200 | agrees |
| Smooth field, no limiter: order of accuracy at the faces, velocity along x, two finest meshes | 2.00 | 1.99 | -0.00610 | 0.200 | agrees |
| Smooth field, no limiter: order of accuracy at the faces, velocity along y, two finest meshes | 2.00 | 1.98 | -0.0247 | 0.200 | agrees |
| Smooth field, no limiter: order of accuracy at the faces, temperature, two finest meshes | 2.00 | 1.96 | -0.0375 | 0.200 | agrees |
| Source terms of the Spalart-Allmaras model against the published formulas | 0 | 3.91e-15 | +3.91e-15 | 1.00e-10 | agrees |
| The same with the compressibility term, Mach 0.75 | 0 | 2.54e-15 | +2.54e-15 | 1.00e-10 | agrees |
| With the limiter for transonic flow: largest error of the linear field | 0 | 8.27e-07 | +8.27e-07 | for information |  |
| With the limiter for transonic flow: lowest order of the smooth field, two finest meshes | 2.00 | 1.96 | -0.0375 | for information |  |
<!-- end of results -->

Limits: written before the runs.

![Error against the number of cells](results/order.png)

## What to keep in mind
- **The one miss is small and has a known cause.** "No limiter" is in this solver a limiter with a very large smoothing constant. Where a velocity passes through zero it still takes about 2e-12 away. That is far below the other errors of the scheme.
- With the limiter for transonic flow the linear field is off by up to 8e-7, because a limiter must act where a field changes fast. The order of the smooth field stays the same.
- This is the second run. The test program of the first had a fault: it measured with an older limiter still switched on, which showed as errors of 2e-5 in the linear field. Uniform stream and source terms were the same in both runs. The limits were not changed.
- The third check covers the step from the cells to the faces only, not the order of a whole solution. That needs an exact solution of all equations, which is not in this folder yet for this solver.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, read the set-up and repeated the calculation with the same result. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
About three minutes with two processor threads, from the repository's folder:

```
julia --startup-file=no --threads=2 --project=src Validation/code_verification/transonic_free_stream_and_source_terms/setup/run.jl my_results
```
