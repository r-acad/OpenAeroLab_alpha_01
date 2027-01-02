# Box with a sliding lid, Reynolds number 1000

**In one sentence:** on 257 cells a side the three largest speeds on the centre lines lie within 0.17 % of a published solution on 1024 x 1024 cells, and the distance shrinks with every finer mesh.

## What is tested
A lid slides over a closed box and drives an eddy in it. No part of this flow is given beforehand: walls, convection, friction and pressure have to work together. Many programs have been compared on it.

## The reference
Marchi, Suero and Araki, 2009: a solution of the same equations by another finite-volume program on a mesh four times finer, extrapolated ([sources](reference/SOURCES.md)). The corners, where the sliding lid meets the resting walls, are singular in every solution.

## Our calculation
| | |
|---|---|
| Equations | steady, laminar, incompressible; Reynolds number 1000 from the lid's speed and the side |
| Meshes | 65, 129, 257 square cells a side |
| Scheme | the solver's default: second-order upwind convection, pressure and velocity solved together |
| Runs | from rest until nothing changes, 1741, 1838, 1853 steps; all settled |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lowest u on the centre line | -0.389 of the lid's speed | -0.388 of the lid's speed | +0.135 % | 1.00 % | agrees |
| Highest v on the centre line | 0.377 of the lid's speed | 0.376 of the lid's speed | -0.149 % | 1.00 % | agrees |
| Lowest v on the centre line | -0.527 of the lid's speed | -0.526 of the lid's speed | +0.166 % | 1.00 % | agrees |
| Change from 129 to 257 cells a side, over the change before it: the largest of the three (must be below 1) | 0 | 0.264 | +0.264 | 0.999 | agrees |
| u on the vertical centre line, mean distance | see figure | see figure | 0.000319 (mean of 15 points) | for information |  |
| v on the horizontal centre line, mean distance | see figure | see figure | 0.000394 (mean of 15 points) | for information |  |
<!-- end of results -->

Limits: written before the runs of October 2026: 1 % for the three speeds, and a change that shrinks.

Today's values, October's, and the published ones:

| cells a side | lowest u, today | October | highest v, today | October | lowest v, today | October |
|---|---|---|---|---|---|---|
| 65 | -0.3809613 | -0.3809613 | 0.3685303 | 0.3685303 | -0.5119205 | -0.5119205 |
| 129 | -0.3865685 | -0.3865685 | 0.3747637 | 0.3747637 | -0.5236360 | -0.5236360 |
| 257 | -0.3880493 | -0.3880493 | 0.3763856 | 0.3763856 | -0.5261809 | -0.5261809 |
| Marchi et al. | -0.3885721 |  | 0.3769471 |  | -0.5270560 |  |
| Botella and Peyret | -0.3885698 |  | 0.3769447 |  | -0.5270771 |  |
| Ghia et al. | -0.38289 |  | 0.37095 |  | -0.51550 |  |

![Speeds on the two centre lines](results/centre_lines.png)

![The flow](results/flow.png)

## What to keep in mind
- The often used solution of Ghia, Ghia and Shin (1982) lies 1.5 to 2.2 % from the newer two. It is shown, but not used for the verdict.
- The numbers of the two other sources are second hand, as Marchi et al. print them.
- Laminar flow only; nothing is said about turbulence models.
- The plan, the limits and the runs of October were reviewed independently.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, traced a sample of our numbers to the raw files and read the set-up.

## Repeat it
65 and 129 cells a side take about ten minutes, 257 about an hour, from the repository's folder:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/cavity_re1000/setup/run.jl my_results 1000 65 129 257
```
