# Exact matrix of the transonic solver against differences of its equations

**In one sentence:** the matrix of derivatives with which the transonic design programs work agrees with differences of the flow equations to 5 parts in a hundred million or better, for every one of the equations by itself. One in a million was asked.

## What is tested
The design programs of `solvers/transonic` get the slope of lift and drag with respect to the shape from the matrix of all derivatives of the flow equations. If that matrix is wrong, so are the slopes. Here it is multiplied with random vectors, and the same products are formed by moving the whole flow a little along each vector, forwards and backwards, and taking the difference of the equations.

## The reference
The solver's own flow equations ([sources](reference/SOURCES.md)).

## Our calculation
| | |
|---|---|
| Flow | NACA 0012, Mach 0.7, 2 degrees, Re 6 million, turbulent from the nose, SST model, Airfoil Lab's face flux |
| Mesh | 12,288 cells, 73,729 unknowns (six in each cell and the vortex of the outer boundary), 3.5 million entries |
| Settings | with the limiter that the solver uses for transonic flow, and without limiter as for low speed |
| Vectors | three random ones, eight lengths of the move from 1e-3 to 1e-10; the smallest difference of each vector counts |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Matrix times a random vector against the difference of the equations, each of the six flow equations by itself, with the limiter, worst equation and vector | 0 | 4.58e-08 | +4.58e-08 | 1.00e-06 | agrees |
| The same for the equation of the outer boundary's vortex, with the limiter, worst vector | 0 | 7.15e-12 | +7.15e-12 | 1.00e-06 | agrees |
| The same for all equations together, which is the figure of the omega equation, with the limiter, worst vector | 0 | 3.31e-09 | +3.31e-09 | for information |  |
| Largest entry outside the pattern in which the matrix is stored, with the limiter | 0 | 0 | 0 | 0 | agrees |
| Change of the matrix when a wider pattern is used, with the limiter | 0 | 0 | 0 | for information |  |
| Matrix times a random vector against the difference of the equations, each of the six flow equations by itself, without limiter, worst equation and vector | 0 | 4.36e-08 | +4.36e-08 | 1.00e-06 | agrees |
| The same for the equation of the outer boundary's vortex, without limiter, worst vector | 0 | 4.98e-12 | +4.98e-12 | 1.00e-06 | agrees |
| The same for all equations together, which is the figure of the omega equation, without limiter, worst vector | 0 | 3.44e-09 | +3.44e-09 | for information |  |
| Largest entry outside the pattern in which the matrix is stored, without limiter | 0 | 0 | 0 | 0 | agrees |
| Change of the matrix when a wider pattern is used, without limiter | 0 | 0 | 0 | for information |  |
<!-- end of results -->

Limits: written before the run: 1e-6 for each vector, all equations together, and nothing outside the stored pattern. The 1e-6 was put on the single equations on 2 January 2027, after the run, and the figure for all together is now information only. The reason: that figure is the one of the omega equation alone, whose numbers are about a hundred million times larger than those of the others. A reviewer made every entry of the mass equation 1 % too large; the figure for all stayed at 3.4e-9, the one for the single equations rose to 1e-2 ([all faults tried](results/faults.csv)).

![Difference against the size of the move](results/difference.png)

The picture shows all equations together.

## What to keep in mind
- For moves of 1e-5 and more the difference is much larger, 3e-6 to 1e-2. Some cells then cross a switch of the turbulence model (a minimum or maximum of two terms), where no single slope exists. At 1e-6 hardly any is crossed. Below 1e-7 rounding takes over.
- The matrix has one more row than the six flow equations: the equation of the vortex that the outer boundary carries. It was added to the table on 2 January 2027, from the same stored flows and vectors. At the move of 1e-7, where the other equations are read, its difference is 1.3e-7 at most.
- One flow, one small mesh, attached, with a small supersonic pocket near the nose. The check is about the program, so the mesh does not matter; a flow with separation would put more cells on the switches of the turbulence model.
- This says that the matrix belongs to the equations. Whether the slopes that the design programs compute with it come true in new runs is not tested here.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and read the set-up. On 2 January 2027 a second one repeated the check with a vector of their own and put faults into the matrix. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
About five minutes with two processor threads, from the repository's folder:

```
julia --startup-file=no --threads=2 --project=src Validation/code_verification/transonic_exact_matrix/setup/run.jl my_results sst venkat_chord
```
With `unlimited` as the last word it runs without limiter.
