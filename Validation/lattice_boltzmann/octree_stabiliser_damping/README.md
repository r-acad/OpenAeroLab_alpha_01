# What the collision's stabiliser costs

**In one sentence:** the processor octree solver's stabiliser is cheap while the fluid is thick (1.7 % too much viscosity at 16 cells a wave), but in thin fluid the default setting adds 5 to 23 % and the strong setting makes the viscosity more than three times too large, so short waves are damped far more than they should be.

## What is tested
Lattice-Boltzmann solvers become unstable when the viscosity, counted in cells and steps, is very small. This solver therefore mixes the stress of its collision with a stress taken from the differences of the speed between neighbour cells. The mix is a number between 1 (off) and 0.5; the default is 0.98. The price is extra viscosity. This case measures the price with the simplest flow there is, a shear wave that should decay at a known rate.

## The reference
The exact decay. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | processor octree solver, 19 directions, recursive regularised collision, one cell size, no eddy model, 64-bit numbers |
| Viscosity asked for | 0.01, 0.00167 and 0.0003 cells squared a step |
| Cells | 16, 32 and 64 a wave |
| Stabiliser | off, **0.98 (the solver's default)**, 0.8 |
| Runs | 18 runs, a quarter of an hour together on four processor threads |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| **Default 0.98**, viscosity 0.01, 16 to 64 cells a wave | see figure | see figure | +1.73 % (largest of 3 points) | 3.00 % | agrees |
| Default, viscosity 0.00167, 32 cells | 0 % | 1.28 % | +1.28 % (largest of 1 points) | 3.00 % | agrees |
| Default, viscosity 0.00167, 16 cells | 0 % | 5.10 % | +5.10 % (largest of 1 points) | 3.00 % | **does not agree** |
| Default, viscosity 0.0003, 16 cells | 0 % | 22.9 % | +22.9 % (largest of 1 points) | 3.00 % | **does not agree** |
| Stabiliser off, all runs | see figure | see figure | +1.29 % (largest of 6 points) | 3.00 % | agrees |
| Strong setting 0.8, viscosity 0.01, 16 cells | 0 % | 7.60 % | +7.60 % (largest of 1 points) | 3.00 % | **does not agree** |
| Strong setting 0.8, viscosity 0.0003, 16 cells | 0 % | 237 % | +237 % (largest of 1 points) | 3.00 % | **does not agree** |
<!-- end of results -->

Limits: 3 %, the limit set on 11 November 2026 for the first measurement at viscosity 0.01, and written again before the runs with the smaller viscosities.

![Decay and error](results/stabiliser.png)

## What to keep in mind
- **The smaller the viscosity, the larger the relative error.** The added viscosity at 16 cells a wave is about 0.00006 cells squared a step with the default and ten times that with 0.8, whatever viscosity is asked for. Real flows at high Reynolds number have far smaller viscosities than the 0.0003 of this test; there the stabiliser and the eddy model, not the fluid, decide how fast short waves die.
- It falls with the square of the cell size: at 32 cells a wave a quarter, at 64 a sixteenth. So in thin fluid longer waves suffer too: at viscosity 0.0003 a wave of 32 cells must be expected to decay 5.7 % too fast with the default, also beyond our limit. That case was not run; the figure follows from this rule, and the reviewer's theory of the scheme gives the same.
- With the stabiliser off the error is 1.3 % at 16 cells at every viscosity. Off is also less stable; this case says nothing about which setting a hard flow needs.
- The other exact tests of this solver ([shear wave](../octree_shear_wave/README.md), [Taylor-Green vortices](../octree_taylor_green/README.md)) switch the stabiliser off. Their small errors are not those of the default setting.
- **Review:** on 2 January 2027 an independent reviewer traced the numbers of this page to their source. They worked out all 18 viscosities from the theory of the scheme and found the same to 0.0000005. After it the sentence on waves of 32 cells was added. The change has not been reviewed again.

## Repeat it
See [how to run](setup/how_to_run.md): one command, a quarter of an hour on a processor.
