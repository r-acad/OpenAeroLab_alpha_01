# Decay of a shear wave: is the viscosity the one asked for?

**In one sentence:** the processor octree solver lets a shear wave decay with the viscosity it was given, within 0.1 % at 64 cells a wave and 0.3 % at 32 (64-bit numbers, stabiliser off).

## What is tested
In a lattice-Boltzmann solver the viscosity is not a term of its own; it comes out of the collision of the particles. If it is wrong, every drag and every boundary layer is wrong. The decay of a simple wave shows it directly.

## The reference
The exact decay. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | processor octree solver, 19 directions, recursive regularised collision, one cell size, no eddy model, stabiliser off |
| Stream | none; a wave of the speed across its direction |
| Cells | 32 and 64 a wave |
| Runs | relaxation times 0.52 and 0.505 (the second is close to the lower end, 0.5), 32-bit and 64-bit numbers; 3 minutes on two processor threads |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Viscosity, 64 cells a wave, 64-bit numbers | see figure | see figure | +0.0790 % (largest of 2 points) | 0.500 % | agrees |
| Viscosity, 64 cells a wave, 32-bit numbers | see figure | see figure | +0.0550 % (largest of 2 points) | 1.00 % | agrees |
| Viscosity, 32 cells a wave, 64-bit numbers | see figure | see figure | +0.315 % (largest of 2 points) | for information |  |
| Viscosity, 16 cells a wave, relaxation time 0.53 | 0 % | 1.14 % | +1.14 % (largest of 1 points) | for information |  |
<!-- end of results -->

Limits: written on 3 November 2026 before the first run.

![Decay and error](results/shear_wave.png)

## What to keep in mind
- **The stabiliser is off here. In the solver's default it is on** (0.98) and adds 0.06 to 1.0 % of viscosity on these meshes, most at relaxation time 0.505 with 32 cells; at stronger settings much more. That is a case of its own, [the cost of the stabiliser](../octree_stabiliser_damping/README.md).
- In 32-bit numbers the result moves by about 0.3 % with the details of the start: an earlier version gave 0.31 % where this one gives 0.002 %. Differences below that mean nothing.
- The error falls with the square of the cell size. At 8 cells a wave one must expect about 5 %.
- One cell size only. With a change of cell size across the wave see [the change of cell size](../octree_level_interface/README.md).
- **Review:** on 2 January 2027 an independent reviewer traced the numbers of this page to their source. After it the cost of the stabiliser was corrected, which had been given for another relaxation time, and the claim for 32-bit numbers was widened. The changes have not been reviewed again.

## Repeat it
See [how to run](setup/how_to_run.md): one command, 3 minutes on a processor.
