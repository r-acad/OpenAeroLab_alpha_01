# Patches of finer cells in the turbulence box

**In one sentence:** a uniform stream, a shear wave and a vortex cross the edge of a patch of finer cells almost without a trace, and the vortex comes out a third better than on coarse cells alone; these are smooth flows in thick fluid, and a patch that passed them once failed in a turbulent flow.

## What is tested
The turbulence box uses cubes of one size. Where finer cells are needed, a patch of cells half as large is laid in, which takes two steps for each one of the box. Density, speed and stress must pass in both directions without reflection or loss.

## The reference
Exact solutions, and the same flow on fine cells everywhere. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | turbulence box, 19 directions, no eddy model, no damping |
| Flows | uniform oblique stream, shear wave across the patch's top, vortex carried through the patch, stream at the edge of a patch in a patch |
| Cells | boxes of 32 to 96 cells in length; the vortex has a radius of 6 coarse or 12 fine cells |
| Runs | some minutes together on four processor threads |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Uniform oblique stream through a patch, 200 steps, largest error of the speed | 0 cells a step | 1.20e-15 cells a step | +1.20e-15 cells a step | 1.00e-12 cells a step | agrees |
| Shear wave across the patch's top, height after its decay | 0 % | -0.169 % | -0.169 % | 0.500 % | agrees |
| Shear wave, largest error of the profile, share of the height | 0 % | 0.300 % | +0.300 % | 0.500 % | agrees |
| Vortex carried through the patch: error over that of coarse cells alone | 0 | 0.686 | +0.686 | 1.00 | agrees |
| The same run, change of the mass, share | 0 | -3.60e-06 | -3.60e-06 | 1.00e-05 | agrees |
| Patch that begins at another patch's edge, error of the stream there after one step | 0 % | 0.220 % | +0.220 % | 0.500 % | agrees |
| Laminar channel without a patch, with the box's first wall (no longer used), largest error of the speed, share of the middle's | 0 % | 0.153 % | +0.153 % | 0.500 % | agrees |
| Shear wave without a patch | 0 % | -0.123 % | -0.123 % | for information |  |
| Vortex with the patch, error against fine cells everywhere | 0 % | 1.09 % | +1.09 % | for information |  |
| Vortex on coarse cells alone | 0 % | 1.59 % | +1.59 % | for information |  |
<!-- end of results -->

Limits: written on 30 December 2026 before the first run, except that for the patch at another patch's edge, which was set with the cure of the fault described below. The limit of the channel stands in its program.

![Vortex passing through the patch](results/vortex.png)

![Cut through the vortex](results/vortex_cut.png)

## What to keep in mind
- **These checks are blind to the worst fault the patch has had.** A version that had passed the checks with the stream, the wave and the vortex then gave a false pressure jump at the patch's front in the turbulent flow behind a steep drop, 0.13 to 0.24 of the stream's dynamic pressure, and a wrong place of the returning flow (1.27 chords instead of 1.14). The checks use a much thicker fluid and at most 700 steps, so the fault has no chance to show.
- Since then patches carry a little damping by default (0.98). These checks run without it, so the default setting is not checked here.
- Two faults were found and cured on the way: wall pieces outside the patch's open ends were counted twice, and a patch that began at another patch's edge was 5.9 % off in its first columns (0.2 % now). So the checks passed only after repairs.
- **The laminar channel tests neither a patch nor the wall in use.** It runs the box's first wall, which fails in tilted channels and was replaced; see [the tilted walls](../box_tilted_wall_exact/README.md) for the present one.
- The row on a patch at another patch's edge gives the error after one single step. The vortex only had to be no worse than on coarse cells alone.
- The mass is not kept exactly: 0.0004 % changed in 700 steps.
- The shear wave decays 0.17 % too fast with the patch and 0.12 % without it. Most of that is the box itself.
- One mesh for each check, so no order of accuracy is shown.
- **Review:** on 2 January 2027 an independent reviewer traced the numbers of this page to their source. After it the page says what these checks cannot see and which wall the channel uses. The changes have not been reviewed again.

## Repeat it
See [how to run](setup/how_to_run.md): four commands, some minutes on a processor.
