# How to run

From the repository's folder, on a processor, about 3 minutes:

```
julia --project=src/octree_q19 --threads=2 tools/tests/q19_octree_levels.jl
```

It prints one line for each check and also runs in the repository's automatic tests.

| | |
|---|---|
| uniform stream | box of 32 coarse cells, three cell sizes, 64 coarse steps |
| shear wave | 16 coarse cells a wave, a layer of fine cells across the box, 800 fine steps |
| vortex | box of 64 fine cells, fine cells in the middle half, core radius 8 fine cells, stream 0.04 cells a step, 1600 fine steps: one passage through the box |
| mass | closed box of 32 fine cells, three cell sizes, density waves of 1 %, speeds up to 0.03 cells a step, 320 coarse steps; see below |
| channel | plates as surface files, the change of cell size inside the flow |
| collision | recursive regularised, stabiliser off, no eddy model, 64-bit numbers |

The planes of the picture were stored by the same functions with the same start and steps.

**Mass.** The two judged numbers come from runs of 3 November 2026 on a box of 32 fine cells with three cell sizes: density waves of 1 %, and Taylor-Green vortices with a speed of 0.03 cells a step, each over ten passages. One passage is 267 coarse steps. The program in the repository runs the first of these flows for 1.2 passages and allows a gain of 0.0001. It prints the gain every 32 coarse steps, that is every 0.12 passage.
