# How to run

From the repository's folder, on a processor, about 3 minutes:

```
julia --project=src/octree_q19 --threads=2 tools/tests/q19_octree_step.jl
```

It prints a line `shear wave ...` for each relaxation time and number size, and also runs in the repository's automatic tests.

| | |
|---|---|
| box | 64 x 64 x 64 cells, and 32 x 32 x 32; repeats in all directions |
| start | speed along x in the shape of a sine over z, one wave in the box, height 0.01 cells a step |
| viscosity | 0.00667 and 0.00167 cells squared a step (relaxation times 0.52 and 0.505) |
| length | 1500 steps (relaxation time 0.52) and 6000 (0.505) at 64 cells, a quarter of that at 32 |
| reading | viscosity from the decay of the kinetic energy, without the first fifth of the run |
| collision | recursive regularised, stabiliser off, no eddy model |

The three meshes of the figure (16, 32, 64 cells) use the same flow with viscosity 0.01 over 1.5 decay times.
