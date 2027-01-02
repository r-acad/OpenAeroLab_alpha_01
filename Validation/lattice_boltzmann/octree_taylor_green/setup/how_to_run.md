# How to run

From the repository's folder, on a processor, about 3 minutes:

```
julia --project=src/octree_q19 --threads=2 tools/tests/q19_octree_step.jl
```

It prints the lines `Taylor-Green ...` and also runs in the repository's automatic tests.

| | |
|---|---|
| box | 16, 32, 64 cells along each side, repeats in all directions |
| start | u = U sin(kx) cos(ky), v = -U cos(kx) sin(ky), U = 0.002 cells a step on all meshes, pressure of the exact solution |
| viscosity | 0.01 cells squared a step (relaxation time 0.53) |
| collision | recursive regularised, stabiliser off, no eddy model, 64 bits |
| length | 125, 500 and 2000 steps |
| reading | kinetic energy left at the end over that after the first fifth of the run |

The histories of the figure come from the same flow, read from the start.
