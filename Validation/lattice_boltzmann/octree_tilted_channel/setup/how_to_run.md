# How to run

From the repository's folder, on a processor, about 7 minutes with two threads:

```
julia --project=src/octree_q19 --threads=2 tools/tests/q19_octree_poiseuille.jl
```

The program builds the plates as triangles, as a user's geometry would come, and prints one line for each angle and mesh. It also runs in the repository's automatic tests.

| | |
|---|---|
| distance of the plates | 6, 12 and 24 cells |
| place of the plates | tilted 0, 15, 30, 45 degrees about the flow direction, shifted by a random part of a cell |
| viscosity | 0.1 cells squared a step (relaxation time 0.8) |
| driving force | uniform, 1e-5 in lattice units; speed in the middle below 0.01 cells a step |
| length of the run | 5 times the time viscosity needs to cross half the channel, starting from rest |
| numbers | 64 bits, no eddy model, stabiliser off |
| wall | the solver's second-order wall for triangles (interpolated bounce-back) |
| reading | the central quarter of the channel, away from the ends of the plates |
