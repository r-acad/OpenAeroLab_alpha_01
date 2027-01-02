# How to run

From the repository's folder, on a processor, about a quarter of an hour with four threads:

```
julia --project=src/octree_q19 --threads=4 Validation/lattice_boltzmann/octree_stabiliser_damping/setup/stabiliser.jl my_results
```

It writes `viscosity.csv` (viscosity read from the decay over the one asked for) and `decay.csv` (height of the wave in time).

| | |
|---|---|
| box | one wave in each direction, 16, 32 or 64 cells; repeats in all directions |
| start | speed along x in the shape of a sine over z, height 0.01 cells a step |
| length | 1.5 decay times |
| reading | viscosity from the decay of the kinetic energy, without the first fifth of the run |
| stabiliser | `hrr_sigma` = 1, 0.98 or 0.8, as in a case file under `numerics` |
