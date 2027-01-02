# How to run

From the repository's folder, on a processor (about ten minutes, most of it for the two finest runs):

```
julia --project=src --threads=4 Validation/lattice_boltzmann/thermal_vortex/setup/thermal_flows.jl my_results vortex
```

| | |
|---|---|
| cells | 32, 64 and 128 a side; or 32 and 64 with cells of half the size between 2.5 and 7.5 in both directions |
| third direction | two cells, repeating |
| solver | the public functions of `src/collision/pond`, MUSCL reconstruction (the default), CFL number 0.3, double precision, no viscosity |
| length | one passage, 1379 to 5594 steps |
