# How to run

From the repository's folder, on a processor (about a minute):

```
julia --project=src --threads=4 Validation/lattice_boltzmann/thermal_shock_tubes/setup/thermal_flows.jl my_results tubes
```

| | |
|---|---|
| cells | 100, 200 and 400 in the tube, or 100 and 200 with cells of half the size from 0.6 to 0.8 |
| edges | open |
| solver | the public functions of `src/collision/pond`, MUSCL reconstruction (the default), CFL number 0.3, double precision, no viscosity |
| unused directions | two cells, repeating |

The repository's own test of this solver is `julia --project=src tools/tests/thermal_fv.jl`.
