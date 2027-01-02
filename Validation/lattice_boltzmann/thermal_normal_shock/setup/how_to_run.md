# How to run

From the repository's folder, on a processor (about three minutes):

```
julia --project=src --threads=4 Validation/lattice_boltzmann/thermal_normal_shock/setup/thermal_flows.jl my_results moving standing
```

| | |
|---|---|
| running shock | tube of 4 lengths, 32 or 64 cells a length; starts at 1, read at 3; smaller cells from 1.25 to 2 |
| standing shock | tube of 12 lengths, 16 cells a length; shock at 2; smaller cells in front of it, up to the shock |
| edges | open at both ends; the standing shock is held by the two exact states alone |
| solver | the public functions of `src/collision/pond`, MUSCL reconstruction (the default), CFL number 0.3, double precision, no viscosity |
| unused directions | two cells, repeating |

The repository's own test of this solver is `julia --project=src tools/tests/thermal_fv.jl`.
