# How to run it

From the repository's folder (`work` is any empty folder):

```
julia Validation/lattice_boltzmann/gpu_shock_tube_39_directions/setup/shock_tube.jl make work
julia --project=src -t 4 --check-bounds=no -O3 src/main.jl --case work/CASES/sod_low_floor
julia --project=src -t 4 --check-bounds=no -O3 src/main.jl --case work/CASES/sod_default
julia Validation/lattice_boltzmann/gpu_shock_tube_39_directions/setup/shock_tube.jl read work tables
```

The first line puts the settings (`config.yaml` beside the program) into two cases that differ only in `macro_density_floor`. The last compares with the exact solution. One run took 3.5 to 4.5 minutes on a card of 10 GB, nearly all of it for translating the program; on four processor threads we would expect about half an hour (4 minutes for the first 8 of 40 steps; not run to the end).
