# How to run it

From the repository's folder (`work` is any empty folder):

```
julia Validation/lattice_boltzmann/gpu_moving_plate/setup/card_solver_cases.jl make work
julia --project=src -t 4 --check-bounds=no -O3 src/main.jl --case work/CASES/plate
julia Validation/lattice_boltzmann/gpu_moving_plate/setup/card_solver_cases.jl read work tables
```

The first line writes the settings of five cases, the second runs the channel, the third reads the fields and writes the tables. The case `plate_not_wrapped` is the same channel without `periodic_y_amr`. The other three belong to [the viscosity of refined meshes](../../gpu_refined_viscosity/README.md).

One run takes 4 to 6 minutes on a card of 10 GB, three quarters of it for translating the program; on four processor threads about two hours (estimate).
