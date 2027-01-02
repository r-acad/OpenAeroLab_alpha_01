# How to run it

From the repository's folder (`work` is any empty folder):

```
julia Validation/lattice_boltzmann/gpu_body_wall/setup/body_plate.jl make work
julia --project=src -t 4 --check-bounds=no -O3 src/main.jl --case work/CASES/grad_quarter
julia Validation/lattice_boltzmann/gpu_body_wall/setup/body_plate.jl read work tables
```

The first line writes ten cases; the second is to be run for each of `grad_quarter`, `grad_three_quarters`, `grad_seven_eighths`, `linear_seven_eighths` and the three names that end in `_s` (friction from the stress tensor). For `app_grad_seven_eighths` use the copy that the web app runs: `--project=solvers/lbm_lbmtau/src` and `solvers/lbm_lbmtau/src/main.jl`. We did not run `linear_quarter` and `linear_three_quarters`, because no wall form acts there. The last line reads what is there. One run takes 5 minutes on a card of 10 GB, most of it for translating the program, and more than an hour on four processor threads.
