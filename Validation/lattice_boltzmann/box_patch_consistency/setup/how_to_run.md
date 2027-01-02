# How to run

From the repository's folder, on a processor, some minutes together:

```
julia --project=solvers/pbcav_s1030/src/pbcav --threads=4 solvers/turbulence_box/checks/test_patch.jl uniform
julia --project=solvers/pbcav_s1030/src/pbcav --threads=4 solvers/turbulence_box/checks/test_patch.jl shear
julia --project=solvers/pbcav_s1030/src/pbcav --threads=4 solvers/turbulence_box/checks/test_patch.jl vortex
julia --project=solvers/pbcav_s1030/src/pbcav --threads=4 solvers/turbulence_box/checks/test_box.jl laminar
```

Each prints its number and whether its limit is met. They also run in the repository's automatic tests.

The pictures come from `patch_vortex.jl` in this folder, which runs the vortex of `test_patch.jl` and stores the fields (two minutes):

```
julia --project=solvers/pbcav_s1030/src/pbcav --threads=4 Validation/lattice_boltzmann/box_patch_consistency/setup/patch_vortex.jl my_results
```

Box of the vortex: 96 x 4 x 52 coarse cells, patch over columns 33 to 64 up to layer 36, stream 0.08 cells a step, viscosity 0.001, swirling speed 0.3 of the stream's, 700 steps.
