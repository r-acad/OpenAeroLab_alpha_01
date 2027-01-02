# How to run it

From the repository's folder (`work` is any empty folder):

```
julia Validation/lattice_boltzmann/gpu_refinement_translation/setup/moved_sphere.jl make work
julia --project=src -t 4 --check-bounds=no -O3 src/main.jl --case work/CASES/sphere_middle
julia --project=src -t 4 --check-bounds=no -O3 src/main.jl --case work/CASES/sphere_edge
julia Validation/lattice_boltzmann/gpu_refinement_translation/setup/moved_sphere.jl read work tables
```

The first line makes the body twice, in the middle and on the edge of the box, and copies `config.yaml` beside each. The last compares every cell. About 20 minutes each on four threads of a processor, a minute or two on a card.

The runs behind the other rows (uniform streams, cylinder, 39 directions) were made in October 2026 with settings that are not part of the public repository.
