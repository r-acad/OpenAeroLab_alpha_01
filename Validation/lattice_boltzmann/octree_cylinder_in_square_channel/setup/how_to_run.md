# How to run it

The program is the one of [the two-dimensional case](../../octree_cylinder_in_channel/setup/how_to_run.md). From the repository's folder, on the processor with four threads:

```
julia --project=src/octree_q19 --threads=4 Validation/lattice_boltzmann/octree_cylinder_in_channel/setup/cylinder_in_channel.jl my_results name=cube_16 dim=3 re=20 across=16
```

This is the mesh with three cell sizes. The two with one size: `name=cube_one_32 dim=3 re=20 across=32 levels=1` and `name=cube_one_48 dim=3 re=20 across=48 levels=1 time=30`. A run takes three to ten minutes.

The drag of each slice (`results/slices.csv`) came from a variant of the program in which the surface of the cylinder is cut into rings one cell thick, so that the solver adds up the force of each ring by itself; `levels=1 across=32` and `levels=2 across=16`, 12 diameters of travel.
