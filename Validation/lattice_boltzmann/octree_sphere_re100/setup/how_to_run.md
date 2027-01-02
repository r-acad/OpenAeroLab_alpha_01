# How to run it

From the repository's folder, on the processor with four threads:

```
julia --project=src/octree_q19 --threads=4 Validation/lattice_boltzmann/octree_sphere_re100/setup/sphere.jl my_results name=sphere32_wide cells=32 sizes=5 front=10 behind=16 side=9.5
```

The other two runs: `name=sphere16 cells=16 sizes=3` and `name=sphere32 cells=32 sizes=4`; without more they use the narrow box (4 diameters in front, 8 behind, 4 on each side).

The program makes the sphere and the solver's own case file, runs it for 40 diameters of travel, and writes the drag in time, one line of results and the flow in the middle plane. Everything not given is the solver's default. A run takes 3 to 8 minutes.
