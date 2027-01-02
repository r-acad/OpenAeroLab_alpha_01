# How to run

From the repository's folder, about 15 minutes on twelve processor threads for each run:

```
julia --project=src/octree_q19 --threads=12 Validation/lattice_boltzmann/octree_channel_wall_function/setup/channel.jl off my_off
julia --project=src/octree_q19 --threads=12 Validation/lattice_boltzmann/octree_channel_wall_function/setup/channel.jl on my_on
```

Each writes a history and a mean profile.

| | |
|---|---|
| box | 128 x 64 cells along and across the stream, 40 between the walls; 327,680 cells of one size |
| edges | repeats along the stream; slip faces across it |
| drive | a uniform force that balances the wanted friction |
| friction speed | 0.0025 cells a step; viscosity 0.000025 cells squared a step |
| model | WALE, stabiliser 0.98, 32-bit numbers |
| wall function | Reichardt's law, speed read one cell above the wall cell (`normal_1`), averaged over 50 steps |
| length | 120,000 steps; profile from the second half, mean speed from the last 20,000 |
