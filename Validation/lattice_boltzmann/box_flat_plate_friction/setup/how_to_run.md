# How to run it

In the folder `solvers/turbulence_box`:

```
julia --project=../pbcav_s1030/src/pbcav hump.jl plate400 device=cuda geo=plate m=400 x0=0 x1=1.75 height=0.3 units=16 block=0.5 every=25
julia ../../Validation/lattice_boltzmann/box_flat_plate_friction/setup/read_plate.jl results/runs/plate400.bin 4 plate400
```

The first line runs 16 chords of travel (a few minutes) and writes `results/runs/plate400.bin`. The second reads it from chord 4 on and writes two tables, friction along the plate and the layer one chord behind the inflow.

- `m`: cells a chord. 300 takes 200 s on an RTX 3080.
- The setting used over NASA's hump: add `slim=0.02 soft=1 law=1`.
- The box: 1.75 chords long, 0.2 wide (repeats sideways), 0.3 high with a frictionless top; the last 0.15 chord damps the eddies before the outflow.
