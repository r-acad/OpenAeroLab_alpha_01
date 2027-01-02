# How to run

The box, the shape of the hump and of the upper wall are public: `solvers/turbulence_box`. From that folder:

```
julia --project=../pbcav_s1030/src/pbcav hump.jl nasa_hump m=300 span=0.2 units=40 slim=0.02 soft=1 law=1 fine=0.35:1.25:0.2,0.55:0.9:0.16 device=cuda
```

Everything else is the program's default. The result is written to `results/runs/nasa_hump.bin` (means over blocks of 2.5 chords of travel), `_2.bin` and `_3.bin` for the finer patches. A card with 10 GB is needed; the run took 10,736 s on an RTX 3080 in December 2026 with the version of that day. The public version is about 1.8 times faster.

To read it: `studies/lbm_hump_20261229/read_hump.jl`, with NASA's files in a folder `reference` beside it. The pressure comes from the density in the first cell at the wall, friction from the wall law, both smoothed over 0.01 chord; means over chords 15 to 40. The friction is taken from the finest cells at each place. The reader does this since 2 January 2027; older copies read only the 300-cell mesh.

The run shown here was made with the version of 31 December 2026, which is in the study's folder as `hump.jl`, `hbox.jl` and the files they use.
