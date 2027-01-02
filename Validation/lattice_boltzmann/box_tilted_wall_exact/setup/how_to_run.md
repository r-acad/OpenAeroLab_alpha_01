# How to run

Both tests are single files of the public study `studies/lbm_box_20261228`; they need a processor only, a few minutes, double precision.

```
cd studies/lbm_box_20261228
julia --project=../../solvers/pbcav_s1030/src/pbcav vplug.jl       uniform stream, conservation
julia --project=../../solvers/pbcav_s1030/src/pbcav vshear.jl 1    linear shear with the wall used now (0: the earlier wall)
```

| | Uniform stream | Linear shear |
|---|---|---|
| distance of the walls | 20 cells | 12 cells |
| speed, cells a step | 0.08 | 0.02 in the middle, rising by 0.002 a cell |
| viscosity, cells squared a step | 0.001 | 0.1 |
| steps | 1000 | 4000 |
| tangent of the angle | 0, 1/4, 1/2, 1 | the same |
| shift of the wall, cells | 0, 0.23, 0.5 | the same |
| eddy model, extra mixing | off | off |

Conservation is tested apart: a stream of 0.08 with random disturbances of a tenth of it, friction, eddy model and mixing on, 300 steps.
