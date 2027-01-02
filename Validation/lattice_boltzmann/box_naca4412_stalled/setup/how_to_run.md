# How to run

The program of this trial is public, but not part of the turbulence box proper: `studies/lbm_section_20261231/code/section.jl`, with the version of the box it was made for. On the card:

```
julia --project=../../../solvers/pbcav_s1030/src/pbcav section.jl s250 m=250 units=20
```

It needs the flow of the steady method around the section (`reference/rans_plain`: surface and field of the low-speed solver at 13.87 degrees, turbulent from the nose, standard SST model, free air). **That flow is not in the public repository** because of its size. It can be made with the low-speed solver in half a minute. So the case cannot be repeated from the public files alone without that step.

Reading: `studies/lbm_section_20261231/read_section.jl`, with NASA's files in a folder `reference` beside it. Rules and log of the trial: `PLAN.md` and `REPORT.md` in the same folder.
