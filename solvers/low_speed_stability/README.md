# Would a steady low-speed flow last?

A march can settle on a flow that a small disturbance would destroy. `modes.jl` takes the exact matrix of a settled flow of the low-speed solver and finds the disturbances `q exp(lambda t)` that decay slowest or grow fastest. If the real part of `lambda` is positive, the steady flow exists on paper only. The Strouhal number is `Im(lambda) c / (2 pi U)`. It can also follow the steady flow to other angles by Newton's method, past the largest lift, where the march has trouble.

```
julia --startup-file=no --threads=6 --project=solvers/pbcav_s1030/src/pbcav solvers/low_speed_stability/modes.jl solvers/pbcav_s1030 <run folder> modes.jls angles=12,12.5,13 st=0,0.05,0.2
```

`<run folder>` holds a finished steady run: `solver.log`, the section and the last state. The matrix of a mesh of 50,000 cells needs a few GB of memory; a Fine mesh of 200,000 needs about 60 GB.

- **Read only modes whose remainder is below 1e-6.** `small_check.jl` shows why: on 960 cells, where all 3,840 modes can be worked out directly, those agree to 1e-7 or better, the others do not.
- Whether a growing mode agrees with a time-accurate run has not been checked yet.
