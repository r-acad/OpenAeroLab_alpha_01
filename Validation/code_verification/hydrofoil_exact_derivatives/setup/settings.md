# Settings of the checks on the two hydrofoils

The program is `solvers/hydrofoil/design.jl`. With `fdcheck` it takes no design step: it prints every derivative beside the difference of two flows, for the changes asked for.

```
julia --startup-file=no --threads=4 --project=src solvers/hydrofoil/design.jl <name> points=<settled flow> cl=<lift> cpmin=<lowest pressure allowed> weights=1 parallel=0 \
  cpcell=1 beta=500 tfrac=1.0 trim=3 soc=1 wdiag=1 boxlearn=1 fsteps=80 lsolve=reusemf bclamp=30 qpsolver=ipm vgrad=1 param=spline tol=1e-11 gradh=3e-6 splinefrom=<the section's curve> \
  fdchord=1 fdcheck=6:1e-4,6:3e-5,6:1e-5,7:1e-4,7:3e-5,7:1e-5,8:1e-4,8:3e-5,8:1e-5,11:1e-4,11:3e-5,11:1e-5,13:1e-4,13:3e-5,13:1e-5
```

- Variables 6, 7, 8 and 11 are points of the outline, 13 is the angle. With a flap (`flap=0.75:0.09:8 sflap=1e-2`) variable 14 is its deflection.
- `gradh` is the step with which the mesh is differentiated, `fdchord=1` settles both flows to round-off with the matrix of the first one.
- Conditions: lift 0.50, 0.37 and 0.13 with a lowest pressure coefficient of -0.5260, -0.4450 and -0.3237 at Reynolds number 3.5, 4 and 8 million.

One condition takes some minutes once its flow is settled. The two shapes of December are not in the repository. Any section given as a curve will do, for example the finished design in `designs/hydrofoil_C97`.
