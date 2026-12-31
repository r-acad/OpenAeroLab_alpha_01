# Interim look: iteration 48 of ac75g in the low-speed solver

25 December 2026, 17:43 Madrid. Announced in `../cav_newton_20261122/ac75g/PLAN.md` before it was read. It is NOT the reading of the run and changes no rule;
the registered reading is that of the last accepted iteration. Fine mesh, layer turbulent from 0.01 c, required lifts, `check_design.sh`.

```
point outcome  incidence  lift (required)  drag      lowest cp (where)   limit   margin | nose     hinge    lower
p1    STEADY     1.2094  0.49989 (0.50)  0.009368  -0.5110 (0.016)  -0.52  +0.0090 | -0.5110  -0.5076  -0.0513
p2    STEADY     0.8715  0.26000 (0.26)  0.008267  -0.3689 (0.667)  -0.38  +0.0111 | -0.2506  -0.3689  -0.1494
p3    STEADY     1.0797  0.18967 (0.19)  0.007929  -0.3250 (0.219)  -0.33  +0.0050 | -0.2061  -0.3240  -0.1801
p4    STEADY     1.4501  0.37000 (0.37)  0.008760  -0.4321 (0.129)  -0.44  +0.0079 | -0.3995  -0.4119  -0.1056
p5    STEADY     0.8874  0.18000 (0.18)  0.007927  -0.3238 (0.620)  -0.33  +0.0062 | -0.1826  -0.3238  -0.1834
p6    STEADY     1.5054  0.12995 (0.13)  0.007514  -0.3053 (0.219)  -0.32  +0.0147 | -0.1875  -0.2836  -0.2081
```

- All six points meet the plan's test (lowest pressure at or above the limit + 0.001). The smallest margin is 0.005, at point 3. Iteration 42 passed at point 6 only.
- Expected from the plan: a cushion of about 0.009 at point 1 and 0.002 to 0.006 at points 2 to 5. Found: 0.009, and 0.005 to 0.011.
- Drag at point 1, same mesh and lift: 0.009368 against 0.009290 for iteration 42 (coefficients on each file's own chord), about +0.8 %.
- Mesh error of the pressure, measured at point 1 of iteration 42: about 0.002. JXfoil's lower pressures are still unexplained and are not used here.
- Pressure in flow without vapour only.

Pictures (Standard mesh, turbulent from the nose, point 1; lowest wall pressure -0.5087 against -0.5633 before): `pictures/p1_it48.png`,
`pictures/p1_it42_it48.png` (by `pair.jl`); run `results/app_g48_p1.txt`. Both sent by Telegram.
