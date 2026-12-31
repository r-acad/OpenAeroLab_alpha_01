# JXfoil: a converged state with a false drag, 25 December 2026

Found while checking the new Airfoil Lab pages. Fix on the public branch `web-app-redesign`; `main` still has the fault.

**The fault.** NACA 2412, Re 3e6, Ncrit 9, -2 degrees: JXfoil reported "converged" with C_D 0.00186. XFOIL gives 0.00572 (in
sequence and from cold), at the same lift (0.0202 against 0.0207).

**The cause.** The direct solve is right after 6 iterations (C_D 0.005726, C_L 0.02072). The audit of converged states
(`converged_branch_verify`) then solves again along the angle, passes a divergence, and ends in another converged state. That state
has nearly the same boundary layer on the section but has lost momentum in the wake: its drag is 0.33 of the Squire-Young drag of its own
trailing edge. The audit took it because its residual was slightly smaller.

**The fix.** `_wake_keeps_momentum` in `third_party/JXfoil/src/viscous_solver.jl`: a state whose far-wake drag is below 0.8 of the
Squire-Young drag of its trailing edge is not acceptable, so it can neither replace a sound one nor be reported as converged.

**Why 0.8.** The ratio measured on the solver without the rule (`tools/ratio.jl`, `tools/ratio2.jl`; converged states):

| Cases | Lowest | Highest |
|---|---|---|
| 61 incompressible, Re 5e4 to 2e7, up to stall (`results/ratio.txt`) | 0.998 | 1.627 |
| 63 with edges 0 to 3 % thick, trips at 5 %, Mach 0.3 to 0.6 (`results/ratio2.txt`) | 0.953 | 1.436 |
| 18 at Mach 0.6 to 0.8 (`results/ratio3.txt`) | 0.921 | 0.959 |

The Squire-Young value carries no Mach correction, so the ratio falls with the Mach number. A first limit of 0.9 was too close to that and was
replaced before the commit. The one other low value, 0.219 (0006 at 10 degrees, past stall), was already reported as not converged.

**Against XFOIL.** NACA 0012, 2412, 4412 and 6412 at Re 1e6 and 3e6, 0012 and 2412 also at 6e6; 19 angles each, 190 points, XFOIL converged at 183 (`tools/scan.jl`,
`tools/cmp.sh`, `results/`). Before: one point differs, this one.
After, on the final code: none differs, and the other 189 points are the same digit for digit. JXfoil's own tests all pass (21 sets, one of them
new, `results/jxfoil_tests.txt`). In Airfoil Lab the sweep from -6 to 12 degrees shows 0.00573 at -2 degrees (`polar_after_the_fix.png`).
Commit 0d70e76.
