# HL2 reading: the refined 14° case converges with stronger solver settings

Read 23 December 2026 with the registered `read_c.jl` (list digest c108f523..., 77 files verified). Raw output: [readdense.out](readdense.out).

**Outcome: REFINED SCORED.** The refined grid reached the strict steady rule for the first time, and its forces can be compared with the Lab grid.

| | Lab grid (`c_lab`) | Refined grid (`c_dense`) |
|---|---|---|
| Cells | 73,728 | 127,232 |
| Outcome | STEADY | STEADY |
| Steps | 837 | 841 |
| March time | 1,674 s | 3,909 s |
| Lift coefficient | 1.43331 | 1.42039 |
| Drag coefficient | 0.018284 | 0.019160 |
| Friction part of drag | 0.005452 | 0.005618 |
| Median / maximum y+ | 0.74 / 3.29 | 0.11 / 0.47 |

- **Settings:** coupled solver relaxation 0.99 and restart length 120, in place of 0.8 and 30. Nothing else differs from HL1.
- **Admission:** no flags. The settling check passes.
- **Grid change, Lab to refined:** drag +4.79 % (+0.000876, of which pressure +0.000710), lift −0.01292. HL1's 2 % flag is raised. The Lab grid is not fine enough for a drag statement within 2 % at 14°.
- **Against the wind-tunnel curves at 14°, refined grid, at equal lift:** drag is 19.5 % (80 grit), 24.8 % (120) and 26.8 % (180) above the measurement. On the Lab grid the same errors are 12.8 %, 16.6 % and 18.7 %. Every row stays at "review", so no screening decision changes. The finer grid moved the calculation further from the experiment, so this refinement did not explain any of the drag excess.
- **Predictions:** the run became STEADY in 3,909 s, faster than the 5,000 to 12,000 s predicted. The drag change was predicted to be near the 2 % flag; it is more than twice that, and of the opposite sign to October's coarse-to-medium change. Refined drag was predicted to stay more than 8 % above the 80-grit curve at equal lift, and does.
- **3,600 s check:** numerical time was about 147, against the limit of 10, so the run continued.

**Limits.** Two grids at one angle, differing in wall, wake, surface and normal spacing together. This is practical grid sensitivity, not formal convergence.

**Default.** The Lab run finished in 0.69 of HL1's time, which meets the registered condition for proposing 0.99 / 120 as a default (at most 0.8). The steady mode under test in `validation/steady_solver` is much faster than this and would replace the proposal.
