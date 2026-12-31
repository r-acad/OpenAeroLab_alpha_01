# Why the low-speed solver's drag is too high near stall (24 Dec 2026, times in Madrid)

**Question.** HL1/HL2 found the drag of NACA 0012 at 14 degrees, Re 6e6, 14 % above Ladson's tunnel data (80-grit strips at 5 %) while the lift agrees. What causes it?

**It is not this solver.** The reference codes' SST results (CFL3D, FUN3D, NTS; records of study A2) lie about 24 % above the same data at 15 degrees, ours 21 %.

**Hypothesis.** The model is turbulent from the leading edge. In the tunnel the upper side's suction peak lies ahead of the strip, and a short stretch at the nose is laminar.

**Test** (`nose_runs.jl`: sharp section, 73,728 cells, RTX 3080, about 25 s an angle; the baseline at 14 degrees gives HL1's CL 1.433308 and CD 0.018284). Production of k and mu_t are
set to zero near the wall ahead of a station on each side. Stations were fixed before the comparison: JXfoil, e^N with Ncrit 9 (`trips.jl`), with strips at 5 %.

| angle | turbulent everywhere: CD, against 80 grit | laminar nose: CD, against 80 grit |
|---|---|---|
| 0 | 0.00781, -3.5 % | 0.00761, -6.0 % |
| 4 | 0.00835, +1.5 % | 0.00795, -3.3 % |
| 8 | 0.01025, -0.2 % | 0.00954, -7.2 % |
| 10 | 0.01197, +0.5 % | 0.01095, -8.1 % |
| 12 | 0.01449, +9.7 % | 0.01286, -2.6 % |
| 13 | 0.01618, +8.7 % | 0.01403, -5.7 % |
| 14 | 0.01828, +14.2 % | 0.01542, -3.7 % |
| 15 | 0.02096, +14.5 % | 0.01710, -6.6 % |

At 14 degrees the upper side alone gives 0.01572, the lower side alone 0.01745; a station of 0.004 instead of 0.0091 on the upper side 0.01629. The lift becomes 0.03 to 0.06 too high, so at
equal lift the drag near stall is 9 to 19 % too low. Stations behind laminar separation (0.02 or 0.05 at 14 degrees) never settle.

**Second test, free transition** (Ladson, Table I; twelve points, `chain_free.sh`, `free_read.jl`; same rule for the stations, no strips; a station beyond 0.9 chord is put at 0.9, because a
side laminar to the trailing edge does not settle: 10.18 degrees, Re 5.97e6):
    Re       angle  tunnel CL, CD      turbulent everywhere: CL, CD (error)          predicted transition: CL, CD (error)
    2.00e6    0.00   0.0000 0.00620   STEADY     -0.0000  0.00953 (-0.0000,  +53.7%)   STEADY     -0.0000  0.00511 (-0.0000,  -17.6%)
    2.00e6   10.15   1.0450 0.01350   STEADY      1.0604  0.01482 (+0.0154,   +9.8%)   STEADY      1.0622  0.01230 (+0.0172,   -8.9%)
    2.00e6   15.25   1.4080 0.02910   STEADY      1.4461  0.02775 (+0.0381,   -4.6%)   -
    3.94e6   -0.04  -0.0033 0.00659   STEADY     -0.0044  0.00842 (-0.0011,  +27.8%)   STEADY     -0.0041  0.00498 (-0.0008,  -24.4%)
    3.94e6   10.02   1.0629 0.00934   STEADY      1.0662  0.01292 (+0.0033,  +38.3%)   STEADY      1.0686  0.01042 (+0.0057,  +11.5%)
    3.94e6   15.14   1.4844 0.02045   STEADY      1.4901  0.02322 (+0.0057,  +13.6%)   STEADY      1.5408  0.01824 (+0.0564,  -10.8%)
    5.97e6    0.05   0.0040 0.00650   STEADY      0.0055  0.00781 (+0.0015,  +20.2%)   STEADY      0.0053  0.00493 (+0.0013,  -24.2%)
    5.97e6   10.18   1.0880 0.01050   STEADY      1.0916  0.01217 (+0.0036,  +15.9%)   INCOMPLETE  1.2123  0.00960 (+0.1243,   -8.6%)
    5.97e6   15.20   1.5280 0.01870   STEADY      1.5173  0.02161 (-0.0107,  +15.5%)   STEADY      1.5622  0.01623 (+0.0342,  -13.2%)
    8.86e6   -0.10  -0.0050 0.00630   STEADY     -0.0112  0.00729 (-0.0062,  +15.8%)   STEADY     -0.0112  0.00491 (-0.0062,  -22.0%)
    8.86e6   10.30   1.1150 0.00980   STEADY      1.1110  0.01159 (-0.0040,  +18.3%)   STEADY      1.1162  0.00911 (+0.0012,   -7.0%)
    8.86e6   15.12   1.5430 0.01680   STEADY      1.5283  0.02014 (-0.0147,  +19.9%)   STEADY      1.5822  0.01508 (+0.0392,  -10.2%)

**The rule adopted for the app.** JXfoil shows a laminar separation bubble at the nose from 10 degrees on: friction reaches zero (0.011 at 10 degrees) ahead of the predicted
transition (0.016). A steady laminar layer does not exist behind that point, so the station is the first of transition, laminar separation and 0.9 chord (`lowspeed_transition.jl`,
`transition_points_for` in `server.jl`; `app_points.jl`, `chain_final.sh`). All 19 runs settle.

Free transition, twelve points (`results/tables/free_transition_app_rule.txt`):

    Re       angle  tunnel CL, CD      turbulent everywhere: CL, CD (error)          predicted transition: CL, CD (error)
    2.00e6    0.00   0.0000 0.00620   STEADY     -0.0000  0.00953 (-0.0000,  +53.7%)   STEADY     -0.0000  0.00511 (-0.0000,  -17.6%)
    2.00e6   10.15   1.0450 0.01350   STEADY      1.0604  0.01482 (+0.0154,   +9.8%)   STEADY      1.0583  0.01266 (+0.0133,   -6.2%)
    2.00e6   15.25   1.4080 0.02910   STEADY      1.4461  0.02775 (+0.0381,   -4.6%)   STEADY      1.4812  0.02385 (+0.0732,  -18.0%)
    3.94e6   -0.04  -0.0033 0.00659   STEADY     -0.0044  0.00842 (-0.0011,  +27.8%)   STEADY     -0.0041  0.00498 (-0.0008,  -24.4%)
    3.94e6   10.02   1.0629 0.00934   STEADY      1.0662  0.01292 (+0.0033,  +38.3%)   STEADY      1.0664  0.01063 (+0.0035,  +13.8%)
    3.94e6   15.14   1.4844 0.02045   STEADY      1.4901  0.02322 (+0.0057,  +13.6%)   STEADY      1.5332  0.01886 (+0.0488,   -7.8%)
    5.97e6    0.05   0.0040 0.00650   STEADY      0.0055  0.00781 (+0.0015,  +20.2%)   STEADY      0.0053  0.00493 (+0.0013,  -24.2%)
    5.97e6   10.18   1.0880 0.01050   STEADY      1.0916  0.01217 (+0.0036,  +15.9%)   STEADY      1.0937  0.00985 (+0.0057,   -6.2%)
    5.97e6   15.20   1.5280 0.01870   STEADY      1.5173  0.02161 (-0.0107,  +15.5%)   STEADY      1.5630  0.01714 (+0.0350,   -8.3%)
    8.86e6   -0.10  -0.0050 0.00630   STEADY     -0.0112  0.00729 (-0.0062,  +15.8%)   STEADY     -0.0112  0.00491 (-0.0062,  -22.0%)
    8.86e6   10.30   1.1150 0.00980   STEADY      1.1110  0.01159 (-0.0040,  +18.3%)   STEADY      1.1152  0.00920 (+0.0002,   -6.1%)
    8.86e6   15.12   1.5430 0.01680   STEADY      1.5283  0.02014 (-0.0147,  +19.9%)   STEADY      1.5771  0.01548 (+0.0341,   -7.8%)

Mean absolute drag error 21 % without and 14 % with the laminar part; at 10 and 15 degrees 17 and 9 %. In ten of the twelve the measured drag lies between the two results (not at 10.02
degrees, Re 3.94e6, both too high, and 15.25 degrees, Re 2e6, both too low). At 0 degrees the laminar part is too long: the tunnel's transition lies ahead of JXfoil's at Ncrit 9.

With the strips at 5 % (`final_strips.txt`, lower side to 0.05), drag against 80 / 120 / 180 grit at the same angle:

| angle | turbulent everywhere | laminar nose, the app's rule |
|---|---|---|
| 10 | +0.5 / +2.6 / +4.1 % | -7.0 / -5.0 / -3.6 % |
| 12 | +9.7 / +13.5 / +12.0 % | -0.7 / +2.7 / +1.4 % |
| 14 | +14.2 % (80 grit) | -1.3 / +1.1 / +4.0 % |
| 15 | +14.5 / +20.1 / +16.4 % | -4.0 / +0.8 / -2.3 % |

The lift is then 0.02 to 0.05 too high, so at equal lift the drag at 14 and 15 degrees is 4 to 15 % too low.

**Answer.** The excess near stall comes from the missing laminar stretch at the nose, not from the solver. The app offers it as an option (`lowspeed_transition = predicted`), off by default:
below 10 degrees with strips the fully turbulent model is the better one, and the change of a default is the user's decision.

## Through the app (24 Dec, installed version; `scaling_solver/results/app_c24_nose.txt`)
Sharp NACA 0012, 73,728 cells, 14 degrees, Re 6e6, RTX 3080. Turbulent from the nose: CL 1.433308, CD 0.018284, steady in 180 steps (HL1's values). Laminar up to predicted transition:
CL 1.463152, CD 0.014744, steady in 121 steps. Picture: `results/figures/nose_c24.png` (`nose_picture.jl`), sent to Telegram at 14:42.
