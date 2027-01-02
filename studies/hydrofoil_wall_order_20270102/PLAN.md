# HYD-1, first part: why the density at a wall is not second order in the hydrofoil solver

Registered Saturday 2 January 2027, 13:30 Madrid time, before any run. Solver: `solvers/hydrofoil` as on `main` 8b8047f (worktree `TEMP_DELETEABLE/vp1`), test: `Validation/code_verification/hydrofoil_made_up_flow`.

**Known from December** (`validation/mms_port_20261211/RESULTS.md` 3.1 and 3.3, `validation/w112_port_20261211/mms/orders.md`): at a wall, at Reynolds number 20, the density converges with order 1.6, also with all three wall switches on. It has two parts.
1. An offset of the mean density. It comes from the test: all sides are held, so nothing fixes the pressure level at low speed.
2. An error in the two rows beside the wall, order 1.44 (root mean square) and 1.52 (largest). Cause open. Leaving the dilatation out of the stress did not change it.

**Idea to be tested.** Any scheme of this kind has an error of size h in the mass balance of the first two rows (the error of the face flux, h squared, divided by h). It gives an error of size h squared in the speed normal to the wall, so an error of size h in its slope there, and the pressure must balance the friction of that slope: pressure error = viscosity x constant x h. This part is of first order, but proportional to the viscosity. At Reynolds number 20 it shows; at those of a hydrofoil (4 to 8 million) it cannot.

**Measure.** D = root mean square over the middle three quarters of the wall of (density error in row 1 minus its quadratic continuation from rows 4, 5 and 6). Made-up flow `f_wall2`, stretched mesh, switches `wallp=1 wallv=1 wallt=1`, 64, 128 and 256 cells a side, Reynolds numbers 20, 200, 2000.

| | Passes when |
|---|---|
| O1 | at 256 cells D falls from Re 20 to Re 200 by a factor between 5 and 20 |
| O2 | at Re 2000 D is of order 1.8 or more between 128 and 256 cells, or below a fiftieth of D at Re 20 |
| O3 | the mean density error over the solved cells is of order 1.8 or more at Re 2000 (the offset is the test's, not the wall's) |

If O1 and O2 are met, the wall needs no cure for this; the page says so. If one is missed, the idea is wrong or not the whole cause, and the search goes on.

**Second part, to follow when the processor is free:** the seven reviewed switches on for C97 at six conditions, started from the stored runs, lowest pressure first (plan, HYD-1).

### Reading of the first part, 13:36 (`results/wall_order.txt`)

| Order of the density error, 128 to 256 cells | Re 20 | Re 200 | Re 2000 |
|---|---:|---:|---:|
| all solved cells | 1.63 | 1.83 | 1.94 |
| the two rows at the wall | 1.46 | 1.72 | 1.90 |
| offset of the mean | 1.54 | 1.75 | 1.89 |
| D, the wall row's own part (size at 256 cells) | 1.35 (5.1e-7) | 1.53 (8.0e-8) | 3.92 (1.8e-8) |

O1 met (factor 6.4, allowed 5 to 20). O2 met (order 3.92; the factor is 27.9, so only the first of its two clauses holds). O3 met (1.89).

So the order of 1.6 belongs to the very low Reynolds number of the test. With the switches on, the wall is of order 1.9 at Reynolds number 2000, and the trend goes the right way for the 4 to 8 million of a hydrofoil.

What this does not show: D does not fall in exact proportion to the viscosity (6.4, not 10), and its order at Re 2000 (2.69, then 3.92) is too high to be a true order: at that size D also holds the rest of its own extrapolation. The wall in the test is laminar; a turbulent wall is still untested.

## Second part, written 13:31, before any of its runs: the seven switches on C97

**Runs** (`switches.sh`): `tconv=1 tdiff=1 cutfix=1 bface=1 wallp=1 wallv=1 wallt=1`, otherwise solver, mesh, water and settings of the stored runs `r2k1` to `r2k6` (57,344 cells). Six conditions, three angles each, every one from the stored flow at the same condition and angle. 18 runs, 3 threads.

**Reading** (`read_switches.jl`), lowest pressure first: at the lift each condition asks for, and 0.25 degrees to each side, the room above the boiling limit, its place, and the drag; switches on less switches off.

| | Passes when |
|---|---|
| S1 | all 18 flows settle below 2e-9 of the starting imbalance |
| S2 | the room moves by no more than the uncertainty U of the design mesh from HYD-2 at the same condition and angle; at conditions 3 and 5, which HYD-2 does not hold, by no more than the largest U at the other four |
| S3 | the drag at the required lift moves by at most 1 % |
| S4 | the room keeps its sign at every condition and angle |

All four met: the switches are put forward as the default of the hydrofoil solver, after the same comparison on the 9 % section (without vapour and with its sheet) and a review; the user decides. One missed: that is reported with its figures, and the switch responsible is found by leaving one out at a time at the worst condition.

**What I expect:** lift up by about 0.07 %, drag unchanged (December, one condition); room smaller or larger by less than 0.001.
