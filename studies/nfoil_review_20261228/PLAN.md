# What NFoil can give our solvers (28 December 2026)
Asked by the user: "Study this repository in case you find something useful for our solvers", https://github.com/cayetanomarmur/NFoil (read at commit 81b6e1b, 28 Dec 2026, MIT licence).
Read as text only; none of its Python was run (workspace rule). Copy: TEMP_DELETEABLE/ext_nfoil.

## Test: do its boundary-layer changes help on OUR sections?
NFoil's "upgrade()" = three published changes to XFOIL's closures, taken from RFOIL: A, B of the equilibrium locus 6.75, 0.83 (6.7, 0.75); lag constant K = 4.625 - 0.975 tanh(0.8 Hk - 4.48) (5.6); a drag correction at the wake end (Ramanujam et al. 2016, g = A^2 B/(42.0841*2)). Its author compared it with tunnels on three sections of 18 to 30 % thickness. Our set has 12 to 24 % sections and the DU 97-W-300.
JXfoil has XFOIL's constants. A scratch copy (make_copy.jl) carries the changes behind a switch, off by default. Four forms: base, ab (A, B only), k (K only), abk (both). The factor 1.333 of the lag equation becomes 1/B with ab (NFoil eq. 3.11).

### Rules, written 17:53 before any run
- **S0** switch off: lift and drag equal to the untouched JXfoil to the last digit on three points.
- **S1** useful as an option for the largest lift: mean absolute error over the seven cases at most half of base's, and no case more than 5 % too low.
- **S2** lift 5 deg or more below the measured stall changes by less than 1 % on average.
- **S3** drag correction: mean error over the tripped polars (61 points, five series) smaller in size than base's, and no series made worse than it was in size.
- Largest lift = first maximum of the lift curve (1 deg steps, from 0; the curve must fall afterwards by 0.5 %, else "still rising" and the value is a lower bound). N = 9, natural transition; NACA 0012 with transition at 5 %, as in PLAN.md of the stall set.
- Measured: as in stall_test_set_20261227 (NLF(1)-0416 1.767, NACA 4412 1.52, NACA 0012 1.62, S814 1.320, S805 1.185, 63(3)-618 1.423) and DU 97-W-300 1.641 at 12.6 deg (Re 1.5e6).
- Expected: ab lowers the largest lift by 5 to 10 %, k by 1 to 4 %; the 4412, S814 and 618 come closer; the NLF(1)-0416, right by luck today, falls 5 to 10 % too low, so S1 probably fails on it.

## Reading (written 28 December, 18:23; `results/read.txt`, `results/prof.txt`, `results/quick_*.csv`)
Largest lift against the tunnels, error in %, first maximum, 1-degree steps, free transition N = 9 (the 0012 and the others with their trips as in `cases.jl`):
| section | measured | plain | A, B | K | A, B and K |
|---|---|---|---|---|---|
| NLF(1)-0416, Re 4.0e6 | 1.767 | +0.7 | -5.0 | -0.1 | **-5.5** |
| NACA 4412, 3.0e6 | 1.520 | +13.4 | +5.8 | +10.9 | +2.4 |
| NACA 0012, 6.0e6 | 1.620 | +4.8 (still rising) | -2.1 | +3.7 | -3.1 |
| S814, 1.5e6 | 1.320 | +14.2 (rising) | +5.1 (rising) | +9.8 (rising) | +0.4 |
| S805, 1.0e6 | 1.185 | +7.4 | +0.6 | +4.7 | -2.3 |
| NACA 63(3)-618, 1.5e6 | 1.423 | +12.1 (rising) | +4.1 (rising) | +8.3 (rising) | 0.0 (rising) |
| DU 97-W-300, 1.5e6 | 1.641 | +5.0 | -0.5 | +4.2 | -0.9 |
| mean size | | 8.2 | 3.3 | 6.0 | **2.1** |
| angle of the largest lift, mean | | +4.4 deg | +3.5 | +3.8 | +1.5 |
- **S0 met** (three points identical to the last digit).
- **S1 NOT MET by its letter:** the mean falls to a quarter (2.1 against 8.2 %, half was asked), but the NLF(1)-0416 is 5.5 % too low and the limit was 5 %. As expected before the runs. A, B alone: 3.3 % and -5.04 % on the same section, not met either.
- **S2 met:** lift 5 degrees or more below the stall changes by -0.91 % on average.
- **S3 met for the drag correction on the plain closure:** 49 points of five tripped series (of 61; the others lie outside the calculated lifts): mean -13.9 to -5.2 %, mean size 13.9 to 8.3 %, every series smaller. Together with A, B, K: mean 0.0, mean size 7.7 %, but two series are slightly larger in size than the plain ones (NLF +5.4 against -5.2, S805 +9.8 against -8.2), so not met for the full set.
| series (points) | plain | plain, drag corrected | A, B, K | A, B, K, corrected |
|---|---|---|---|---|
| NLF(1)-0416 (14/12) | -5.2 | +4.8 | -4.5 | +5.4 |
| NACA 4412 (6) | -31.9 | -25.7 | -31.9 | -25.3 |
| 63(3)-618 (11) | -19.9 | -10.9 | -11.0 | +0.4 |
| S805 (9) | -8.2 | -0.2 | -0.1 | +9.8 |
| S814 (9) | -13.9 | -5.0 | -10.9 | -0.5 |
- The 4412 stays 25 % low with everything on: its measured series has "standard roughness" (grit over 8 % of the chord), whose own drag no trip at a point has.
- An error of mine on the way: `polar.jl` stopped S805 and S814 with trips after one angle (its "past the stall" test was true for a negative first lift). Corrected, the four polars run again, the others not affected (their first lift is positive or the polar starts at 0).

**Speed.** One JXfoil solve reaches its answer in 5 to 6 iterations and 0.24 s (NACA 4412, 4 degrees) and then spends 4 to 7 s and 400 to 570 iterations on checking it: `_viscal_alpha_continuation_rescue` (switch `converged_branch_verify`, not public) climbs to the angle again from 0. Over the seven free polars (144 points): **118 s without the check against 1,152 s with it; median 0.34 s a point against 6.3.** 136 points give the same lift within 0.0005; at 8 the check changes the answer. In five of them it is right (4412 at 7, DU 97 at 8, 9 and 15, NLF at 20 degrees: without it the lift leaves the line of its neighbours by 1 to 6 %), in one it is wrong (S805 at 17 degrees: an unconverged 1.441 returned where the plain answer 1.267 is converged and in line), two differ by 0.001 at most.
So: check only the points that leave the line through their neighbours (or a polar's first and last), not every point: about ten times faster with the same answers. To be built and tested, not proven yet.

**What I recommend:** (1) the check on suspicion, for speed; (2) the three changes as an option of JXfoil, for the reading of the largest lift, not the default (S1 not met); (3) the drag correction as an option on its own; (4) no rebuild of JXfoil's core on NFoil's pattern now: the core already needs 0.3 s, and what is slow is around it. NFoil's own speed (its author: 16 angles in 0.2 s) would matter for optimisation loops only.

## The user's word (28 December, about 20:59) and the rules for the default (written 21:00, before any new run)
User: "If the Nfoil ideas work, implement them as default". So: built on a branch, tested by the rules below; what passes becomes JXfoil's default and goes into `main`; what fails stays out or stays an option, and is reported. XFOIL's own equations stay available by one setting (the parity tests with XFOIL run on it).
- **D1, checking on suspicion.** On the seven free polars of the study (144 points) and on the tests: lift and drag the same as with today's full check within 0.001 in lift and 1 % in drag at every point where the full check's answer lies on the line of its neighbours; the five points it rightly corrects are still corrected; at least five times faster over the polars. A single solve without neighbours must be as safe as today: the check runs there whenever the solve gives a sign of trouble (to be defined in the code and listed here), and the known bad points must be caught as single solves too.
- **D2, the three boundary-layer changes.** The seven sections of the study chose them; so they are judged on sections NOT in it, for which measured largest lifts are on disk (list written here before the runs): mean size of the largest-lift error at most half of the plain one's, mean error between -4 and +4 %, no section worse than 8 % too low. Lift 5 degrees or more below the stall: less than 1.5 % change on average. The earlier limit (no case more than 5 % low, missed at 5.5 % on one section) stays on record as missed.
- **D3, the drag correction.** Judged with D2's changes on: mean size of the drag error over all tripped series on disk smaller than the plain closure's, and the mean within 5 %.
- **D4.** All tests pass; those that compare with XFOIL do so with XFOIL's setting; derivatives by dual numbers still agree with differences.

### The held-out sections (written 28 December, 21:29, before any calculation on them)
Twelve NACA sections of TR 824 that are not in the study: 0009, 1412, 2412, 2415, 2418, 4415, 4418, 4421, 23012, 23015, 23018, 23021, each at about 3 and 6 million (24 cases), smooth, natural transition, N = 9; values in `measured/held_out.csv`, read off the charts first.
- D2 is judged on these 24 cases (largest lift = first maximum in 1-degree steps, as in the study).
- **D3b, added now:** the smallest drag of the same 24 cases with everything on: mean size of the error not larger than the plain equations', mean within 5 %. (Reason: the drag correction acts in natural transition too, on every answer the app gives, and D3 looks at tripped series only.)
- **How D1 is built** (from `results/starts_*.csv`, 144 points, three starts each): the direct solve from rest is right at all points but three (NLF 18, S814 20, S805 17 degrees), so the wrong answers of "quick.jl" came from its start at the neighbour's solution. A second solve from the solution one degree nearer to zero disagrees with the first at 11 points, those three among them. New rule in the code (`check = :disagreement`): the two solves; where they agree (0.001 in lift, 1 % in drag) the direct one is the answer, else today's full check runs; a converged answer is not given up for an unconverged one. The answer no longer depends on the order in which a polar is run.

## Readings of the rules with the final code (written 28 December, 23:07)

**How the check ended up.** Built as planned, it needed three changes, each found by these runs:
1. The second solve took no account of the change of angle and was lost for 80 steps, then did the first one's work again (speed 3.9 times, rule 5). It now starts from the neighbour's layers with the edge speeds moved by the change of the frictionless speeds: 5 to 8 steps.
2. NACA 0009 at 21 degrees, continued from 20 (6 million, XFOIL's equations): lift 2.42 with a drag of 0.007 was returned as converged. The full check had refused it and my rule "a converged answer is not given up" took it back. An answer the full check has just refused is no longer taken.
3. DU 97-W-300 at 11 degrees (new equations): the solve from rest AND the full check gave 1.681, between 1.545 and 1.622 a degree either side; the one step from the neighbour gave 1.602. So the full check is no judge either. `walks.jl` (31 polars, two sets of equations, 22 angles each): wherever the quick solves disagree, a walk from the neighbour in steps of 0.25 degrees and one of 0.125 agree with each other to the last digit wherever both hold, and lie on the curve; the solve from rest was nearly always the wrong one. The walk is now the judge; the climb from zero is left for the points where it is lost. A sudden loss of lift since the neighbour (more than 0.05 a degree) is not believed on one step either (S814 at 19 degrees: 1.118 by two solves, 1.323 by every walk).

**D1 met.** `results/timing2_rfoil` (144 points, new equations): 98 s against 1019 s, 10.4 times (asked: 5). Different at 5 points: S805 at 19 and S814 at 11 degrees, where the full check does not converge; S805 at 6 and 17 and S814 at 8 degrees, where the default lies on the line of its neighbours and the full check does not (S805 at 6 also confirmed by fine steps up and down, 0.8775). The known bad points are right as single solves too. With XFOIL's equations: 144 points, 72 s against 663 s, before change 3.

**D2 NOT met as written.** 24 held-out cases (`results/read_held.txt`, `count.txt`): mean size of the error of the largest lift 20.9 to 10.0 % (asked: at most half; met), worst 5.1 % too low (asked: not worse than 8; met), lift 5 degrees or more below the stall -0.83 % (asked: below 1.5; met), **mean +9.4 % (asked: within 4; missed)**. Within 10 % of the tunnel: 13 of 24 (before: 4). Largest errors +25 % (0009 at 6 million) and +23 % (23021 at 3 million).
**D3 met.** Tripped series, final code (`results/read_trip.txt`): 47 points, mean 0.0 %, mean size 7.7 % (plain 13.9 %).
**D3b met.** Smallest drag of the 24 cases: mean -2.2 %, mean size 3.9 % (plain 13.2 %).
**D4 met.** The whole JXfoil suite passes with the new default, comparisons with XFOIL by `BLModelParams(equations = :xfoil)`; the app's four tests pass. One of them was changed: it asked that a solve started from a solution take fewer steps; it now asks that the start does not change the answer.

**The user's decision (28 December, about 22:26).** Told that the mean of the largest lift misses my limit (+9.4 against 4 %) and asked whether to make the equations the default all the same, the user answered "Yes". So the default is `:rfoil` by the user's word, not by a rule passed. What it is not: a reliable stall value. The largest lift stays too high on most sections.

**Consequences.** Values of the app's design page change (smallest drag up by about 13 %, largest lift down by about 9 %); studies before tonight were made with XFOIL's equations.
