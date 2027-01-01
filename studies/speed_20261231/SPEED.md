# Making the solvers faster (31 December 2026 and 1 January 2027)

User, 31 December 2026, ~22:28: "Think hard to improve the speed of our solvers". 1 January 2027, ~01:50: "push the faster solvers and merge into main once tests pass".
Public branch `faster-solvers`. Machine: Ryzen 9 5950X (16 cores), 128 GB, RTX 3080. Times are of a machine with other work on it unless said otherwise.

## Built
1. **Direct solver** (`solvers/shared/linear/fast_lu.jl`): MKL's PARDISO in 32 bits, refined with the 64-bit matrix. Seconds, UMFPACK -> first time / again: hydrofoil 286,720 unknowns 18.2 -> 1.8 / 0.9; transonic 294,913: 21.0 -> 2.6 / 0.9; transonic 1,179,649: 90.7 -> 13.4 / 7.1; low-speed 363,058: 51.2 -> 19.7 / 12.1.
2. **Hydrofoil matrix**: a value and its six derivatives in one vector, assembly on all threads: 2.6-3.5 s -> 1.04-1.15 s, the same in every bit.
3. **Hydrofoil, the next flow of a design**: full Newton steps from the predicted state (4 to 9 steps) where the march took 37 to 41; the six points side by side.
4. **The whole design ac75g again** (`direct/whole_run.txt`, `whole_run_times.txt`, `whole_run_same.txt`): 20 iterations in 1 h 30 min (00:30:35 to 02:00:32, 12 threads, busy machine) against 10 h 41 min (6 threads, 25 December). Drag the same in all printed digits in all 20 iterations; of the 56 figures of a line 44 to 56 are the same, the furthest 23 units of the last digit away (pitch moment of one point, -4.0984 against -4.1007). Same END.
5. **Transonic matrix** (`direct/ks_out.jl`, `ks_sa.jl`): the same vector number (now `solvers/shared/linear/vector_dual.jl`) and assembly, and the exact matrix is the default instead of differences. 294,913 unknowns, quiet machine, 8 threads (`direct/ks_fair.txt`): differences 6.0 s, exact as it was 3.9 s, now 2.1 s. (On the busy machine, not like for like: 14.1, 8.2 and 4.3 s.) Same pattern as before, largest difference 6.6e-10 of a row's largest entry; times a vector 2.5e-16 from the direct derivative.
   SA model (OAT15A, 3.5 degrees, settled to 5e-12): derivatives with Mach number 1.7e-6 and 1.2e-6 (differences), 7.8e-6 and 6.1e-6 (exact) from flows settled again; with the angle both 2.8 % (lift) and 0.2 % (drag), the same for both: not the matrix.

## A fault of mine, found by the test and cured (1 January, 01:57 to 02:01)
The direct solver gave PARDISO's memory back inside Julia's clean-up, which may not wait for a lock. With several factorisations at once the program could break off with "val already in a list": once in the test, which had passed before, and in 4 of 4 stress runs within 15 s (`direct/stress_lu.jl`). Now a task of its own does it: 64,440 factorisations in 4 stress runs of 60 s without a fault, no memory left behind. The stress is part of `tools/tests/shared_fast_lu.jl`.

## Tried without gain (low-speed solver; do not repeat)
- Several angles at once in one process on the card: 1.14 times with two, 1.17 with three, and with three the numbers were not reproduced (`low/results`).
- Loads at rest accepted at the stops on the way (transition stations): 1.3 to 1.9 % of the time (`stop/rests_1.txt`).
- Loads at rest accepted at the end: 12 % (fixed transition, worst load change 0.009 %), 32 to 36 % with a control, but there the drag can still move by 1.7 % when a transition station moves late. Not adopted.
- Window of the acceleration 60 instead of 30: 165/164, 133/135, 342/340 steps on three cases; one stalled case 486 -> 322 steps, but 424 and 509 with other settings of the same kind: chance. Without the rule that empties the window the march does not settle at all.
- Tighter linear solves (0.1, 0.03 of the residual instead of 0.3): 509 and 322 steps, 27 and 12 % more linear work (`low/tail`).
- An exact finish by the direct solver: on the app's mesh of 256,320 cells the last stretch takes 116 s (median); by estimate (19.7 s for 0.36 million unknowns, growing faster than their number) one factorisation of its 1.8 million unknowns is not cheaper. Not built, not measured.

## Open
- The turbulence box's faster kernels (v15: 70.9 -> 40.3 ms a base step) are in branch `faster-box` (b6aa602, 1 January 2027; the small hump case gives files that are the same byte for byte, the box tests pass 7 of 7); not part of the merge of `faster-solvers`. In public `main` since 1 January 2027, 09:07 (5927546).
- `sensitivity.jl` and the low-speed disturbance tools could use the direct solver too.

- **2027-01-01 03:30: `faster-solvers` (e7547ff) merged into public main, both remotes; GitHub tests green on both.**
