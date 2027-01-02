# A true family of meshes for the transonic solver: RAE 2822, Case 9

Plan item TRA-1 (`memory/project_docs/2027-01-02_IMPLEMENTATION_PLAN.md`). Written 2027-01-02 08:28 Madrid time, before any run of the family. Private record; the public page `Validation/transonic/rae2822_case9` gets the result.

## The question
How much of the solver's lift, drag and shock position on this case is the mesh's, and how much can come from the turbulence model and from what is not known about the tunnel's flow? Until now the "finer" mesh was finer in places only (nose cells 5 % shorter, the same growth away from the wall), so its differences said nothing.

## The meshes
One finest mesh, made by the public mesh maker (`make_mesh.jl`, `results/mesh_finest.jls`, SHA-256 begins 8cc4769f20933f70). The other two are that mesh with every second and every fourth line kept, in both directions. Measured by `measure.jl`:

| | cells | first cell, chords | growth within 0.05 chord: middle value / largest | growth beyond: middle / largest | nose cell | tail cell | cells at the shock |
|---|---:|---:|---|---|---:|---:|---:|
| fine | 3072 x 256 = 786,432 | 1.41e-6 | 1.057 / 1.064 | 1.055 / 1.059 | 2.33e-4 | 2.51e-4 | 0.0015 |
| middle | 1536 x 128 = 196,608 | 2.90e-6 | 1.117 / 1.132 | 1.113 / 1.121 | 4.66e-4 | 5.02e-4 | 0.0030 |
| coarse | 768 x 64 = 49,152 | 6.14e-6 | 1.248 / 1.275 | 1.237 / 1.255 | 9.37e-4 | 1.01e-3 | 0.0060 |

The spacing law's own growth is 1.057 at most, as the auditors asked; the curved lines round the nose raise it to 1.064 in places. The middle mesh is close to the one Airfoil Lab uses for this case (first cell 2.90e-6, nose 4.65e-4, tail 5.02e-4, 0.0030 at the shock, growth 1.14), so its error stands for the app's.

## The runs
Public `main` 8b8047f, checked out apart (`TEMP_DELETEABLE/tf1`), driver `solvers/transonic/drive_case.jl`, started by `run.sh`. Mach 0.734, 2.79 degrees, Reynolds number 6.5 million, transition fixed at 3 % of the chord, double precision. **The same flux on every mesh** (floor 0.15): the driver's own default uses 0.3 on the two coarser ones, which is a different scheme and would spoil the comparison.

| name | what | meshes |
|---|---|---|
| `family` | SST turbulence model, the case as on the page | coarse, middle, fine, each to the end |
| `band_sa` | Spalart-Allmaras model with its compressibility correction, the other model the solver offers | coarse, middle |
| `band_a+`, `band_a-` | 2.89 and 2.69 degrees | coarse, middle |
| `band_m` | Mach 0.730 | coarse, middle |

At most 600, 800 and 600 steps on the three meshes (the auditors: 400 was too few). If the coarse mesh does not start with the floor 0.15, it is started with 0.3 and continued with 0.15; that is written here before it is done.

Why 0.1 degree: the report's formula (page A6-6, item 6.2.1) gives 0.41 degrees of correction for the walls. Its main constant is known to 8 % below Mach 0.7 (0.04 degrees), and it falls from 0.065 to 0.040 between Mach 0.7 and 0.725; the same slope carried on to 0.730 is another 0.06 degrees. Why Mach 0.730: the report gives this figure and no blockage; 0.734 is the custom of later users.

## What is read
Lift, drag, pressure part and friction part of the drag, moment about the quarter chord, shock position on the upper side (where the pressure rises through the sonic value, as on the page), each from the wall data of its level.

With c, m, f for the three meshes: ratio R = (f - m)/(m - c), observed order p = log2(1/R).

**Numerical uncertainty U** (common practice, ASME V&V 20 and Eca and Hoekstra): for 0 < R < 1 and p between 1 and 2.1, 1.25 times |f - m|/(2^p - 1) on the fine mesh; for p above 2.1 the same with p = 2; for p below 1, for R >= 1 and for R < 0, three times the largest difference between any two of the three meshes. On the middle mesh the estimate is |m - extrapolated value| + U of the fine mesh when an order was found, otherwise the same three times.

## Rules
| | Rule | Met when |
|---|---|---|
| T1 | every mesh has settled | the driver's own test (loads within 1e-5 over 20 steps and the flow's imbalance below 1e-6 of its start), **or** over the last 100 steps lift and drag each move by less than 2 % of the smaller difference between two neighbouring meshes |
| T2 | the differences shrink in an orderly way | lift, drag and shock: 0 < R < 1, and for lift and drag p between 0.8 and 2.5 |
| T3 | the mesh of the app is good enough | U on the middle mesh at most 1 % of the lift, 2 % of the drag, 0.005 chord for the shock |
| T4 | the fine mesh is good enough to judge models | U at most 0.5 % of the lift, 1 % of the drag, 0.003 chord |
| T5 | the comparison with the tunnel, with its bands | no limit of its own: the difference from the measured value (lift against 0.786, the value corrected for the walls, and 0.803 as printed) is set beside sqrt(U² + band of the input² + accuracy of the measurement²) and beside the spread of the two models; the text says which is larger |

Band of the input: sqrt((half the difference between 2.89 and 2.69 degrees)² + (difference between Mach 0.734 and 0.730)²). Accuracy of the measurement as the report states it: pressure coefficient 0.0026 (taken as 0.003 on the lift); for the drag none is given; shock half the distance of the taps, 0.0125 chord.

If T1 fails on a mesh, nothing is read from it, and the run is continued or the reason found. If T2 fails, the order is not quoted anywhere and the three-times rule stands. No limit is moved after the runs.

## What I expect
Lift 0.5 to 1 % apart between coarse and fine and shrinking about second order away from the shock, drag less orderly because the limiter acts at the shock. From the older runs (not similar, mixed flux): lift 0.7731, 0.7861, 0.7897; drag 0.01670, 0.01693, 0.01717, which for the drag was no convergence at all. So T2 may well fail for the drag.

## Cost
About 20, 55 and 120 minutes for the three meshes of `family` with 8 threads on the busy machine, 20 to 40 minutes for each run of the band. It waits until the panel scan has given its threads back.

## Log
- **08:37, 2 January.** `run.sh` tried with three steps on the coarse mesh (floor 0.15, starts without trouble; nothing read from it, folder removed). The first trial stopped because the driver's path must be a full one, and the script wrote "ended with 0" all the same: it read the code of `date`, not of the run. Cured.
- **Same time.** `read_family.jl` tried on the two older runs (`../transonic_cases_20270101/results`): its sums over the wall give the solver's own lift and drag within 1e-5 and 2e-6, and the page's shock position and moment. On the older, not similar meshes it says what the plan feared: drag without convergence (R = 1.04).
- **Read 16:06, 2 January, machine clock** (`results/reading.txt`, `results/t5.txt`).
  - **T1 met** on all three meshes, by the driver's own test.
  - **T2 missed for the lift, met for drag and shock.** Lift 0.787012, 0.790616, 0.790878: the difference shrinks 14 times, order 3.8, above the upper limit of 2.5. Drag 0.017049, 0.017230, 0.017301: order 1.35. Shock 0.5781, 0.5807, 0.5810: R = 0.16. So no order is quoted for the lift and the three-times rule gives its uncertainty: 1.5 %.
  - **T3 (middle mesh, the app's):** lift 1.5 % against 1 %, **missed** by that rule (from the middle to the fine mesh it moves by 0.03 %); drag 1.0 % against 2 %, met; shock 0.0007 against 0.005, met.
  - **T4 (fine mesh):** lift 1.5 % against 0.5 %, **missed** in the same way; drag 0.33 % against 1 %, met; shock 0.0002 against 0.003, met.
  - **T5:** lift +0.6 % against the corrected value and -1.5 % against the printed one, band 2.4 %; drag +3.0 %, band 11.7 %; shock -0.016 chord, band 0.023: all three inside. The moment lies +0.0060 from the corrected value, band 0.0024: outside. The other model brings it 0.0045 nearer.
  - **What it says:** the mesh is not what parts us from the tunnel here. Lift, drag and shock cannot be judged closer than what is unknown about the tunnel's flow. The moment can, and there the turbulence model is the larger part.
