# Review U: the low-speed design program (branch low-speed-design, 7e3c8b2, against main 8b8047f)

Started 2 January 2027, 15:11; finished 2 January 2027, 16:56 (this machine's clock).

**Verdict: NOT ACCEPTED in this state.** The formulas and the keep-or-refuse rule are right. But the example in the README cannot run with the real flow solver, and a new design is silently carried on from an old one. Both cures are small. After them, one run of the example on the graphics card is owed: the commit message says that none has been made, the README does not.

Words used here: "solver" is the low-speed flow solver, "panel method" is JXfoil, "count" is 0.0001 of drag coefficient. "Made-up flow" means that plain formulas stand in for the solver, and in most tests for the panel method too, so that the true drag is known. Line numbers are those of 7e3c8b2. Files without a folder are in `solvers/low_speed_design/`.

## 1. Scope

Read: all 14 changed files, the curve tools, the lock file code, and the parts of the solver and of the app that `judge_run.jl` uses. Run, on the processor only, with 2 threads: my own scripts and the program's test, unchanged and with 22 planted faults. Scripts are in `U/`, printed output in `U/out/`. The worktree is unchanged (clean, 7e3c8b2); my copies of the sources are deleted.

One departure from the rules: the program and its test start a small child process in the solver's place, so a second Julia process existed for seconds at a time while the first one waited. I also stopped one slow run of my own (found by its parent process, number 11612) and started it again shorter.

## 2. What I recomputed

| Claim | Author's figure | My figure | Verdict |
|---|---|---|---|
| The test passes | 76 checks | 76 of 76, 5 min 15 s | reproduced |
| Eight measures of a section (thicknesses, edge angle, nose radius) | program's values at the start and at two random shapes | the same within 2e-7; nose radius within 8e-5 (relative) | right |
| A variable is the largest movement of the curve, in chords | 1 | 1.000000 for all 12, outwards | right |
| Slopes at fixed lift, dirty surface, lifts 0.2 and 0.6, four variables | exact slopes | drag within 3 %, moment within 5 %; most within 1 % | right |
| The same with natural transition, lift 0.6 | exact slopes | z2 and z11 within 2 % at the larger step; z5 +0.0070 against +0.0053 to +0.0054; z8 bends, +0.205 against +0.199 and +0.172 | right, scattered |
| The same with natural transition, lift 0.2 | z5 +0.0080, z11 -0.0007 | z5 -0.0094 to -0.0102, z11 -0.0104 to -0.0109 | **weak slopes not reliable** (finding 7) |
| A step is kept only if the drag falls by more than twice the noise given and no limit is broken | rule in the README | 59 random made-up flows, 99 kept steps judged again from my own record: no fault; no flow lost drag | right, but see finding 4 |
| Stopped and carried on gives the same result | README | 6 flows, 3 of them stopped 1 or 2 times: shapes identical | right |
| A leap of transition is named in the log | README | 17 of 17 | right |
| NACA 0015 at 4 degrees, open edge / closed edge | lift 0.45 / 0.40 to 0.43 | 0.448 / 0.395 (with 201 and with 401 points) | 0.43 not reproduced |
| "the drag differs by 1 %" | 1 % | 0.4 to 0.5 % at the same lift, 3.6 % at the same angle | true only at the same lift; say so |
| Largest lift is "turbulent from `trip` on" | README line 37 | the code trips at 0.001, not at `trip` = 0.01: 1.440 against 1.533 | **wrong statement** (finding 8) |
| Mesh of `solver.toml` is the app's Standard mesh | 384 x 128, nose cell 0.0002 | the same settings; 576 x 128 cells with the wake | right |

Private matters: I searched the new files for names of designs, papers, persons, e-mail addresses and folders of this computer. **None found.** The example's `.json` names no source file.

## 3. Findings, the most serious first

### Wrong result or program that does not work

1. **The README's example cannot run.** `example/naca0015.toml:39` asks for a mesh with 96 rows. `solver.toml:24` (`PB_MESH_REMAP_LAW = "128,1.12,5"`) always rearranges the mesh to 128 rows, and for this mesh the solver refuses.
   - I took a real request file written by `judge.jl` and ran the mesh lines of `judge_run.jl` word for word. All three angles: `ArgumentError: mesh remap: column 1's outer section shrinks toward its boundary (ratio 0.98777)`. Without the `mesh` entry the Standard mesh is built (576 x 128).
   - `judge_run.jl:33` turns this error into "a shape that the solver cannot run". By reading, the user then gets only "the judge gives no start" (`loop.jl:299`); the cause is in a log file in `store/`.
   - The number of rows in `mesh` never has an effect: 200 rows asked for gave 128. So "check on a finer mesh" (README line 44) cannot be done fully through this entry.
   - *Change: let the row rule follow the `mesh` entry (with "96,0,0" the example's mesh is built, 384 x 96), and add a check that builds the example's mesh on the processor.*
2. **A changed input is silently carried on from the old state.** `design.jl:22` takes `state.jls` whenever it is there and `loop.jl:303` compares nothing. The README leads straight into it: step 2 (line 32) says to copy the example and name the new `.json`, but not to change `name`, and the results folder is called after `name`. Made-up flow, the example finished first, then a second input with the same name:

   | What was changed | Reported | True |
   |---|---|---|
   | own section (NACA 2412) | drag +130 %, "start" is that of NACA 0015 | the old moves were put on the new section: +4.8 % |
   | Reynolds number 3 to 6 million | -19.3 % | -4.4 %, from the steps of the old run |
   | mesh (3 % less drag by itself) | -6.6 % | -3.7 % |
   | lifts 0.2/0.4/0.6 to 0.5/0.7/0.9 | +4.9 % | -3.7 % |
   | thickness limit 1.00 to 1.02 | -3.7 %, finished | the final shape is 1.2 % thicker than the start, so it breaks the limit; no word of it |

   A new version of the solver has the same effect, because the state does not hold the solver's key. *Change: store the input's values, the definition's checksum and `solver_key()` in the state; refuse when they differ, naming the entry; allow only more iterations. Say in the README how to start afresh.*
3. **`result.toml` says "iterations used up" when the run broke off.** `design.jl:14` writes this whenever `done` is empty, and an outage also leaves it empty. Seen with an outage in iteration 2 of 20. The same happens when the final measurement is missing: the single runs of the last step are written as the final values, and only the log says so. *Change: write "stopped, not finished" and "final shape not measured again".*

### Misleading

4. **"Twice its scatter" is twice the number in the input, not the scatter found.** `loop.jl:220` uses `noise`. The start measures the scatter, but a larger one only prints a NOTE (`loop.jl:302`). In made-up flows where no shape is better than another (40 each, `noise` 0.15 %), steps were kept in 0 flows at a true scatter of 0.15 %, in 1 at 0.3 %, in 6 at 0.5 % and in 16 at 1 %. The final measurement then corrects the drag, but the shape has been changed for nothing. The code also asks for a quarter of the promised gain (`loop.jl:268`), which the README does not say. *Change: use the larger of the two values.*
5. **Impossible inputs are taken, and a start that breaks its own limits is not named.** Refused well, with entry and remedy: misspelt entries and blocks, lifts, weights, stall angles, a curve without design points.
   - Taken without a word: Reynolds number 0, `trip` 0 and 1.5, `ncrit` 0, `noise` 0 and negative, `iterations` 0, smallest step above the largest, steps 100 times too large, `mesh = "coarse"`, limits such as `thickness = 100`.
   - Refused, but with a Julia error that does not name the entry: numbers written as text, a negative Reynolds number, `iterations = 2.5`.
   - `thickness = 1.1`, `largest_lift = 1.05`, `turbulent_drag = 0.95`: all 51 solver runs of the start are made first, then steps are halved or refused until the run ends. Nothing says that the start itself breaks the limit.
   - A section with an open edge is taken. The solver refuses it on both meshes ("requires a sharp trailing edge"), so this also ends in "the judge gives no start".
   - (In these tests the panel method was replaced by formulas; the real one may stop earlier with its own error.)
6. **The test misses 13 of 22 planted faults** (section 4). Above all, the rule that the program is named for can be taken out without any check failing.
7. **The panel method's "exact" slopes are exact for a jagged curve.** With natural transition its drag jumps by about 0.2 % from shape to shape. Along z5 at lift 0.2 the exact slope runs between +0.015 and -0.151 over +-0.0015 chord; at the start it is +0.008, while the curve through 21 points falls with -0.004. Along z8 at lift 0.6, 11 of 21 shapes gave no slope at the first try. The solver still decides, so this costs steps, not correctness. The test checks one direction in which the slopes add up (`low_speed_design.jl:28`) and so does not show it. An earlier direction had failed in the author's log of 09:11, by an amount that is small beside the single slopes. *Change: one sentence in the README.*
8. **README, smaller untruths and gaps.**
   - Line 37: the largest lift is not taken with the layer turbulent from `trip` on (see the table above).
   - Line 32, "Every entry is explained there": `match`, `wall_seconds` and `batch` are not in the example file. `wall_seconds` matters: on a slow card 300 s may not be enough, and the run then counts as unsettled.
   - Line 30 asks for a closed trailing edge; most published coordinates have an open one. The tool refuses those ("a sharp trailing edge is needed") and nothing says how to close it.
   - It does not say how long a run takes, nor that no run with the real solver has been made yet.

### Small

9. `max_steps` in `solver.toml:9` has no effect: `judge_run.jl:19-20` does not pass it on, and the solver's own default is no limit. Only the time limit ends a run, so a slow computer gives other answers than a fast one.
10. The largest lift is the value at the end of the range if the top lies outside `stall_angles`, without a word (`loop.jl:83`): 1.146 for 8 to 11 degrees and 1.427 for 19 to 22, against 1.440.
11. The note at the end (`loop.jl:319`) looks at dirty drag and moment only, not at geometry, largest lift or the outer lifts.
12. Where no slope is found after a kept step, the slopes of the shape before are taken and the log does not say so (`loop.jl:50`).
13. Other documents: `solvers/README.md:19` still says "the last five", with the new row it is the last six. The repository's `README.md` (lines 80 to 84) lists the command-line solvers without this one. In `.github/workflows/tests.yml:35` the package store keeps its name `solvers-2` although the group now also needs JXfoil's packages; they would be fetched again at every run (by reading). `.gitignore` and `run_all.jl` fit.
14. The solver process always gets 6 threads (`judge.jl:37`); the app takes at most as many as the computer has. Nothing else that I read depends on Windows. I did not run on Linux.
15. For whoever starts the owed run from the worktree: the lock folder is found relative to the repository, so from `TEMP_DELETEABLE/ld1` it is not the shared one. Set `AIRFOIL_GPU_LOCK_DIR`.

## 4. Planted faults: what the test sees

One fault at a time in a private copy, the whole test each time. Without a fault: 76 of 76.

| Seen (9) | Not seen (13) |
|---|---|
| slope of the angle with the wrong sign | **scatter ignored when a step is judged** |
| dirty-surface drag not checked | **scatter counted once, not twice** |
| moment not checked | largest lift not checked on the new shape |
| unsettled solver runs taken as answers | drag at the outer lifts not checked on the new shape |
| angle left out of the store's file name | lift missed by up to 0.2 accepted |
| mesh of the input not passed on | lift correction of the drag with the wrong sign |
| equal weights instead of the input's | **Reynolds number left out of the store's key (old answers taken)** |
| state after an outage not put back | final shape not measured again |
| a leap of transition not named | trailing edge angle measured on the wrong side |
| | thickness limits at 0.90 and 0.95 dropped |
| | largest lift taken with a free layer |
| | **start and end swapped in `result.toml`** |
| | **`final.json` holds the start, not the result** |

Why the first two are missed: the checks for false gains look at the drag after the final measurement, which hides steps that were kept wrongly. Why the last two are missed: nothing in the test runs `design.jl`. Largest lift and outer lifts are also limits of the step itself, so leaving out the second look did no harm in the test's flows; the wrong lift and the lift correction are weak faults in those flows too. `judge_run.jl` is not run by any test without a graphics card, which is how finding 1 got through.

## 5. Not checked

Anything on a graphics card: the flow solver's answers, its real scatter, the time a run takes, `judge_run.jl` beyond its mesh lines (I only compared its calls with the solver's signatures). A full loop with the real panel method. Two runs at the same time in one results folder. Linux and macOS. Sections with another number of design points beyond loading (6 and 4 free points load).
