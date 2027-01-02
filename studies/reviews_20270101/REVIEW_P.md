# Review P: the code of the turbulence box

Started Saturday 2 January 2027, 08:19, Madrid time; finished 10:51. Reviewed: `solvers/turbulence_box` (program and README) and its test `tools/tests/turbulence_box.jl` in the public repository, main 8b8047f, and the code that fed the box on the wing section (`validation/lbm_section_20261231/code`). I built none of it. Nothing of the project was changed.

**Verdict: ACCEPT WITH CHANGES.** The method is written down correctly in every part I derived or calculated, and I found no fault in the code that explains why the hump test or the stalled section failed. To change: the hump's published length was read from the wrong cells (finding 1), two faults at the edges of patches and of the box (findings 2 and 3), default settings that run into a crash (finding 4), and a test that passes four of the seven faults I put in (finding 5).

Words: a *cell* is one cube of the box. A *patch* is a region of cells half as large. *Friction* is the pull of the wall on the stream. *U* is the speed of the oncoming stream, *chord* the length of the hump. *Cp* is pressure over the stream's dynamic pressure. A *step* is one move of the box in time.

## Findings, most serious first

**1. Wrong result in print: the hump's length was read from the coarse cells under the patches.** README lines 33 and 44, `studies/lbm_section_20261231/REPORT.md:24`, `studies/lbm_hump_20261229/PLAN.md:264`; the reader is `read_hump.jl:23`.
- The reader opens only the file of the coarse box (cells of 1/300 chord). Under a patch those cells are only filled with the patch's means, and their friction comes from the wall law applied to them. The result of the run stands on the fine cells, in the files `_2` and `_3`.
- Same run (`h300qw40`), same rule, same 25 chords of travel (`P/zone.jl`, `P/out/zone.txt`):

| Read from | leaves the wall | returns | length | against 0.435 |
|---|---|---|---|---|
| cells of 1/300, as published | 0.680 | 1.095 | 0.415 | -4.5 % |
| cells of 1/600 | 0.669 | 1.108 | 0.439 | +0.9 % |
| finest cells at each place (1/1200, then 1/600) | 0.665 | 1.108 | 0.443 | +1.8 % |
| wind tunnel | 0.665 | 1.10 | 0.435 | |

- By the direction of the stream in the lowest cells, instead of the friction, all cell sizes agree: it leaves at 0.686 to 0.690 and returns at 1.106 to 1.111, about 3 % short.
- So "4.5 % short" is not this run's own result. By the rule that was set it is about 2 % long; the honest statement is "within 5 %, +2 % by the friction on the fine cells, -3 % by the stream next to the wall". The plan for the forerunners of this run (`PLAN.md:241`) had asked for the friction on the finest cells as well. The length rule stays met and the speed rule stays missed.
- The line that `hump.jl:31-32` prints during a run has the same weakness.
- The other lengths in README line 48 move the same way when read from the fine cells: 0.16 becomes 0.195, 0.33 becomes 0.36, 0.54 becomes 0.57 (`P/out/zone_others.txt`). What the README concludes from them stands.

**2. Wrong result, not refused: a patch whose top reaches the top of the patch around it.** `patch.jl:60`.
- The rule there leaves out the outermost *columns* of the outer patch, because they are not renewed yet when the inner patch reads them. The same holds for its top *layers*, and those are not left out.
- Case: an even stream going straight up through both tops (`P/top_up.jl`, `P/out/top_up.txt`). Inner top one layer or more below the limit: exact. At the limit: after one step the speed is off by 15 % and the pressure by 5 times the stream's dynamic pressure. One layer higher: speed off by 116 %, pressure by 36 times. Both are accepted without a word.
- `fine=0.35:1.25:0.2,0.55:0.9:0.2` at `m=300` lands exactly on the limit (my arithmetic from `patch.jl:55-56` and `hump.jl:20`). README line 49 says a patch may begin at the edge of the one around it (check P7). That holds for the front and the rear, not for the top. All stored hump runs with two patches have the inner top at 0.16 and are not touched.

**3. Wrong result near the ends, small in the hump: wall cells there look at the opposite end of the box.** `hbox.jl:170` (table of neighbours for the slopes of speed and density), used at `hbox.jl:48-58`; for the wall's facets also `hbox.jl:143` with `ends!`, `hbox.jl:98-106`.
- In the first and last columns the neighbour "beyond the end" is the cell at the other end, as if the flow repeated. In a box with inflow and outflow, and in a patch, it does not.
- Case: a stream that changes only along the box, between two level walls without friction. Such walls are mirrors, so the speed may not depend on the height. With the same speed at both ends the error is 0.000 % of U. With 0.4 U at the outflow it is, after one step, 0.79 % in the second column, 0.70 % in the last two and 0.000 % in the middle; after 20 steps up to 1.2 % at the front and 3.7 % at the rear. In a patch it is 0.10 % after one step (`P/slipwall.jl`, `P/out/slipwall_both.txt`).
- With the three places changed in a copy, the box is at most 0.05 % off after 20 steps and the patch 0.003 % after one.
- In the hump it hardly matters: a small hump run (100 cells a chord, 1 chord of travel, no patches, no made-up eddies) gives the same friction at five places within 0.01 thousandths with and without the cure (`P/out/ends_public.txt`, `ends_cured.txt`, `small_hump_ends.log`).
- No check in the repository can see it: the exact ones have equal streams at both ends, except P7, which has not but looks only at heights away from the wall.

**4. Misleading: the default settings crash, and the process still reports success.** `hump.jl:5` (`slim=0`, `soft=0`), `hump.jl:40`.
- README's own example (line 23) stops at 2.0 chords of travel. The same run carried on gives no numbers any more before 2.5 (`P/out/options.txt`, `four_chords.txt`). It prints "blew up", writes its files and ends with exit code 0.
- The study found this on 29 December (`PLAN.md:60-77`) and chose `slim=0.02 soft=1` as the cure. The cure was left off in the defaults; README line 48 lists it only among "what the hump needs".
- Tried with two sets of random numbers over 4 chords: with `slim=0.02 soft=1` both runs hold; with the defaults both crash before 2.5 chords; curing finding 3 does not help (`P/out/four_chords.txt`). So the recommended values should be the defaults, and a run that blew up should end with an error code.

**5. Misleading: the test passes with the friction reversed.** `tools/tests/turbulence_box.jl`. Four of seven faults went through; see "Can the test fail".

**6. Misleading: inputs that are changed or ignored without a word** (`P/out/options.txt`; unknown keys are refused, which is good).
- `hump.jl:24`: the time is rounded to whole blocks. `units=1` with the default block of 2.5 runs nothing, writes files and says "ended"; `units=3` runs 2.5.
- `hump.jl:13`: any `geo` but `hump` and `drop` is a flat plate: `geo=humb` runs as one and its name stands in the heading.
- `hump.jl:21, 24`: switches know only "1". `law=true` and `eddies=yes` switch both *off*.
- `hump.jl:29`: `law=1` begins after 5 chords (`law0`). A run of 4 chords with `law=1` is the same file, bit for bit, as with `law=0`.
- `hump.jl:31-32`: friction "at -1.0" is printed for a box that begins at -0.2; it is the first column's.
- `channel.jl:4`: `wall`, `stretch` and `mixlaw` do nothing. `wall=nonsense stretch=-3 mixlaw=seven` runs.
- `channel.jl:36`: the missing reference file is noticed only after the whole run and before anything is written, so the run is lost.
- `sgs=smagorinsky` and a patch without a height are refused, but with a message that only a programmer understands (`KeyError`, `BoundsError`). `sgs=vreman` keeps the constant of the other model, 0.5, where its own is about 0.07 (by reading).

**7. Small.**
- `patch.jl:52-57`: a force that drives the whole box (`F`) is passed to a patch as it stands; for cells and steps half as large it must be halved. Fluid at rest, pushed evenly: after 4 steps the box has 0.875 of force x steps and the patch 1.875 (`P/out/force.txt`; exact: the same in both). `hump.jl` uses no such force.
- README lines 3 and 30-49 do not say that the box was tried on a stalled wing section and failed (`studies/lbm_section_20261231/REPORT.md`). A reader of the README alone will try it again.
- `studies/lbm_section_20261231/REPORT.md`, last line: of the four cures named, only the last (patches at the edge of a patch) is in the public program. The other three are only in the study's copy. The sentence can be read as if all four were in.
- `hbox.jl:129`: the damping that a run with patches needs (`sigma=0.98`) is the default only in `hump.jl:7`. Who calls `HBox.setup` and `Patches.add!` directly gets 1, the value known to give a false jump of pressure.
- `hbox.jl:102-103`: the first five columns behind the inflow carry a mark (pressure at the wall 0.04 in Cp too high, speed there 5 % low). It stays with finding 3 cured, so it must come from the inflow's own rule. I suspect the speeds given without the shear that belongs to them, or the density copied from the next column; I did not separate the two.

## Could the code be to blame for the two failures?

I found no fault that does explain them.
- **The hump's speed profiles (off by 0.080 U, limit 0.040).** Of the findings above only 3 and the inflow's mark act in those runs. The cure of 3 changes nothing that matters in the small run above; I did not try it with patches and eddies. In the stored run speed, pressure and friction pass the fronts of both patches without a mark: at 0.55 the speed next to the wall runs 0.832, 0.831, 0.829, 0.827 U and the friction 6.02, 6.00, 5.98, 5.97 thousandths. The inflow's mark is gone within 20 cells, 1.7 chords ahead of the place where the flow leaves the wall (`P/out/stored_ends.txt`).
- **The stalled section (the flow stays attached).** Its authors had already cured the facets' part of finding 3 there. At the inflow of the stored run `s250_3` the pressure next to the wall wavers by 0.03 in Cp over the first five columns, and the friction runs smoothly: 3.88, 3.85, 3.84, 3.82 (`P/out/stored_ends_s250.txt`).
- The parts that set mixing and friction are right: strength, sizes and sign of the made-up eddies, the friction law and its sign, the handing over of stress at a change of cell size, the eddy model (next table).
- What would prove me wrong: the small section run with finding 3 cured and the same random numbers. If its shear at 0.6753 chord changed by more than the 1.8 by which two seeds differ (the report's own figure), the code would have a part in it. I did not run it.

## What I recomputed

| Claim or part of the code | Author | Mine | Verdict |
|---|---|---|---|
| Hump, leaves / returns / length, 15 to 40 chords | 0.680 / 1.095 / 0.415 | the same from the same file; 0.665 / 1.108 / 0.443 from the finest cells | reproduced, but finding 1 |
| Its two halves | 0.416, 0.412 | the same; finest cells 0.443, 0.443 | reproduced |
| The 10-chord run `h300qw` | 0.681 / 1.118 / 0.437 | the same; finest cells 0.667 / 1.128 / 0.461 | reproduced |
| Mass and momentum are kept to rounding (README line 6) | "to rounding" | channel with walls that cut the cells at 0, 0.3, 0.7, 0.9: mass to 2e-16, momentum to 2e-12 of itself after 20,000 steps | reproduced |
| Laminar flow between two walls with given friction, exact parabola | not in the test | speeds off by 0.03 % of the parabola's height without cut cells, 0.9 % in a cut cell, 0.1 % in the cells above it | right |
| Fluid at rest under a steady pull, over level, wavy and 45-degree walls | not in the test | stays at rest: in 1000 steps never faster than twice what the pull gives in one step; mass to 2e-14 | right |
| Made-up eddies: strength along, across, up, and shear, at five heights | as in `inflow.jl:8` | within 14 % at the two lowest heights, within 10 % above; sign right; lasting time 276 steps against 328 | right within my sampling |
| `law.jl`, layer without eddies, pressure slope 0, +5, -5 | not in the test | friction 0.01000, 0.00750, 0.01250; exact the same | right |
| Stream that changes along the box between mirror walls | not in the test | finding 3 | fault |
| Stream going up through two patch tops | not in the test | finding 2 | fault |
| The public test on the unchanged code | passes | all seven conditions pass with one thread | reproduced |

Derived on paper and found right: the collision and its limits, the equilibrium (the state that collisions aim at) with its correction for streams across the grid, both eddy models, the place where the wall's numbers are stored and where the next step reads them, the momentum balance of a wall facet, the rescaling of stress between cell sizes in both directions, the half-step values at a patch's edge, the inflow that lets waves out, the calming zone, the averages, the conversion of density to Cp. Numbers are stored in 32 bits; there is no 16-bit storage. A box too large for its 32-bit places is refused (`hbox.jl:174`).

Exchange with the averaged solver (`pbcav_s1030`): the public program has none, as README line 3 says. The study's copy takes speed, pressure and turbulence from the averaged solver at the box's edge, one way. Units, signs and scaling there are right as read. Nothing flows back, so nothing is kept in balance between the two.

## Can the test fail?

One fault at a time in a copy, then the test's own parts on it, with one thread (`P/faults.sh`, `P/out/faults_*.txt`). Parts that do not contain the faulty line were left out.

| Fault put in | collision | laminar | uniform | shear | vortex | small hump | Seen? |
|---|---|---|---|---|---|---|---|
| none | passes | passes | passes | passes | passes | passes | |
| The wall pushes the stream instead of holding it (friction reversed) | – | – | – | – | – | passes | **no** |
| Friction twice as large | – | – | – | – | – | passes | **no** |
| Shear of the made-up eddies reversed | – | – | – | – | – | passes | **no** |
| Inflow answers pressure waves with the wrong sign | – | – | – | – | – | caught (the run crashes) | yes |
| Correction for streams across the grid reversed | passes | passes | passes | passes | passes | passes | **no** |
| Stress at a change of cell size twice too large | – | – | – | caught | caught | passes | yes |
| Half the fluid's viscosity | – | – | – | caught | – | passes | yes |

The hump part is the only one with friction, eddies and inflow, and it asks two things: that the run ends without blowing up, and that the pressure does not jump at the front of the patch. So it caught only the fault that made it crash. With the friction reversed the run itself printed -2.57 thousandths where it should print +2.55, with the friction doubled 5.08, and it was passed.

(In `P/out/faults_none.txt` the collision part fails because my first copy lacked two project files; with them it passes, `faults_1.txt`.)

What the test does not see:
- `vbox.jl`'s own step and `channel.jl`: the tilted channel, the part the README calls proven, is never run.
- `law.jl`: the test's hump runs with `law=0`, while the README recommends `law=1`.
- The value of the friction, the strength of the made-up eddies, the outflow, and every mean but the pressure at one front.
- The correction for streams across the grid: the collision part switches it off, and the vortex is compared with the same code on finer cells, where a common fault cancels.
- Findings 2 and 3.
- README's proof by the channel does not cover `slim`, `soft`, `sp` and `law`, which the recommended hump run uses: `channel.jl` runs on `vbox.jl`, which has none of them.

Cheap additions: the mirror-wall stream, the upward stream through two patches and the parabola with given friction each take under a minute and have exact answers. Limits on the friction that the test's hump already prints would catch most of the rest.

## Not checked

The graphics card: speed, and the statement that card and processor agree bit for bit. The channel's 2.1 %. The long runs themselves. The published runs in the README's table and the speed profiles' 0.080. The tunnel data. The picture programs of the studies. The choice of the eddy constants.

## Files

My scripts and what they printed are in `P/` beside this report: `slipwall.jl`, `top.jl`, `top_up.jl`, `force.jl`, `friction.jl`, `rest.jl`, `stored_ends.jl`, `turns.jl`, `zone.jl`, `hump_front.jl`, `faults.sh`, `options.sh`, and the queues that ran them; output in `P/out/`. `top.jl` (the nested patches with a stream along the wall) came out well, below 0.15 % of the stream; it cannot show finding 2. `turns.jl` is a first look at finding 1.

The copies of the source that the scripts used are no longer in the records. They are now in `02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE/rev_p/`: `tree/` (the public code as reviewed), `fix/` (with the three places of finding 3 changed, for my demonstration only), `mut/` (work folders of the fault and option runs). The scripts `faults.sh`, `options.sh`, `queue.sh`, `queue2.sh` and `queue3.sh` still name the old places `P/tree`, `P/fix` and `P/mut`; to repeat a run, put the folders back or change the path. That folder may be deleted: `tree/` is main 8b8047f unchanged, and the changed lines of `fix/` are kept as `P/fix.diff`.
