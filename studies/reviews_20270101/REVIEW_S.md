# Review S: the repairs of the turbulence box (branch box-repairs, 6784183 and 3ee51ef, against main 8b8047f)

Started 2 January 2027, 14:12; finished 2 January 2027, 14:55 (this machine's clock, Madrid time).

**Verdict: ACCEPT WITH CHANGES.** The repairs are right where I could test them. None of the changes below needs a new long run. One run on a graphics card is owed before merging.

Shorthand: "wall stress" is the friction of the stream on the wall. "Ring" means the outer cells of a patch, which are filled from the box around it. "Chord" is the length of the hump. U is the speed of the free stream. P1 to P18 are the checks in `solvers/turbulence_box/checks/`. Line numbers are those of commit 3ee51ef. Files without a folder are in `solvers/turbulence_box/`.

## 1. Scope

Read: the whole difference between main and the branch, review P, the author's PLAN.md and every result file beside it, the README, and the changed parts of the two study files. Run, on the processor only, one Julia process at a time: my own reader of the hump's raw files, three small flow cases for patches, one for a driving force, five planted faults, the wall checks in 32 bits, and a set of refused inputs. Scripts and printed output are in `S/` and `S/out/`. `S/new` is a copy of the repaired box; the planted copies and the copy of main were deleted. The worktree is unchanged (clean, 3ee51ef).

## 2. What I recomputed

| Claim | Author's figure | My figure | Verdict |
|---|---|---|---|
| Hump, 25 chords, friction on the finest cells: leaves / returns / length | 0.665 / 1.108 / 0.443 (+1.8 %) | 0.665 / 1.108 / 0.443 (+1.8 %); each half of the run 0.443 | reproduced |
| The same read from the coarse box | 0.680 / 1.095 / 0.415 (-4.5 %) | 0.680 / 1.095 / 0.415 | reproduced |
| The same read from the stream in the lowest cells | about -3 % (README) | 0.690 / 1.111 / 0.421 (-3.2 %) | reproduced |
| Other runs: 600 cells at the edge; half the width with 600 and 1200 | 0.195; 0.36; 0.57 | 0.195; 0.357; 0.565 | reproduced |
| Ends of a patch: even speed between mirror walls | 3.0e-5 of U after one step | at most 0.010 % of U after 10 steps and 0.048 % up to 160 steps with a smooth stream; main has 0.019 % after one step and up to 0.079 % | repair holds over time |
| Driving force inside a patch | 7e-11 after 4 steps | exact parabola after 8000 steps: box 0.25 %, patch 0.35 % of its height; momentum within 1e-4; force per step halved as it should be | right |
| Small hump run of the test | 6.79; jumps -0.017, -0.0107, -0.0132 | the same | reproduced |
| A run that blows up ends with exit code 1 | 1 | 1 (seen with a planted fault) | right |
| Pressure mark at the inflow (README) | 0.04 in Cp, speed 5 % low, five columns | about 0.08 to 0.10 over the first three or four columns, speed 8 to 9 % low, in the 40- and 100-cell runs made after the repair | README's figures do not fit these runs |

## 3. Review P's findings, one by one

| P's finding | State | Remark |
|---|---|---|
| 1. Length of the zone read from the wrong cells | cured | The reader and the README are right. Three lines of the study still give the old value (finding 2 below). |
| 2. Top of a nested patch reaches layers that are filled last | cured | Such a patch is refused. P9 checks it, and the limit in the code agrees with the highest layer that is renewed. |
| 3. Ends of box and patch | cured | Two columns are now treated at each end. P8 is met with only 4 % to spare (4.8e-4 against 5e-4). |
| 4. Default values, exit code | cured | The README is incomplete on the defaults (finding 5). |
| 5. Checks that could not fail | cured for the faults P named | I found three more that go unseen (findings 1 and 7). |
| 6. Inputs accepted in silence | cured for all items P listed | One input is now refused wrongly (finding 3); small leftovers are in finding 8. |
| 7a. Driving force inside a patch | cured | Confirmed independently, in 64 and 32 bits. |
| 7b. Stalled section not named; last line of its report too wide | cured | |
| 7c. `sigma` for those who call the routines directly | documented only | Acceptable. Patches now take it over from the box. |
| 7d. Mark at the inflow | documented only | The figures need correcting (finding 6). |

**Stress given back by a patch** (`patch.jl:87`): the formula is right. Doubling it is caught at once by P2 and P3.

**The reading rule of the hump.** The tunnel's 0.665 and 1.10 are where the flow leaves and rejoins the wall, which is where the mean wall stress changes sign. The study's PLAN.md set this rule before the runs (line 35), and asked for the finest cells, with the reading from the stream beside it (line 241). So the finest-cell reading is right, and it was not picked afterwards because it is closer. The coarse reading was a mistake: under a patch those cells hold only the patch's means.

**How exact it is.** The ten blocks of 2.5 chords give lengths from 0.406 to 0.565. If they are independent, the mean is good to about 4 % of 0.435. Between 0.665 and 0.690 the wall stress is backward, but only just, while the lowest cells still run forward. The result is therefore "the tunnel's length within about 5 %"; +1.8 % cannot be told apart from 0 or from -3 %.

**The defaults `slim=0.02 soft=1`.** The reason is sound. The study tested each one separately, and runs with 40, 300 and 400 cells a chord failed without them.

## 4. Findings, the most serious first

1. **The extra friction of `law=1` can act with the wrong sign and no check sees it.** I reversed the sign at `hbox.jl:66`. P11 and P17 were still met, because P17 (`checks/test_wall.jl:72-77`) reads the value that is worked out, not the value that acts on the stream. All other checks run with `law=0`, so that line does nothing there (by reading). In a 40-cell hump run the fault changes the friction at 0.4 chord from 6.90 to 2.68 thousandths, and the flow leaves the wall at 0.025 instead of 0.675. The code itself is right today. But `law=1` is in the command the README recommends. *Change: one check that takes one step with this friction set and compares the momentum lost.*
2. **The hump study still tells the reader to quote the withdrawn value.** `studies/lbm_hump_20261229/PLAN.md:266` ("Quote 0.415"), `:272` ("ours is 4.5 % too short") and `:278` ("ours -4.5 %") stand below the correction at line 265 and contradict it.
3. **New fault, small: `sgs=given` is refused although it works.** `channel.jl:6` allows only wale, vreman and none. Main accepted `given`, `channel.jl:19` still serves it, and the box study used it.
4. **Nothing has run on a graphics card since the repairs.** The author's list of runs shows processor runs only. Yet the routines for the ends, the ring and the means under a patch have changed, and the README recommends the card and says both give the same bits. One short run with a patch and `law=1`, compared with the processor, is enough. The author names only a repeat of the large run as owed.
5. **The README does not say plainly what the new defaults change for a user.**
   - They hold for `hump.jl` only. `HBox.setup` still starts from 0 and 0 (`hbox.jl:132`), and the README warns direct callers about `sigma` alone.
   - It does not say that an old command without these two words now gives other numbers.
   - It does not name the price of `slim`: in the author's wave test the error in wall pressure rises from 1.7 / 0.5 / 0.5 % to 2.2 / 0.7 / 0.9 %.
   - The new constant for `sgs=vreman` (0.07), and the earlier start of the means of `law=1` when `law0` is below 5 (`hump.jl:34`), are also missing.
6. **Three figures are finer, or older, than the evidence.**
   - "+1.8 %" stands alone in the README's table (line 45), in `studies/lbm_section_20261231/REPORT.md:24` ("2 % long") and in the study's PLAN.md:265. Add "good to about 5 %; -3 % by the stream at the wall", as the text of the README at line 34 already says.
   - README line 53 gives the inflow mark as measured before the repair, at 300 cells a chord. In the runs made since, it is about twice as large and one column longer. Give the cell size, or measure again.
7. **Two more faults go unseen.**
   - Reversing the slope across the span in the ring (`patch.jl:33`): P1, P2, P7, P8, P9, P10 and the small hump run are all met. No check has a stream in a patch that varies across the span.
   - Switching off the near-wall mixing in the cells above the wall cells (`box.jl:88`): the small hump run is met (6.80 for 6.79), and the numbered checks run without mixing.
8. **Small points.**
   - `every=0` ends in "InexactError: Int64(Inf)" after the set-up; `m=-40` and `plane=abc` give a programmer's message. All three do stop with exit code 1.
   - The block length is still rounded in silence to whole multiples of `every` (`hump.jl:29`). By arithmetic, `m=40 block=0.1 every=20` gives 40 steps instead of 50.
   - README line 51 says a patch may not reach into "the top layer" of the patch around it. The code bars the two top layers.
   - The author's own output shows 0.47 % of U at the front of a patch after 20 steps (`results/reviewer_slipwall.txt`), which PLAN.md does not mention. I traced it to that test: its box repeats along its length with a jump in speed at the seam, and the box without a patch shows 0.33 to 0.55 % there too. With an inflow and an outflow the ends stay below 0.07 %. It is harmless but should be written down.
   - The message of commit 6784183 says friction and pressure are read from the finest cells. Only friction is; pressure still comes from the coarse box (`read_hump.jl:21`).
   - Only the small hump run uses 32 bits, which is what the card uses. In 32 bits P8 to P11 and P14 to P17 are met. P12 and P18 miss limits that only 64 bits can meet. P13 is 2.44 % off for a limit of 2 %. I see no new fault in this.

## 5. Can the checks fail?

Yes, for most faults. The author's ten planted faults were each caught by a check (read from the author's output, not repeated). Mine, in private copies:

| Planted fault | Seen? |
|---|---|
| Stress given back twice (`patch.jl:87`) | yes: P2 and P3 |
| Soaking zone at the outflow reversed (`hbox.jl:42`) | yes: the small hump run blows up, exit code 1 |
| Friction of `law=1` with the wrong sign (`hbox.jl:66`) | **no** |
| Slope across the span reversed in the ring (`patch.jl:33`) | **no** |
| Near-wall mixing off above the wall cells (`box.jl:88`) | **no** |

I ran each fault against the checks that could touch it, not against the whole test file.

## 6. Did a repair bring in a new fault?

Only finding 3. I found no wrong index at the edges of patches, by reading and in the runs of section 2. The conversions between 32 and 64 bits are right by reading, and the driving-force case gives the same answer in both (patch off by 0.35 % in 64 bits, 0.28 % in 32). The other refusals I tried are right; `along=1` with a level channel, for example, crashed in main.

## 7. Are the changed statements true?

- README: the new lengths are true, and so is "fails before 2.5 chords". Incomplete or dated: findings 5, 6 and 8.
- `studies/lbm_hump_20261229/PLAN.md`: the correction at line 265 is true; lines 266, 272 and 278 are not (finding 2).
- `studies/lbm_section_20261231/REPORT.md`: the changes are true and no longer too wide. Line 24 should carry the uncertainty.

## 8. Not checked

- Anything on a graphics card.
- The long hump runs themselves; I only read their stored files. No run with 300 cells a chord and patches has been made since the repair, by the author or by me.
- The channel's 2.1 %, the speed profiles and the pressure figures in the README.
- The full test file. I read the author's log: 27 of 27 passed in 15 min 56 s.
- Linux and the automatic tests on GitHub.

## 9. Verdict

**ACCEPT WITH CHANGES**: before merging, findings 1 to 5 (one new check, three lines of text, one word in a list, one short run on the card, a few sentences in the README). Findings 6 to 8 can follow.
