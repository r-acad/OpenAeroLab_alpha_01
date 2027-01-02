# Repairs of the turbulence box after review P (item LBM-2)

Rules written Saturday 2 January 2027, 11:35 Madrid time, before any change to the code. Branch `box-repairs`, worktree `TEMP_DELETEABLE/tb1`, from main 8b8047f.
Review: `memory/project_docs/_records/2027-01-01_reviews/REVIEW_P.md`, findings 1 to 7. The reviewer's calculations (folder `P/`) judge the repairs. Rules are not loosened afterwards.

**What changes**

1. The hump is read from the finest cells at each place, and README, the two study reports and the line printed during a run say so.
2. A patch may not take values from a layer at the top of the patch around it that is not renewed yet; a patch that reaches higher is refused.
3. At the ends of a box with inflow and outflow, and of a patch, slopes are one-sided instead of looking at the other end.
4. Defaults `slim=0.02 soft=1`. A run that blows up ends with an error code.
5. The test sees the faults the reviewer planted.
6. Inputs that were changed or ignored are refused, or do what they say.
7. The driving force is halved in a patch; README names the failed trial on the stalled wing section; small texts.

| | Case | Passes when |
|---|---|---|
| T1 | stored run h300qw40 read with the repository's own reader | leaves 0.665, returns 1.108, length 0.443, as the reviewer's own reading, to 0.001 |
| T2 | even stream straight up through the tops of two nested patches (`top_up.jl`) | inner top at the highest place allowed: speed within 0.01 % of the stream after 1 and 20 steps; one layer higher is refused |
| T3 | stream that changes along the box between two mirror walls (`slipwall.jl`) | speed differs over the height by at most 0.05 % of the stream after 20 steps in the box, by 0.01 % after one step in a patch |
| T4 | README's example with the defaults, two sets of random numbers, 4 chords | both hold; a run that blows up gives an exit code other than 0 |
| T5 | the seven faults of the review, one at a time | each makes a check of `tools/tests/turbulence_box.jl` fail; the unchanged code passes |
| T6 | the inputs of finding 6 | each refused with a message that names the key, or acting as written |
| T7 | fluid at rest under an even pull, one patch | after 4 steps the same speed in box and patch to 1e-6 of itself |
| T8 | vortex and plane shear of the public test (no ends, no patch top beside another) | numbers bit-identical with main |
| T9 | the small hump without patches (100 cells a chord, 1 chord) | friction at the five places within 0.01 thousandths of main's |

## Corrections to the rules, 11:38, before any change to the code and before any run

Two rules as first written could not be met by a correct repair. I saw it when I read the code beside them.

- **T7.** The stored table of speeds holds each step's speed half a step early, in every box by half of its own step. After n steps under an even force f it holds (n - 1/2) f in the box and (n - 1/4) f in a patch, though both move alike. The rule is therefore read from the particles themselves (momentum over mass at the end of the step), where both must hold n f. Allowed difference unchanged: 1e-6 of itself.
- **T8.** Repair 3 acts at the ends of every patch, so runs with a patch cannot stay the same to the last bit. Bit-identical are the runs without a patch and without inflow (the coarse and the fine box of the vortex, the box alone of the shear wave). The runs with a patch must still meet the limits of their own checks (P1, P2, P3, P7), and their printed errors may not grow by more than a tenth.

**Added from my own reading of the code, before any run**

| | Case | Passes when |
|---|---|---|
| T10 | README says the card is used when `device=cpu` is left out; the programs' default is `cpu`, and any other word, also a misspelt one, means the card | README and programs say the same; an unknown device is refused |
| T11 | a run over the hump started without `slim` and `soft` | the stored settings name the values used, 0.02 and 1 |

## Readings, 12:10

| Rule | Reading | |
|---|---|---|
| T1 | the repository's own reader on the stored run `h300qw40`: leaves 0.665, returns 1.108, length 0.443, both halves 0.443; `h300qw` 0.667, 1.128, 0.461. Runs without patches (`w300`, `k600`, `s200`): same text as before | met |
| T2 | the reviewer's case, inner top at the highest place allowed: off by 3e-16 after 1 step and by 7e-6 after 20 (allowed 1e-4); one layer higher is refused (`t2.jl`) | met |
| T3 | the reviewer's `slipwall.jl`: box after 20 steps 0.048 % (allowed 0.05), patch after one step 0.003 % (allowed 0.01) | met |
| T4 | README's example with the defaults, 4 chords: both sets of random numbers hold. A run made to fail (`U=0.45`) ends with exit code 1 | met |
| T6 | all 15 inputs refused, each by name (`results/new2/done.txt`) | met |
| T7 | from the particles, after 4 steps: box and patch alike to 7e-11. The reviewer's `force.jl`, which reads the table: 0.875 and 0.937, as the correction above expects (n - 1/2 and n - 1/4) | met |
| T8 | plane shear and vortex: the printed text of both programs is the same, with and without patches; uniform stream 1.1e-15 (main 1.2e-15), P7 0.0022 (0.0022) | met |
| T9 | the reviewer's case (whole box, -1.1 to 1.9): largest difference at the five places 0.0019 thousandths (allowed 0.01) | met |
| T10 | README and programs say the same: the processor, unless `device=cuda`; `device=crad` refused | met |
| T11 | the stored settings of a run without `slim` and `soft`: 0.02 and 1 | met |

**An error of mine with T9.** I first ran it on the short box of the public test (-0.2 to 1.5) instead of the reviewer's whole box: 0.073 thousandths at 0.4, over the limit (`results/t9.txt`). The repair gives the stream in two columns at the inflow instead of one, and so does the reviewer's own cure. In the short box the inflow stands 0.2 chords ahead of the hump, and there one cell matters: the published program itself changes by 0.089 thousandths at 0.4 (1.4 %) when its box begins one cell earlier, and the repaired program begun one cell earlier is back within 0.021 of it (`t9_cause.sh`, `results/t9_cause.txt`). So the difference is the place of the inflow. Consequence for users: begin the box well ahead of the place of interest; the README says so.

The README also said until today that the length of the separated zone is 4.5 % short; it is 1.8 % long. Corrected in the README, in `studies/lbm_hump_20261229/PLAN.md` and in `studies/lbm_section_20261231/REPORT.md`.

**Not treated:** the mark of the inflow over its first five columns (finding 7). The README names it. The large hump runs of the study were made with the program before these repairs; one repeat on the card with the repaired program is owed.

**T5, 13:25: one planted fault was not seen.** `mean_shear_wrong` (the stored mean of u w taken as u v, a fault of my own beside the reviewer's seven) passed all 15 checks: nothing read the stored means. New check P18 in `checks/test_wall.jl`: the eight means over the span and the wall friction against sums worked out in the check; 0 difference on the right code. I had also left out the reviewer's seventh fault, half the viscosity. Both, and the unchanged code, run again with `faults2.sh`.

**T5 met, 13:53** (`results/faults.txt`, runs of 12:06 to 13:53). Each of the seven faults of the review and my three more makes one check fail, and the unchanged code passes all: friction doubled P11, friction reversed P11, shear of the eddies reversed P14, fourth moment reversed P16, friction reversed in the box P12, pressure of the law reversed P17, stress in a patch twice P2, wave of the inflow reversed P15, stored mean of the shear P18 (not seen before P18 existed), half the viscosity P13 and P2. None of them touches the collision check, as it should be: that compares one step without walls.
**14:10.** P18 committed on `box-repairs` (3ee51ef); the repository's test file passes with it (`results/test_file_p18.txt`).

## Review S, 2027-01-02 14:08:53 true time: accept with changes

Report: `memory/project_docs/_records/2027-01-01_reviews/REVIEW_S.md`. Worked in with `apply_review_s.jl` (29 places): three checks that were missing (P19 the extra friction of `law=1` acting on the stream; P20 the slope across the span at the edge of a patch; P21 the mixing length above the cells at the wall), the three old lines of the hump study, `sgs=given` of the channel, the price and reach of `slim` and `soft`, the uncertainty beside +1.8 %, the mark at the inflow, and the small points of finding 8 (a size of 0 or less and a wrong list of planes are refused by name; a block that is not a whole number of steps is told).

Rules, written before the runs:
- **T12** Each of the reviewer's three unseen faults (extra friction reversed, slope across the span reversed, mixing switched off above the wall cells) is now seen; the unchanged code passes all checks.
- **T13** One short run over the hump with a patch and `law=1`, without random eddies, on the processor and on the card (32 bits both): means of speed in the last block within 1e-4 of the stream's speed, friction within 1e-3 of its largest value.
- **T14** The whole test file passes.

Noted from the review, harmless: 0.47 % of the stream's speed at the front of a patch after 20 steps in `results/reviewer_slipwall.txt` belongs to that test's own box, which repeats along its length with a jump of speed at the seam; the box without a patch shows 0.33 to 0.55 % there. With inflow and outflow the ends stay below 0.07 %. The message of commit 6784183 says friction and pressure are read from the finest cells; only the friction is, the pressure still comes from the coarse box.

**Readings of T12 and T14, 2 January 2027.** T12 met (`results/faults_s.txt`, ended 15:18:54 machine clock): unchanged code 15 checks met, none missed; extra friction reversed: P19 missed; slope across the span reversed: P20 missed; mixing off
above the wall cells: P21 missed; the other 14 met each time. T14 met (`results/test_s.txt`, ended 15:35:50): 31 of 31, 15 min 37 s. T13 waits for the card.

**T13 is missed, read 16:04, 2 January, machine clock** (`results/card_s.txt`): on the processor and on the card the speeds lie up to 1.1e-4 (box) and 1.3e-4 (patch) of the stream apart, limit 1e-4; the friction 9.0e-5 and 1.1e-4 of its largest, limit 1e-3, is met.
- **Looked for the cause** (`t13_cause.jl`, `results/t13_cause.txt`). Rounding is not it: the processor started with all speeds shifted by 1.25e-7 ends within 1e-6 of itself. The differences are largest sideways, where nothing but the starting noise makes a speed, and fade from block to block.
- **The starting noise** was drawn from Julia's common generator after seeding it. On the card other work draws from the same generator in between, so the same seed gives another noise. The processor with another seed lies 1.9e-4 to 2.9e-4 from itself in the third and second block: as far as the card, or two to three times as far.
- **Changed:** `hump.jl` gives the box and its patches a generator of their own (`own_noise.jl`). On the processor the numbers are the same as before.
- **Rule T13b, written before the run:** the same short run again on both, with the limits of T13 unchanged (speeds 1e-4 of the stream, friction 1e-3 of its largest). In addition the processor's run must repeat the earlier one of the processor to the last bit. If T13b is missed, the noise was not the whole cause and the search goes on.

**T13b is met, read 16:11, 2 January, machine clock** (`results/card_s2.txt`): speeds on the processor and on the card at most 9.3e-6 (box) and 9.7e-6 (patch) of the stream apart, limit 1e-4; friction 6.7e-6 and 6.0e-6 of its largest, limit 1e-3. Sideways, where the noise showed, 8.9e-8 and 4.0e-8 instead of 1.1e-4 and 1.3e-4. The processor's run repeats the earlier one to the last bit. The starting noise was the whole cause.
