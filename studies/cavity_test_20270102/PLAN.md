# A small settled cavity in the automatic tests (plan item CAV-1)

Written 2027-01-02 14:13 Madrid, after the trial that found a settled case, before the fault runs.

**Trial** (`results/trial.txt`): the test's own small mesh (NACA 0012, 64 x 24 x 40, 4 degrees, Re 3 million, Spalart-Allmaras), cavitation number 1.30, the settings of the page `naca66mod_9pc_sheet`. From the flow without vapour it settles in 92 + 15 + 9 steps, 189 s on a loaded computer, to 7e-10 of the start's imbalance: sheet (more than a tenth of vapour in some cell above the place) to 0.10824 chord, vapour volume 3.1552e-5 chord squared, lift 0.437203, drag 0.0124036. The mesh is coarse (four cells along the sheet): this is a check that the program still gives the same answer, **no statement about water**.

**The test:** the same run from nothing, then: settled below 1e-9; length within 1 %; vapour volume within 1 %; lift within 2e-4; drag within 2e-5; the sheet begins behind the nose, on the upper side.

**Can it fail? Rule, before the runs:** each of these planted changes, settled from the stored flow, must miss at least one of the five values: vapour formed 1.5 times faster; vapour destroyed 1.5 times faster; cavitation number 1.29; water 200 instead of 100 times as dense as its vapour; the smoothing of the vapour switch taken away. And the unchanged program must meet them all from the stored flow disturbed by 1 per thousand. A change that is not seen is named in the test's text.

**Standing rule for sections (from the error of 22 to 27 November, when a 12 % section stood for a 9 % one):** before any comparison with a tunnel, thickness, camber and the angle's reference line of the coordinates in use are read from the file and compared with the report's; the two numbers stand in the page's table.

## Read, 2 January 2027, 14:22 (`results/faults.txt`)

- **The unchanged program meets all five** from the disturbed flow, every printed digit the same (91 steps, 131 s).
- **Three of the five planted changes are seen:** vapour formed 1.5 times faster (length +3.8 %, vapour +15 %, lift, drag), destroyed 1.5 times faster (length -8.6 %, vapour -9 %, lift, drag), cavitation number 1.29 (length +3.5 %, vapour +25 %).
- **Two are not, so the rule is missed as written.**
  - Water 200 times as dense as its vapour instead of 100: length +0.05 %, vapour +0.12 %, lift +4e-5. All inside the limits.
  - The smoothing of the vapour switch taken away: the same answer to all printed digits. On this small cavity it changes the way to the answer, not the answer.
- **What I did:** the limit on the vapour volume is tightened from 1 % to 0.05 % of 3.15516e-5. With the printed values the unchanged program passes (1e-6 off) and the density change fails (0.12 %). The smoothing stays unseen by any limit; the test's text says so. My draft had claimed that the density change was seen; that sentence was written before the runs and is corrected.
- **14:31** The whole test file passes (6 sets, 25 checks; the new one 3 minutes on a loaded computer, `results/test_file.txt`). Committed on branch `cavity-test`, pushed to both remotes for GitHub's tests.
