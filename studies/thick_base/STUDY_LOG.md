# Thick trailing edges on Airfoil Lab's low-speed C+H mesh (24 Dec 2026)

**Question.** The app refused sections with a thick rear edge ("Automatic C+H mesh quality checks failed"). From which thickness, why, and what removes the limit?

**Cause.** The refusal is the app worker's own check of neighbouring cell lengths (`src/cmesh/cmesh_quality_metrics.jl`, limit 1.2), not the solver's. Along the wake cut the
cells of the Standard mesh grow by 1.197 a cell with 64 cells; the re-spacing across a thick base adds to that. Largest ratio of the re-spaced wake line
(`base_mesh.jl`, `results/`; NACA 0012 opened linearly):

| base, chords | 64 cells (before) | 72 cells (now) | 80 cells |
|---|---|---|---|
| 0.0025 | 1.1992 | | |
| 0.006 | 1.1995 | | |
| 0.007 | 1.1998 | | |
| 0.008 | **1.2005** | | |
| 0.010 | **1.2016** | see `wake72_0.01,0.0125.txt` | 1.1534 |
| 0.020 | **1.2073** | 1.1790 | 1.1571 |
| 0.0299 | **1.2131** (at 0.03) | 1.1834 | 1.1607 |

So the limit was about 0.75 % of the chord, not 2 % as first thought. The solver's own checks refuse none of these meshes.

**Change.** `lowspeed_ch_backend.jl`: a base above 0.006 chords gets 72 cells along the wake (`LOWSPEED_CH_THICK_BASE`, `LOWSPEED_CH_THICK_WAKE`). Thinner bases keep their mesh node for
node. The next limit is the app's 256 cells per half base, at about 3 % of the chord. Tests: `tools/tests/rans_acceleration.jl`.


## Flow runs through the app (24 Dec, `scaling_solver/results/app_c24_base.txt`)
NACA 0012 opened linearly (`scaling_solver/inputs/naca0012_base1.dat`, `naca0012_base2.dat`), 4 degrees, Re 3e6, Standard, RTX 3080. The app refused both before.
| base, chords | outcome | steps | CL | CD | whole job, program start included |
|---|---|---|---|---|---|
| 0.01 (221,568 cells) | STEADY | 195 | 0.452603 | 0.0098168 | 485.5 s |
| 0.02 | STEADY | 276 | 0.459870 | 0.0106795 | 551.1 s |
Picture: `results/figures/base_c24.png` (`base_picture.jl`): two trapped eddies behind each edge. No measurement was compared; the test suite and other jobs shared the machine, so the times are upper values.
A steady mode with a step floor does not show whether such an edge sheds vortices.
