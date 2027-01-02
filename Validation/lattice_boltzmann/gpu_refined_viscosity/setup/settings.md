# Settings

From the repository's folder (`work` is any empty folder):

```
julia Validation/lattice_boltzmann/gpu_moving_plate/setup/card_solver_cases.jl make work
julia --project=src -t 4 --check-bounds=no -O3 src/main.jl --case work/CASES/wave_one_size
julia --project=src -t 4 --check-bounds=no -O3 src/main.jl --case work/CASES/wave_default
julia --project=src -t 4 --check-bounds=no -O3 src/main.jl --case work/CASES/wave_physical
julia Validation/lattice_boltzmann/gpu_moving_plate/setup/card_solver_cases.jl read work tables
```

The first line writes the settings, the last reads the fields. On a processor set `CUDA_VISIBLE_DEVICES=-1` first; the runs take 3 to 17 minutes there. The values that matter:

| | |
|---|---|
| Lattice, collision | 27 directions (`d3q27`), `cumulant` |
| Channel | about 10 m long, 1 m wide (repeats sideways), 0.5 m high, slip walls above and below |
| Body | none; a small marker 0.5 m long that is not a wall only tells the program where to put the fine cells |
| Cells | 32 a metre (one size; in October also 64), 64 in the block and 32 elsewhere (two sizes) |
| Stream | 0.08 cells a step |
| Start | `gaussian_y`: 0.008 high, 0.125 m wide, in the middle of the width |
| Viscosity | 0.04 cells squared a step at 32 cells a metre |
| Eddy model, `svv_yz`, `svv_x`, `nu_sgs_background` | off |
| Steps | 800, whole fields written at 400 and 800 (`raw_state_dump_freq: 400`) |

The setting under test, in the same file:

```yaml
advanced:
  refinement:
    level_viscosity: "physical"   # without this line: "legacy", the faulty rule
```

Reading: for each place along the channel take the longest sine part of the speed over the width, A. Then viscosity = ln(A at 400 / A at 800) / (k² x 400) with k = 2 pi / 32, in units of the coarse cells.

The option is refused for the 39-direction lattice, for the thermal equation and on more than one card.
