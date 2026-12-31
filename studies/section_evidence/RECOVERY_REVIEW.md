# Independent review of the conditional saved-field test

**Accepted** as a separate, single robustness exercise under RECOVERY.md. Reviewed recover.jl, the original inputs and launcher, the low-speed worker, the native stop logic and the registered low() reader. The reviewer launched no jobs and made no new measurements.

The pinned solver distinguishes INCOMPLETE for the wall ceiling from STOPPED, REACHED, STEADY and a numerical refusal. The script requires the wall outcome, unspent steps, clean mesh gates, finite forces and positive drag. Keep the original result, log, raw registration and score intact. Use only its own freshly generated state_checkpoint.jls. Register the state and derived input before any launch. No substitute field or fresh cold start is authorized by this exercise.

The derived input retains the original solver settings, incidence, device selection, 3600 second ceiling and convergence limits. It requires the saved state, uses a new directory and spends at most the remaining steps. Launch through the existing pressure path with four Julia threads, single BLAS thread and the GPU lock. The worker verifies source, mesh, foil, flow settings and finite state arrays before loading. Its general importer allows small incidence changes, so the exact original path, file identity and unchanged input matter. The pseudo-time controller starts afresh.

Freeze the second raw record before reading it. The reader confirms the saved source path, common identity and combined step ceiling and calls the existing low() function. Report the two outcomes independently, including any failure. A successful saved-field attempt cannot qualify the original point or alter the original evidence pack. There is no further attempt.
