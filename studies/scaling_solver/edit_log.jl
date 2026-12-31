include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
const F=joinpath(@__DIR__,"STUDY_LOG.md")
rep(F,
"- On the solver's own matrices both agree with the serial solver to 3e-16 (`results/accuracy_1.txt`), and the first 53 steps of a run take the same number of\n  iterations; the number of steps to the end varies by chance (`results/steps_1_*.csv`)."=>
"- On the momentum matrices of one mesh both agree with the serial solver to 3e-16 (`results/accuracy_1.txt`; only its 1,152-cell lines use the split; pressure and\n  k/omega lines were not measured there). Two runs take nearly the same iterations a step: in the first 53 steps 11 differ, by one (`results/steps_1_*.csv`; this log\n  first said none). The number of steps to the end varies by chance.\n- Like every PCR it loses digits on a nearly singular line, where the serial solver does not (review, row margin 1e-8: 1.4e-9 to 2.8e-9 of the solution). Fine in a\n  preconditioner or a sweep whose residual is checked, not as a final answer.",
"| 593.0 s (beside tests) | 519.7 s, the same digits |"=>"| 593.0 s (beside tests; `../gpu_start/results/app_a.txt`) | 519.7 s, the same digits |",
"- The start on the mesh coarsened once (175,104 cells) diverged once and took 4 s a step"=>"- The start on the mesh coarsened once (175,104 cells) diverged twice (steps 31 and 66) and took 4 s a step",
"more than 100,000 cells now starts from its own coarsening: settled after 134 s. Meshes of up to 400,000 cells are not affected."=>
"more than 100,000 cells now starts from its own coarsening: the start settled after 134 s. Meshes of up to 400,000 cells are not affected.\n- The run after that start still ended NOT_REACHED at step 152 (1,442.6 s for the job): 14 steps refused because the k and omega solves did not reach their tolerance\n  (`results/fine_flap_nested_start.log`, `fine_flap_nested_rejections.csv`). Section 4 cures it.")
open(F,"a") do io
    write(io,replace("""

## 4. The k and omega solves on Fine: accelerated sweeps (`PBConfig.turb_accel`, set by the steady mode only)
- A solve that has used its first 50 line sweeps goes on with the same sweeps, their corrections combined to the least residual over the last 20 (truncated GCR).
  Within 50 sweeps the arithmetic is unchanged; every other caller is unchanged.
- On a hard constructed system (test): 195 plain sweeps, 20 accelerated. On 35 stored systems of a small mesh only 6 to 12 % fewer (review). Fine is what it is for.
- The first GPU version called a matrix routine that Julia 1.13 with CUDA 5.10 sends to the processor's library (`app_f`, failed; the app fell back to the plain
  package as designed). Now the solver's own kernels.
- **Fine with a flap, through the app (`app_g`, NACA 4412, 1 % flap, 4 degrees, Re 3e6, 700,416 cells): STEADY after 298 steps, no refused step, 175 accelerated solves.**
  Start 134.7 s, march 2,232 s, job 2,607 s with the GPU code's preparation. CL 1.199604, CD 0.0135781 (`results/fine_flap_steady*`). Standard (175,104 cells):
  1.204014, 0.0134090. The loads were at these six digits from about step 175 (1,222 s); the strict stop on the residuals took the rest. Picture `results/fine_flap.png`.
- Sharp Fine (127,232 cells, `app_s`): 137 s, 137 steps.

## 5. What still grows with the mesh: iterations a step
About 66 to 81 a step on the flap's Standard mesh, 150 rising to 330 on Fine. Test from one stored state on Fine, step 30 (`results/variants_2.txt`, `variants_3.txt`):
| momentum sweeps / pressure cycles / SIMPLEC factor | iterations a step | s a step |
|---|---|---|
| 1 / 1 / 0.95 (in use) | 154 | 4.6 to 5.2 |
| 2 / 1 / 0.95 | 130 | 4.7 |
| 10 / 1 / 0.95 | 128 | 10.6 |
| 10 / 4 / 0.95 (both nearly exact) | 129 | 14.6 |
| 1 / 1 / 0.99 | 134 | 4.05 |
| 2 / 1 / 0.99 | 121 | 4.4 |
| 10 / 4 / 0.99 | 119 | 13.6 |
| 2 / 1 / 0.999 | 343 | 12.0 |
| 1 / 1 / 0.8 | 518 | 15.2 |
Reading: with both inner solves nearly exact the count hardly falls, so the limit is the approximation of the pressure-velocity coupling itself (SIMPLEC's Schur
operator), not the sweeps or the multigrid. 0.99 would save 12 % here and lies next to a cliff (0.999): not adopted. Next: a better Schur approximation (a commutator
form that keeps convection and diffusion) or a multigrid over the coupled system; either must also work in 3D.

## 6. Independent review (23 Dec, read-only) and what was done
No error found in the numerics. Findings and fixes:
1. The refusal added to `gpu_lock.jl` (a process that asks for the lock it holds) broke Aero Lab: a second GPU case would have frozen the workbench server for three
   minutes. Now only a caller that says `once=true` (the low-speed worker) is refused; tested in `lowspeed_sweep.jl`.
2. The nested start could end a run when its own start had used up the time: now it falls back to the full mesh. The limits of time and steps, and a stop, count for the
   whole start. A nested start that was tried and not used is named in the receipt. Tested in `pbcav_steady_march.jl`.
3. This log's claims corrected above. 4. Fine is now read to its end (section 4).
5. A refusal by the coarsest pressure operator now ends a march as NOT_REACHED, not as an error. Texts that still named 700 cells corrected.
""","\r\n"=>"\n"))
end
