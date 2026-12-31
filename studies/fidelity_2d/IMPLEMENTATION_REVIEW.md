# Independent 2D implementation review

**Accepted for the scoped staged installation, subject to the reporting limits below.** Independent Codex review of the staged Airfoil Lab integration, solver_fidelity.jl, controls1.out, freeze.jl and both measurement driver versions. Source and existing records only. No new job or measurement by the reviewer.

## Implementation

- The JXfoil route preserves the natural solver unless explicitly prescribed. Both requested fractions are checked, independent angles use solve_coupled_case_viscal and errors cannot trigger an alternate natural solve. The comparison UI separates natural and prescribed JXfoil, reports achieved transition and retains late-transition warnings. The transfer uses the nominal DAT import, its unit-chord normalization, the selected angle and Reynolds number, Ncrit 9, zero Mach and the two requested strips. This transfer need not reproduce the raw coordinates of an already deflected profile exactly. The archived replay uses the original pinned profiles directly.
- The XFOIL reader requires 240 finite two-column records and a viable geometric nose and trailing edges before accepting the target output. The original matching polar, normal-exit and bounded second-attempt checks remain. The pressure diagnostic uses sorted distinct samples, overlap-only linear integration, the agreed normal projection and the stated review band. It labels reconstructed panels and avoids pairing recorded transient pressure with time means.
- Guarded CFD continuation is opt-in. The new selector rejects missing or empty checkpoints, nonfinite loads, nonpositive drag, unqualified status and transient results. Exceptions reset the guarded sequence. The first explicitly requested checked start, worker acceptance checks and Newton cold behavior remain separate. The continuation label describes an offer, with no assurance a worker accepted it.
- controls1.out reports 52 pressure checks, 9 pressure-file integrity checks, 16 two-face and failed-angle checks and 18 guarded continuation checks passed. These include manufactured evidence and a failing solver double. They establish software behavior within the tested scope.

## Registration and reading

study1 stopped on the executable-path assertion before the measurement loop. The saved study1 and study2 manifests differ only at measure.jl. Comparing measure_b1.jl with measure.jl shows startup messages, samefile and executable digest checks and an explicit catalog identity check. Cases, solver calls, filtering, scoring and tolerances are unchanged. This is an infrastructure repair. freeze2.out records study2.sha256 as b6ed0c99f3aa3d78dfc9894b2ad9ba1449d9622ba4ff7b11dc851151e3d557cb.

1. The JXfoil station minimum has its own coarse completeness guard of three stations and x spanning below 0.2 to above 0.8 on each side. The stricter eight-sample, endpoint and gap checks apply to the reconstructed panels, which can include inviscid fill. Audit saved boundary_layer coordinates and velocities separately before claiming native viscous coverage. Do not equate panel minima with the station minima used for replay.
2. The replay's parity field measures numerical closeness of finite loads and station minimum, independently of eligibility. Report usability alongside parity, including each failure or caution. A numerical match does not establish a usable or physically validated result.
3. If an XFOIL row has retained pressure but is otherwise unqualified, the driver's panel count can include the common nose twice. Use source CPWR count or subtract the shared nose once when reporting nodes. The count does not affect the scoring. Per-grit usable sets and the common three-method set are distinct comparison bases.

No amendment to previous empirical, two-phase or publication decisions is implied.
