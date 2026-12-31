# The review's findings 2, 5, 6, 8, 9 (23 Dec 2026): the start's limits count for the whole start, a refused nested start says so, texts.
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
const P=joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav")
rep(joinpath(P,"steady_march.jl"),
"\"The pressure hierarchy's refusal of a pivot, which ends a march as :NOT_REACHED (pbcav_run!'s rule); any other error is passed on.\"\n_mg_refusal(e) = e isa ArgumentError && occursin(\"pivot\", e.msg) && occursin(\"refused\", e.msg)"=>
"\"The pressure hierarchy's refusal of a pivot (pbcav_run!'s rule) or of its coarsest operator, which ends a march as :NOT_REACHED; any other error is passed on.\"\n_mg_refusal(e) = e isa ArgumentError && occursin(\"refused\", e.msg) && (occursin(\"pivot\", e.msg) || occursin(\"mg_refresh!: the coarsest\", e.msg))",
"starts from its own coarsening in the same way (175,104 cells of a flapped section diverged once from the lifting start and took 4 s a\nstep;"=>
"starts from its own coarsening in the same way (175,104 cells of a flapped section diverged twice from the lifting start and took 4 s a\nstep;",
"Returns (used, why, cells, steps, krylov, wall, CL, CD, nested), nested the cells of that\ncoarser mesh or 0; steps, krylov and wall count both."=>
"Returns (used, why, cells, steps, krylov, wall, CL, CD, nested, nested_why), nested the cells of that\ncoarser mesh or 0, nested_why the reason when that start was tried and not used; steps, krylov and wall count both, and so do the two limits.",
"no(why; cells=0, steps=0, krylov=0, wall=0.0, CL=NaN, CD=NaN, nested=0) = (; used=false, why, cells, steps, krylov, wall, CL, CD, nested)"=>
"no(why; cells=0, steps=0, krylov=0, wall=0.0, CL=NaN, CD=NaN, nested=0, nested_why=\"\") = (; used=false, why, cells, steps, krylov, wall, CL, CD, nested, nested_why)",
"tol, on_step, stop_requested) : no(\"\")\n    r = freeair_steady!(stc, mc, bcc, cfg, fs; opt=o, wall_cap=wall_cap - q.wall, max_steps, vortex=pv,"=>
"tol, on_step, stop_requested) : no(\"\")\n    e = (cells=mc.nc, nested=q.used ? q.cells : 0, nested_why=q.why, steps=q.steps, krylov=q.krylov, wall=q.wall)\n    stop_requested !== nothing && stop_requested(stc) && return no(\"stopped\"; e...)\n    (q.wall < wall_cap && q.steps < max_steps) || return no(\"its own start from a coarser mesh used up the time or the steps\"; e...)\n    r = freeair_steady!(stc, mc, bcc, cfg, fs; opt=o, wall_cap=wall_cap - q.wall, max_steps=max_steps - q.steps, vortex=pv,",
"    d = (cells=mc.nc, nested=q.used ? q.cells : 0, steps=q.steps + r.nstep, krylov=q.krylov + r.steady.krylov, wall=q.wall + r.wall, CL=r.loads.CL, CD=r.loads.CD)"=>
"    d = (; e..., steps=q.steps + r.nstep, krylov=q.krylov + r.steady.krylov, wall=q.wall + r.wall, CL=r.loads.CL, CD=r.loads.CD)",
"q.nested > 0 ? \" (these from \$(q.nested))\" : \"\", q.steps"=>"q.nested > 0 ? \" (these from \$(q.nested))\" : isempty(q.nested_why) ? \"\" : \" (their own start from a coarser mesh was not used: \$(q.nested_why))\", q.steps",
"    \"PB_DT and the step tolerances hold in the closing steps\""=>"    \"PB_DT and the step tolerances hold in the closing steps; k and omega solves that need more than turb_sweeps_max sweeps go on accelerated\"")
rep(joinpath(P,"knobs.jl"),"the multigrid needs 2 NJ <= 700)"=>"the multigrid needs 2 NJ <= 2048)")
rep(joinpath(P,"linsolve_mg.jl"),"Float64 inverse up to about 700 cells (decision P0a-3), and the"=>"Float64 inverse up to MG_COARSE_INVERSE_MAX cells (decision P0a-3), and the")
rep(joinpath(P,"mesh_remap.jl"),"2 NJ + NS = 524 against the limit 700);"=>"2 NJ + NS = 524 against the limit, 700 then);")
rep(joinpath(P,"linsolve_lines.jl"),
"# 2026): the workgroup PCR and the Float32 line copies, opt-in, at the end of this file.\n"=>
"# 2026): the workgroup PCR and the Float32 line copies, opt-in, at the end of this file. 23 Dec 2026: the PCR on long lines cut into parts (:pcr_split).\n",
"the line solves by `solver` (:thomas or :pcr) and in the family's"=>"the line solves by `solver` (LINE_SOLVERS) and in the family's",
"while the part is loaded (`_pcr_row`), the others in shared memory. NM: at least the longest part, a power of two.\"\"\""=>
"while the part is loaded (`_pcr_row`), the others in shared memory. NM: at least the longest part, a power of two. Like every PCR it loses digits on a\nnearly singular line, where Thomas does not (row margin 1e-8: about 3e-9 of the solution): a part of a preconditioner or a sweep, not a final answer.\"\"\"")
