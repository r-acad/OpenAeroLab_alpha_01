# The start on the coarsened mesh starts from a coarser one itself when it is large.   edit_nest.jl <repo>
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));rep(joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav","steady_march.jl"),
"opt=SteadyOptions(), min_cells=15_000, tol=1e-3) -> NamedTuple\n"=>"opt=SteadyOptions(), min_cells=15_000, nest_cells=100_000, tol=1e-3) -> NamedTuple\n",
"its own lifting start until CL and CD vary by less than `tol` over opt.load_window steps, and its state is prolonged. Returns\n(used, why, cells, steps, krylov, wall, CL, CD)."=>
"its own lifting start until CL and CD vary by less than `tol` over opt.load_window steps, and its state is prolonged. A coarsened mesh of more than\n`nest_cells` cells starts from its own coarsening in the same way (175,104 cells of a flapped section diverged once from the lifting start and took 4 s a\nstep; meshes of up to 4 nest_cells cells are not affected). Returns (used, why, cells, steps, krylov, wall, CL, CD, nested), nested the cells of that\ncoarser mesh or 0; steps, krylov and wall count both.",
"opt::SteadyOptions=SteadyOptions(), min_cells::Integer=15_000, tol::Real=1e-3, on_step"=>"opt::SteadyOptions=SteadyOptions(), min_cells::Integer=15_000, nest_cells::Integer=100_000, tol::Real=1e-3, on_step",
"wall=0.0, CL=NaN, CD=NaN) = (; used=false, why, cells, steps, krylov, wall, CL, CD)\n"=>"wall=0.0, CL=NaN, CD=NaN, nested=0) = (; used=false, why, cells, steps, krylov, wall, CL, CD, nested)\n",
"    mc = to_backend(be, build_faces(bk; backend=CPU(), baffle=cuts === nothing ? nothing : coarsen_cuts(cuts, ri, rj)));"=>
"    kc = cuts === nothing ? nothing : coarsen_cuts(cuts, ri, rj); mc = to_backend(be, build_faces(bk; backend=CPU(), baffle=kc));",
"    r = freeair_steady!(stc, mc, bcc, cfg, fs; opt=o, wall_cap, max_steps, vortex=pv,"=>
"    q = mc.nc > nest_cells ? steady_coarse_start!(stc, mc, bk, bcc, cfg, fs, pv; baffle=kc === nothing ? nothing : (; cuts=kc), work=wc, wall_cap=wall_cap/2,\n                                                  max_steps, steady_tol, turb_steady_tol, opt, min_cells, nest_cells, tol, on_step, stop_requested) : no(\"\")\n    r = freeair_steady!(stc, mc, bcc, cfg, fs; opt=o, wall_cap=wall_cap - q.wall, max_steps, vortex=pv,",
"    d = (cells=mc.nc, steps=r.nstep, krylov=r.steady.krylov, wall=r.wall, CL"=>"    d = (cells=mc.nc, nested=q.used ? q.cells : 0, steps=q.steps + r.nstep, krylov=q.krylov + r.steady.krylov, wall=q.wall + r.wall, CL",
"    @sprintf(\"PB STEADY START: from %d cells, %d steps,"=>"    @sprintf(\"PB STEADY START: from %d cells%s, %d steps,",
"CL %.6f, CD %.7f\", q.cells, q.steps,"=>"CL %.6f, CD %.7f\", q.cells, q.nested > 0 ? \" (these from \$(q.nested))\" : \"\", q.steps,")
