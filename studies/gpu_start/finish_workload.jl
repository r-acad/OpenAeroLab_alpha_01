include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const S=ARGS[1]
rep(joinpath(S,"gpu_precompile_workload.jl"),
"# Two tiny steady cases on the GPU with the settings Airfoil Lab sends: they are run while the GPU variant of the package is compiled.\ncapture(f)=CUDA.capture(f)\n\"The solver's graph hook, as compiled here.\"\nattach_graphs!()=PBCav.pb_graph_backend!(capture,CUDA.instantiate,CUDA.launch)\n"=>"""
# Two tiny steady cases on the GPU (a sharp trailing edge; a blunt one with a Gurney flap) with the settings Airfoil Lab sends. They run while the
# GPU variant of the package is compiled (PBCavNativeCache.jl), so that a job finds its GPU code ready. The results are thrown away. A kernel or a
# setting they do not reach is compiled by the job that needs it, as before.
_capture(f) = CUDA.capture(f)
"The solver's hook for recorded launches (mesh_faces.jl, PB_GRAPH), made here so that it is compiled with the package."
attach_graphs!() = PBCav.pb_graph_backend!(_capture, CUDA.instantiate, CUDA.launch)
""",
"    attach_graphs!()\n    try\n"=>"    PBCav.gpu_gate(\"compiling the solver for the GPU\")          # one owner of the GPU at a time; the caller holds the lock\n    attach_graphs!()\n    try\n",
"    r.nstep\nend\n"=>"    r.nstep\nend\n")
