include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const F=joinpath(ARGS[1],"apps","airfoil_web","README.md")
rep(F,"to go ahead on the CPU, cancel it and clear **Run on GPU**.\n"=>"""
to go ahead on the CPU, cancel it and clear **Run on GPU**. The first GPU run
after an installation or an update of the solver also compiles the solver for
the GPU, about two minutes longer; later runs find it ready.
""",
"Its host-only precompile workload exercises"=>"Its host-only precompile workload (CPU runs and Create mesh) exercises",
"depots for reads; clearing that disposable cache only causes recompilation.\n"=>"""
depots for reads; clearing that disposable cache only causes recompilation.

A GPU run loads a second variant of the same package, with the same sources.
`gpu_code/Project.toml`, added to the load path of that process only, selects it
and switches on the GPU compiler's cache on disk. While Julia compiles this
variant it runs two tiny cases on the GPU, under the GPU lock, so that later
runs start without compiling the solver. Kernels the tiny cases do not reach
are compiled by the run that needs them. If the variant cannot be compiled, the
log says `PB GPU CODE: not prepared` and the run uses the plain package.
""",
"Each run still starts a fresh owned process and takes the existing GPU lock\nbefore CUDA initialization. Before use,"=>"Each job still starts a fresh owned process, which takes the existing GPU lock\nbefore it uses the GPU. Before use,")
