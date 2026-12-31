# The review's finding 1 (23 Dec 2026): refusing a second request of one process is for the solver's worker only; the workbench server asks for several runs.
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
const A=joinpath(ARGS[1],"apps","airfoil_web","src")
rep(joinpath(A,"gpu_lock.jl"),
"        occursin(\"; pid \$(getpid());\", h) && error("=>"        once && occursin(\"; pid \$(getpid());\", h) && error(",
"io::IO=stdout, max_wait::Real=default_max_wait())\n    owner"=>"io::IO=stdout, max_wait::Real=default_max_wait(), once::Bool=false)\n    owner",
"io=stdout, max_wait=default_max_wait()) -> GPULock"=>"io=stdout, max_wait=default_max_wait(), once=false) -> GPULock",
"process exits without calling `release!`.\"\"\""=>"process exits without calling `release!`. once=true is for a process that needs the lock only once: asking while it holds the\nlock itself is then an error instead of a wait for itself. The workbench server asks for several runs, so it waits.\"\"\"")
rep(joinpath(A,"lowspeed_native_loader.jl"),
"acquire!(\"the solver's GPU code, compiled once for this version, and the run that needs it\")"=>"acquire!(\"the solver's GPU code, compiled once for this version, and the run that needs it\"; once=true)",
"acquire!(what) : held"=>"acquire!(what; once=true) : held")
