include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const W=joinpath(ARGS[1],"apps","airfoil_web")
rep(joinpath(W,"src","backends","cfd_backend.jl"),
"                    startswith(line, \"POINT_DONE,\") && (point_code[] = something(tryparse(Int, line[12:end]), 1); break)\n"=>
"                    startswith(line, \"POINT_DONE,\") && (point_code[] = something(tryparse(Int, line[12:end]), 1); break)\n                    startswith(line, \"GPU_ACQUIRED,\") && (host.started = time())      # its turn on the GPU counts from here\n")
rep(joinpath(W,"static","index.html"),
"title=\"If the preceding angle fails steady checks, start the next point cold. Only applies to solvers that accept warm starts.\""=>
"title=\"If the preceding angle fails steady checks, start the next point cold. Applies to the compressible march and to the low-speed time march; the low-speed steady mode always starts from solved angles only.\"")
rep(joinpath(W,"README.md"),
"In a sweep, an angle starts from the previous one only if that one passed its\nsteady checks; `guarded_warm_start=false` offers any saved state.\n"=>"""
In a sweep, one process runs all angles, so the solver is loaded and compiled
once. In the steady mode the first two angles start fresh; each later one
starts from the straight line through the solutions of the two angles before
it, for steps of up to 4 degrees. If an angle does not reach a steady solution
that way it is computed again from a fresh start, and so are the two after an
angle without a steady solution. The loads are those of single runs. In the
time march an angle starts from the previous one only if that one passed its
steady checks; `guarded_warm_start=false` offers any saved state.
""",
"In a compatible CFD sweep, **Reuse only qualified steady solutions** permits"=>"In a compressible sweep, or a low-speed sweep with the time march,\n**Reuse only qualified steady solutions** permits")
