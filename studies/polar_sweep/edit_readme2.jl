include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));p=joinpath(ARGS[1],"apps","airfoil_web","README.md");s=replace(read(p,String),"\r\n"=>"\n")
i=first(findfirst("In a sweep, one process runs all angles",s));j=first(findfirst("The former acceleration switch",s))
rep(p,s[i:j-1]=>"""
In a sweep, one process runs all angles, so the solver is loaded and compiled
once. In the steady mode the first two angles start fresh. Each later one
starts from the straight line through the solutions of the two angles before
it, for steps of up to 4 degrees. If it does not reach a steady solution that
way, it is computed again from a fresh start and the first attempt's files go
to `trend_start` in the angle's folder. After an angle without a steady
solution the next two start fresh. The loads are those of single runs as long
as the steady flow is unique; close to the stall there can be more than one,
and a sweep then follows the angles before. After 20 minutes on the GPU a
sweep pauses for 90 seconds, so that other GPU jobs get a turn.

In the time march an angle starts from the previous one only if that one
passed its steady checks; `guarded_warm_start=false` offers any saved state.

""")
