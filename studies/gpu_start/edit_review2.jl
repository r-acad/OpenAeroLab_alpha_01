# the rest of edit_review.jl, which stopped at the missing gate
s=read(joinpath(@__DIR__,"edit_review.jl"),String);i=first(findfirst("rep(joinpath(S,\"gpu_precompile_workload.jl\")",s))
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const R=ARGS[1];const S=joinpath(R,"solvers","pbcav_s1030","src","pbcav","src");include_string(Main,s[i:end])
