include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
rep(joinpath(ARGS[1],"tools","tests","pbcav_steady_march.jl"),"min_cells=0, nest_cells=1000, kw...)"=>"min_cells=0, nest_cells=c.m.nc ÷ 4 - 1, kw...)")
