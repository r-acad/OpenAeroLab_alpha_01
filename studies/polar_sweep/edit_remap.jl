include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
rep(joinpath(ARGS[1],"src","pbcav","mesh_remap.jl"),
"    function run(jA, jB)\n        je = ceil(Int, jB + w/2)\n        ln = log(h1); d = 0.0\n"=>
"    function run(jA, jB)                                        # `local`: these names are also the enclosing function's, and a shared one is boxed (30 times slower)\n        local je = ceil(Int, jB + w/2)\n        local ln = log(h1); local d = 0.0\n",
"    Eof(jA) = (jB = jB_of(jA); isnan(jB) ? NaN : run(jA, jB)[2])"=>"    Eof(jA) = (local jB = jB_of(jA); isnan(jB) ? NaN : run(jA, jB)[2])")
