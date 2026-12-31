# moving.jl <checkout>: only the testset "moving the stations" of tools/tests/pbcav_transition.jl (seconds instead of minutes, while the search is worked on)
s = replace(read(joinpath(ARGS[1], "tools/tests/pbcav_transition.jl"), String), "\r\n" => "\n"); a = findfirst("@testset \"the predicted transition\" begin\n", s); b = findfirst("@testset \"moving the stations\" begin\n", s); c = findnext("\nend\n", s, last(b))
ENV["SOLVER"] = joinpath(abspath(ARGS[1]), "solvers", "pbcav_s1030"); include_string(Main, s[1:first(a)-1]*s[first(b):last(c)], "moving")
