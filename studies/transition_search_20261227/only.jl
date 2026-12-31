# only.jl <checkout> <testset>: only that testset of tools/tests/pbcav_transition.jl (a minute instead of three, while the march is worked on)
s = replace(read(joinpath(ARGS[1], "tools/tests/pbcav_transition.jl"), String), "\r\n" => "\n"); a = first(findfirst("@testset \"the predicted transition\" begin\n", s)); b = first(findfirst("@testset \"$(ARGS[2])\" begin\n", s))
n = findnext("\n@testset", s, b); c = n === nothing ? first(findlast("\nend", s)) : first(n)
ENV["SOLVER"] = joinpath(abspath(ARGS[1]), "solvers", "pbcav_s1030"); include_string(Main, s[1:a-1]*s[b:c], ARGS[2])
