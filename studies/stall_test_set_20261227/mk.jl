# mk.jl <model input name> <set> <case> <angle>...: requests of PLAN.md in batches of 4 -> requests/<set>_<n>.toml and requests/list.txt "<request> <input>"; inputs are those of ../stall_correction_20261227/inputs
using Printf, TOML
const HERE = replace(abspath(@__DIR__), '\\' => '/'); model, set, id = ARGS[1:3]
const CASES = Dict("0012" => ("naca0012", "6.0e+06", "0.05,0.05"), "s814" => ("s814", "1.5e+06", ""), "s805" => ("s805", "1.0e+06", ""), "618" => ("naca633618", "1.5e+06", ""), "s814trip" => ("s814", "1.5e+06", "0.02,0.10"))
sec, re, trip = CASES[id]; L = isfile("requests/list.txt") ? readlines("requests/list.txt") : String[]; k = count(l -> startswith(l, set*"_"), L)
for B in Iterators.partition(parse.(Float64, ARGS[4:end]), 4); global k += 1; r = "$(set)_$k"
    C = [(c = Dict{String,Any}("foil" => "$HERE/sections/$sec.dat", "alpha" => @sprintf("%.6f", a), "re" => re, "ncrit" => trip == "" ? "9" : "0", "out" => @sprintf("%s/results/runs/%s_%s_%05.2f.toml", HERE, id, model, a)); trip == "" || (c["trip"] = trip); c) for a in B]
    open(f -> TOML.print(f, Dict("case" => C)), "requests/$r.toml", "w"); open(io -> println(io, "$r $model"), "requests/list.txt", "a"); println(r, " ", id, " ", model, " ", B); end
