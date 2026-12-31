# mk_mid.jl <a1> <set> [layer: turb|free] <section> <angle>...: requests of Amendment 4 (a lowered a1 between the published 0.275 and 0.31), batches of 4; model name m<1000 a1>, input inputs/m<...>.toml; appended to requests/list.txt
using Printf, TOML
const HERE = replace(abspath(@__DIR__), '\\' => '/'); a1, set, layer, sec = ARGS[1:4]; m = "m" * lpad(string(round(Int, 1e4*parse(Float64, a1))), 4, '0'); re = Dict("nlf0416" => "4.0e+06", "naca4412" => "3.0e+06")[sec]
s = read("inputs/griffin.toml", String); occursin("PB_SST_SEPARATION = \"griffin2026\"", s) || error("input"); write("inputs/$m.toml", replace(s, "PB_SST_SEPARATION = \"griffin2026\"" => "PB_SST_SEPARATION = \"$a1,-5e-4,0\""))
L = isfile("requests/list.txt") ? readlines("requests/list.txt") : String[]; k = count(l -> startswith(l, set*"_"), L)
for B in Iterators.partition(parse.(Float64, ARGS[5:end]), 4); global k += 1; r = "$(set)_$k"
    C = [(c = Dict{String,Any}("foil" => "$HERE/sections/$sec.dat", "alpha" => @sprintf("%.6f", a), "re" => re, "ncrit" => layer == "free" ? "9" : "0", "out" => @sprintf("%s/results/runs/%s_%s_%s_%05.2f.toml", HERE, sec, m, layer, a)); layer == "turb" && (c["trip"] = "0.01,0.01"); c) for a in B]
    open(f -> TOML.print(f, Dict("case" => C)), "requests/$r.toml", "w"); open(io -> println(io, "$r $m"), "requests/list.txt", "a"); println(r, " ", m, " ", B); end
