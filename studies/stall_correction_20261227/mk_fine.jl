# mk_fine.jl <section>:<turb|free>:<model>:<angle>,<angle>... ...: S4's requests on the Fine mesh, one batch per argument: requests/F_<n>.toml and requests/list_fine.txt; results results/runs/<section>_<model>fine_<layer>_<angle>.toml
using Printf, TOML
const HERE = replace(abspath(@__DIR__), '\\' => '/'); const RE = Dict("nlf0416" => "4.0e+06", "naca4412" => "3.0e+06"); old = isfile("requests/list_fine.txt") ? countlines("requests/list_fine.txt") : 0
open("requests/list_fine.txt", "a") do io; for (k, arg) in enumerate(ARGS); s, l, m, A = split(arg, ':'); n = "F_$(old + k)"
    C = [begin c = Dict{String,Any}("foil" => "$HERE/sections/$s.dat", "alpha" => @sprintf("%.6f", parse(Float64, a)), "re" => RE[s], "ncrit" => l == "free" ? "9" : "0", "out" => "$HERE/results/runs/$(@sprintf("%s_%sfine_%s_%05.2f", s, m, l, parse(Float64, a))).toml"); l == "turb" && (c["trip"] = "0.01,0.01"); c end for a in split(A, ',')]
    open(f -> TOML.print(f, Dict("case" => C)), "requests/$n.toml", "w"); println(io, "$n $(m)_fine"); end; end
print(read("requests/list_fine.txt", String))
