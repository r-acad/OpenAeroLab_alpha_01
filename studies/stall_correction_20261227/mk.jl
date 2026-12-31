# mk.jl: the requests of PLAN.md, one file per batch (<set>_<number>), and list.txt "<request> <input>"; results go to results/runs/<section>_<model>_<layer>_<angle>.toml
using Printf, TOML
const HERE = replace(abspath(@__DIR__), '\\' => '/'); const RE = Dict("nlf0416" => "4.0e+06", "naca4412" => "3.0e+06")
name(sec, model, layer, a) = @sprintf("%s_%s_%s_%05.2f", sec, model, layer, a)
function one(sec, model, layer, a; re=RE[sec])
    c = Dict{String,Any}("foil" => "$HERE/sections/$sec.dat", "alpha" => @sprintf("%.6f", a), "re" => re, "ncrit" => layer == "free" ? "9" : "0", "out" => "$HERE/results/runs/$(name(sec, model, layer, a)).toml")
    layer == "turb" && (c["trip"] = "0.01,0.01"); c
end
SETS = [("A", "plain", [("nlf0416", "turb", 12.), ("naca4412", "free", 12.)]),                                   # S0 on the card
        ("B", "griffin", [("nlf0416", "turb", a) for a in (12., 14., 13., 11., 10., 8., 4.)]),                 # S2 (Amendment 3: past the top by sweeps)
        ("C", "griffin", [("naca4412", "turb", a) for a in (12., 14., 13., 11., 10., 8., 4., 15., 16.)]),
        ("D", "griffin", [("nlf0416", "free", a) for a in (12., 13., 14., 11., 8., 4., 15., 16.)]),
        ("D", "griffin", [("naca4412", "free", a) for a in (12., 13., 14., 11., 8., 4., 15., 16.)]),
        ("E", "plain", [("nlf0416", "turb", a) for a in (4., 8., 10., 13.)]), ("E", "plain", [("naca4412", "turb", a) for a in (4., 8., 10., 13.)]),
        ("E", "plain", [("nlf0416", "free", a) for a in (4., 8.)]), ("E", "plain", [("naca4412", "free", a) for a in (4., 8.)])]
n = Dict{String,Int}(); open("requests/list.txt", "w") do io
    for (set, model, C) in SETS, B in Iterators.partition(C, 5); k = n[set] = get(n, set, 0) + 1
        open(f -> TOML.print(f, Dict("case" => [one(s, model, l, a) for (s, l, a) in B])), "requests/$(set)_$k.toml", "w"); println(io, "$(set)_$k $model"); end
end
print(read("requests/list.txt", String)); println(sum(length(C) for (_, _, C) in SETS), " runs")
# W: Coles and Wadcock's point, NACA 4412 at 13.87 degrees and Re 1.52 million (NASA's turbulence modelling resource, 2DN44), turbulent from the nose as in NASA's runs
open("requests/list.txt", "a") do io
    for (k, model) in enumerate(("plain", "griffin")); c = one("naca4412", model, "turb", 13.87; re="1.52e+06"); c["out"] = "$HERE/results/runs/tmr4412_$(model)_turb_13.87.toml"
        open(f -> TOML.print(f, Dict("case" => [c])), "requests/W_$k.toml", "w"); println(io, "W_$k $model"); end
end
