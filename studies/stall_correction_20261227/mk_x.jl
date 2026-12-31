# mk_x.jl: rule L1 of the test set: the default's two smooth-surface tops were the last angle run (16 deg); 17 and 18 deg here, set X
using TOML, Printf
const HERE = replace(abspath(@__DIR__), '\\' => '/')
C = [Dict{String,Any}("foil" => "$HERE/sections/$s.dat", "alpha" => @sprintf("%.6f", a), "re" => re, "ncrit" => "9", "out" => @sprintf("%s/results/runs/%s_plain_free_%05.2f.toml", HERE, s, a)) for (s, re) in (("nlf0416", "4.0e+06"), ("naca4412", "3.0e+06")) for a in (17., 18.)]
open(f -> TOML.print(f, Dict("case" => C)), "requests/X_1.toml", "w"); open(io -> println(io, "X_1 plain"), "requests/list.txt", "a")
