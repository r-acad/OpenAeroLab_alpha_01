# mk_m.jl: the sweeps of Amendment 1 -> requests_m/<case>_<model>.toml
using TOML, Printf
const HERE = replace(abspath(@__DIR__), '\\' => '/'); const S = replace(HERE, "stall_test_set_20261227" => "stall_correction_20261227")
tr = Dict(parse(Float64, m[1]) => min(0.05, parse(Float64, m[2])) for m in (match(r"^\s+([\d.]+) cl \S+ upper (\S+) lower", l) for l in eachline("results/jx/0012_transition.txt")) if m !== nothing); println(sort(collect(tr)))
function at(a); haskey(tr, a) && return tr[a]; k = sort(collect(keys(tr))); a > k[end] && return tr[k[end]]; lo = maximum(x for x in k if x < a); hi = minimum(x for x in k if x > a); exp(log(tr[lo]) + (a - lo)/(hi - lo)*(log(tr[hi]) - log(tr[lo]))); end
const U = [4., 6., 8., 10., (11.:17.)...]
const CASES = Dict("s814" => ("$HERE/sections/s814.dat", "1.5e+06", U), "s805" => ("$HERE/sections/s805.dat", "1.0e+06", U), "618" => ("$HERE/sections/naca633618.dat", "1.5e+06", U), "0012" => ("$HERE/sections/naca0012.dat", "6.0e+06", [8., 10., 12., (14.:20.)...]),
    "nlf0416" => ("$S/sections/nlf0416.dat", "", [U; 18.]), "naca4412" => ("$S/sections/naca4412.dat", "", [U; 18.]))
for (id, (foil, re, al)) in CASES, (model, sep) in ("plain" => "off", "griffin" => "griffin2026", "m2900" => "0.29,-5e-4,0")
    isfile(foil) || error(foil); re == "" && (re = TOML.parsefile("$S/requests/" * first(f for f in readdir("$S/requests") if endswith(f, ".toml") && occursin("$(id)_m2900_free", read("$S/requests/$f", String))))["case"][1]["re"])
    trip = id == "0012" ? [@sprintf("%.5f,0.05", at(a)) for a in al] : fill("", length(al))
    open(f -> TOML.print(f, Dict("name" => "$(id)_$model", "out" => "$HERE/results/runs_m", "foil" => foil, "re" => re, "ncrit" => id == "0012" ? "0" : "9", "separation" => sep, "alpha" => al, "trip" => trip)), "requests_m/$(id)_$model.toml", "w")
end
