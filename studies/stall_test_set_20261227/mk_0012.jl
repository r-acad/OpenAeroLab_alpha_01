# mk_0012.jl: the NACA 0012's requests again (27 Dec: laminar to the grit at 5 % on both sides broke up at 8 to 19 deg): the upper side turbulent from where the panel method finds natural transition
# at that angle (results/jx/0012_transition.txt, Ncrit 9), 5 % at most; the lower side from 5 %. The same stations for all candidates. Q_7, Q_8, R_7, R_8 are rewritten in place; U_1, U_2 repeat the default.
using TOML, Printf
tr = Dict(parse(Float64, m[1]) => min(0.05, parse(Float64, m[2])) for m in (match(r"^\s+([\d.]+) cl \S+ upper (\S+) lower", l) for l in eachline("results/jx/0012_transition.txt")) if m !== nothing)
for (old, new) in (("Q_7", "Q_7"), ("Q_8", "Q_8"), ("R_7", "R_7"), ("R_8", "R_8"), ("P_7", "U_1"), ("P_8", "U_2"))
    d = TOML.parsefile("requests/$old.toml"); for c in d["case"]; occursin("0012_", c["out"]) || error(old); isfile(c["out"]) && error("done: "*c["out"]); c["trip"] = @sprintf("%.5f,0.05", tr[parse(Float64, c["alpha"])]); end
    open(f -> TOML.print(f, d), "requests/$new.toml", "w"); println(new, " ", [(c["alpha"], c["trip"], basename(c["out"])) for c in d["case"]])
end
open(io -> (println(io, "U_1 plain"); println(io, "U_2 plain")), "requests/list.txt", "a")
