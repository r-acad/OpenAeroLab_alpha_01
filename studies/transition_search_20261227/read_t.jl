# read_t.jl: the runs of the repaired search (results/runs) against the stored ones (cases.toml), rules T1 to T3 of PLAN.md
using TOML, Printf
const H = @__DIR__; C = TOML.parsefile(joinpath(H, "cases.toml")); tot = [0, 0]
for k in sort(collect(keys(C)))
    c = C[k]; f = joinpath(H, "results", get(ARGS, 1, "."), "runs", k*".toml"); isfile(f) || (println(k, " missing"); continue); r = TOML.parsefile(f); a, b = c["transition"], r["transition"]
    c["set"] == "T3" && (tot .+= (c["steps"], r["steps"]))
    println(@sprintf("%-22s %-10s -> %-10s steps %4d -> %4d  %4.0f -> %4.0f s  cd %.9f -> %.9f %+.3f %%  upper %.4f -> %.4f (reads %.4f)  lower %.4f -> %.4f (reads %.4f) moves %d -> %d refused %s %s", k, c["outcome"], r["outcome"], c["steps"], r["steps"],
        c["seconds"], r["seconds"], c["cd"], r["cd"], 100*(r["cd"]/c["cd"] - 1), a["upper"], b["upper"], b["upper_reading"], a["lower"], b["lower"], b["lower_reading"], a["moves"], b["moves"], b["upper_refused"], b["lower_refused"]))
end
println("T3 steps together ", tot, " ratio ", tot[2]/tot[1])
