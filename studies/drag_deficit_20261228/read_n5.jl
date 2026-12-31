# read_n5.jl: R2 of PLAN.md: drag of the runs with N = 5 against the measured drag at equal lift, beside the same runs with N = 9 (stall test set); output for results/n5.txt
using TOML, Printf, Statistics; const S = joinpath(@__DIR__, "..", "stall_test_set_20261227"); const N5 = ARGS[1]
const M = [split(l, ',') for l in eachline(joinpath(S, "measured_drag.csv")) if !startswith(l, "#") && !startswith(l, "section")]
function meas(sec, cl); P = sort([(parse(Float64, r[5]), parse(Float64, r[6])) for r in M if r[1] == sec && r[2] == "free"]); i = findlast(p -> p[1] <= cl, P); (i === nothing || i == length(P)) && return NaN; (x, y), (u, v) = P[i], P[i+1]; y + (v - y)*(cl - x)/(u - x); end
get1(f, sec) = isfile(f) ? (r = TOML.parsefile(f); (r["outcome"] == "STEADY", r["cl"], r["cd"], 100*(r["cd"]/meas(sec, r["cl"]) - 1))) : (false, NaN, NaN, NaN)
for (f, sec) in (("nlf0416", "nlf0416"), ("naca4412", "naca4412"), ("618", "naca633618")), m in ("plain", "griffin"); A = Float64[]; B = Float64[]; @printf("%-9s %-8s", f, m)
    for a in 4:2:8; n = get1(joinpath(S, "results", "runs_m", @sprintf("%s_%s_%05.2f.toml", f, m, a)), sec); q = get1(joinpath(N5, @sprintf("%s_%s_n5_%05.2f.toml", f, m, a)), sec)
        @printf(" | %d deg lift %.3f%s N9 %+.1f %% N5 %+.1f %%", a, q[2], q[1] ? "" : " NOT SETTLED", n[4], q[4]); n[1] && push!(A, n[4]); q[1] && push!(B, q[4]); end; @printf(" | mean N9 %+.1f N5 %+.1f\n", mean(A), mean(B)); end
