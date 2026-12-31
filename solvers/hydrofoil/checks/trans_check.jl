# Check of the port's e^N reading (6 Dec 2026, cross-transfer plan item L2; cav_trans.jl): the transition stations read from a saved
# state's wall pressure, at the state's Reynolds number or at others given, for one or several Ncrit.
#   julia --startup-file=no --project=src trans_check.jl <tag> [re=<Re>[,<Re>...]] [ncrit=<N>[,<N>...]]
include(joinpath(@__DIR__, "..", "cav_lin.jl")); include(joinpath(@__DIR__, "..", "cav_trans.jl"))
using Printf
tag = ARGS[1]; kv = Dict{String,String}(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end])
S = deserialize(joinpath(RESULTS, tag, "state.jls")); G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); foreach(println, apply_options!(saved_options(S)))
res = haskey(kv, "re") ? parse.(Float64, split(kv["re"], ',')) : [S.par.Re]; ncs = parse.(Float64, split(get(kv, "ncrit", "9"), ','))
for re in res, nc in ncs
    P = deepcopy(S.par); P.Re = re; derive!(P); C = Cav(G, P); r = trans_read(C, S.q; ncrit=nc)
    @printf("%s: Re %.3g, Ncrit %.1f: upper %.4f (%s), lower %.4f (%s)%s\n", tag, re, nc, r.upper, r.how_upper, r.lower, r.how_lower, TRIP_ON[] ? @sprintf("; the state's trips %.4f / %.4f", TRIP_UPPER[], TRIP_LOWER[]) : "")
end
