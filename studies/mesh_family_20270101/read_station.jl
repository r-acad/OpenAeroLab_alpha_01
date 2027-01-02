# read_station.jl <public copy> <private root for caches> : the stations of transition that a stored surface pressure asks for, with the solver's own function (read_transition!), from results/<case>/<level>.surface.csv. No run.
# First on runs whose readings the program printed, then on S6g.
ENV["LUDWIG_PRIVATE_ROOT"] = ARGS[2]; filter!(p -> p != "@v#.#", LOAD_PATH); const A = joinpath(ARGS[1], "apps", "airfoil_web", "src"); using TOML, Printf
include(joinpath(A, "gpu_lock.jl")); include(joinpath(A, "lowspeed_native_loader.jl")); const P = AirfoilLowSpeedNative.load_native(joinpath(ARGS[1], "solvers", "pbcav_s1030"); gpu=false).native
function stations(case, level, re, ncrit; friction=false, now=nothing)
    L = readlines(joinpath(@__DIR__, "results", case, level * ".surface.csv")); H = split(L[1], ','); col(n) = (j = findfirst(==(n), H); [parse(Float64, split(l, ',')[j]) for l in L[2:end]])
    x, y, ds, cp, cf = col.(("x", "y", "ds", "Cp", "Cf")); S = [0.0; cumsum(ds)]; n = length(x); X = [1.0; [(x[i] * ds[i+1] + x[i+1] * ds[i]) / (ds[i] + ds[i+1]) for i in 1:n-1]; 1.0]
    t = ccall(:jl_new_struct_uninit, Any, (Any,), P.Transition); t.ncrit = ncrit; t.S = S; t.x = X; t.up = P.Station(S[end]); t.lo = P.Station(S[1])
    now === nothing || (t.up.s = P.station_of(t, now[1], 1); t.lo.s = P.station_of(t, now[2], -1))
    P.read_transition!(t, cp, re, friction ? cf : nothing); at(s) = (k = clamp(searchsortedlast(S, s), 1, n); X[k] + (X[k+1] - X[k]) * (s - S[k]) / (S[k+1] - S[k]))
    (upper=at(t.up.r), how_upper=t.up.how, sep_upper=at(t.up.sep), lower=at(t.lo.r), how_lower=t.lo.how, sep_lower=at(t.lo.sep))
end
for (case, level, now, known) in (("S6_z1", "m", (.431458, .9), "printed 0.431268 (amplification) 0.900000 (limit)"), ("S6_z1", "z1", (.430250, .9), "printed 0.430173 0.900000"), ("S6_z1_f", "f", (.375884, .855841), "printed 0.375922 (amplification) 0.860157 (separation), friction read"), ("S10_z1", "m", (.011321, .887171), "-"), ("S6g_z1", "m", (.3759, .8558), "the question"))
    for fr in (false, true); q = stations(case, level, 1e6, 9.0; friction=fr, now); @printf("%-8s %-3s friction %-5s: upper %.4f (%s, separated at %.4f)  lower %.4f (%s, separated at %.4f)   %s\n", case, level, fr, q.upper, q.how_upper, q.sep_upper, q.lower, q.how_lower, q.sep_lower, known); end
end
