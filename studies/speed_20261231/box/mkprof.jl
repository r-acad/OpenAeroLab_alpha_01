# mkprof.jl <code dir>: writes prof.jl beside hump.jl: the same set-up, then the time of a base step on the card and the time by kernel; no results are written
f = joinpath(ARGS[1], "hump.jl"); s = read(f, String); i = findfirst("    EV = Int(num(\"every\"))", s)[1]
tail = raw"""
    n1 = 40; Patches.steps!(L, 20; before); for r in 1:3; t = @elapsed Patches.steps!(L, n1; before); @printf("%.2f ms a base step, %.0f MLUPS of fluid cells\n", 1000t/n1, n1*work/t/1e6); end; flush(stdout)
    if get(ENV, "PROF", "1") == "1"; p = CUDA.@profile Patches.steps!(L, 6; before); d = p.device; tot = Dict{String,Tuple{Int,Float64}}(); for r in 1:length(d.start); k = first(split(string(d.name[r]), '(')); (n, t) = get(tot, k, (0, 0.)); tot[k] = (n + 1, t + d.stop[r] - d.start[r]); end
        for (k, (n, t)) in sort(collect(tot); by=x -> -x[2][2]); @printf("  %-40s %5.1f a step  %8.3f ms a step\n", k, n/6, 1000t/6); end; end; flush(stdout)
end
main()
"""
write(joinpath(ARGS[1], "prof.jl"), s[1:prevind(s, i)] * tail); println("written")
