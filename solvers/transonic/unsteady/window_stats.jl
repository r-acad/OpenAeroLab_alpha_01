# Shedding statistics of cylinder jobs on a common time window (D/U), with the settledness test of the ledger: the means of
# C_D over consecutive 10-D/U blocks of the window, and their spread (max - min) relative to the window mean.
# St from the mean period between upward zero crossings of C_L - mean (as drive_cylinder.jl's `shedding`); amplitudes are
# half the peak-to-peak. The first tag is the reference for the relative changes.
#   julia --startup-file=no window_stats.jl <t1> <t2> <tag> [<tag> ...]
using Printf, Statistics
function hist(tag)
    dir = joinpath(@__DIR__, "results", tag)
    dt = parse(Float64, match(r"dt ([0-9.]+) D/U", read(joinpath(dir, "job.log"), String)).captures[1])
    v = [parse.(Float64, split(l, ',')[2:4]) for l in readlines(joinpath(dir, "history.csv"))[2:end]]
    ts = first.(v); dts = minimum(diff(ts))
    ts .* (dt / dts), [x[2] for x in v], [x[3] for x in v]
end
function stats(t, cl, cd, t1, t2)
    k = findall(x -> t1 <= x <= t2, t); tt, l, d = t[k], cl[k], cd[k]; lm = mean(l)
    up = Float64[]
    for n in 2:length(l)
        (l[n-1] - lm) < 0 <= (l[n] - lm) && push!(up, tt[n-1] + (tt[n] - tt[n-1]) * (lm - l[n-1]) / (l[n] - l[n-1]))
    end
    blocks = [mean(d[findall(x -> b <= x < b + 10, tt)]) for b in t1:10:t2-10 if count(x -> b <= x < b + 10, tt) > 0]
    (; St=(length(up) - 1) / (up[end] - up[1]), CD=mean(d), CLamp=(maximum(l) - minimum(l)) / 2, CDamp=(maximum(d) - minimum(d)) / 2,
       periods=length(up) - 1, spread=(maximum(blocks) - minimum(blocks)) / mean(d), tend=tt[end])
end
t1, t2 = parse(Float64, ARGS[1]), parse(Float64, ARGS[2])
ref = nothing
for tag in ARGS[3:end]
    t, cl, cd = hist(tag); s = stats(t, cl, cd, t1, t2)
    @printf("%-24s t %5.1f-%5.1f: St %.5f  CD %.5f  CL amp %.5f  CD amp %.5f  %2d periods  10-D/U CD spread %.2f %%",
            tag, t1, s.tend, s.St, s.CD, s.CLamp, s.CDamp, s.periods, 100s.spread)
    if ref === nothing
        global ref = s; println()
    else
        @printf("  | vs %s: St %+.2f %%, CD %+.2f %%, CL amp %+.2f %%\n", ARGS[3], 100(s.St / ref.St - 1), 100(s.CD / ref.CD - 1),
                100(s.CLamp / ref.CLamp - 1))
    end
end
