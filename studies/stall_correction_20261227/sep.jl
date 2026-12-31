# sep.jl <result.toml>...: lift, drag, how the run ended, and where the upper side separates (friction along x turns negative for good, x > 0.02; the last change of sign going aft, and the first one).
using TOML, Printf
"Crossing points of the friction on the upper side, nose to tail: (x, turns reversed?)."
function crossings(csv)
    L = readlines(csv); h = split(L[1], ','); ix, iy, ic = (findfirst(==(n), h) for n in ("x", "y", "cfx"))
    P = [parse.(Float64, split(l, ',')[[ix, iy, ic]]) for l in L[2:end]]; n = argmin([p[1] for p in P]); U = P[n:end]     # faces run lower tail, nose, upper tail
    sum(p[2] for p in U) > sum(p[2] for p in P[1:n]) || error("side order in $csv")
    out = Tuple{Float64,Bool}[]
    for i in 2:length(U); a, b = U[i-1], U[i]; a[1] > 0.02 && a[3]*b[3] < 0 && push!(out, (a[1] + (b[1] - a[1])*a[3]/(a[3] - b[3]), b[3] < 0)); end
    out
end
if abspath(PROGRAM_FILE) == @__FILE__
    for f in ARGS
        d = TOML.parsefile(f); c = crossings(f*".surface.csv")
        println(@sprintf("%-58s alpha %5.2f %-9s CL %.4f CD %.6f  separates at %s", first(basename(f), 58), d["alpha"], d["outcome"], d["cl"], d["cd"], isempty(c) ? "nowhere" : join([@sprintf("%.3f%s", x, r ? "" : "(back)") for (x, r) in c], " ")))
    end
end
