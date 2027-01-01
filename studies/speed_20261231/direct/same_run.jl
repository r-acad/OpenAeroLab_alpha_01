# same_run.jl <new output> <old output>: the iteration lines and the END line of two design runs, number by number: how far apart
using Printf
num = r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?"
pick(f) = (L = [rstrip(l) for l in eachline(f)]; (filter(startswith("iteration"), L), filter(contains(r"^END|\bEND "), L)))
(a, ea), (b, eb) = pick.(ARGS); println(length(a), " and ", length(b), " iterations"); worst = Tuple{Float64,String}[]
for (x, y) in zip(a, b)
    u = [m.match for m in eachmatch(num, x)]; v = [m.match for m in eachmatch(num, y)]; replace(x, num => "#") == replace(y, num => "#") || println("  other words at ", first(split(x, ':')))
    length(u) == length(v) || continue; off = [abs(parse(Float64, p) - parse(Float64, q)) for (p, q) in zip(u, v)]; dig = [10.0^-(length(split(split(q, r"[eE]")[1], '.')[2])) for q in v]
    k = argmax(off ./ dig); push!(worst, (off[k] / dig[k], "$(first(split(x, ':'))): $(u[k]) against $(v[k])")); @printf("%s drag %s against %s, %d of %d figures the same\n", first(split(x, ':')), u[1], v[1], count(==(0), off), length(off))
end
println("furthest apart, in units of the last printed digit: ", maximum(worst)); println("new: ", join(ea, " | ")); println("old: ", join(eb, " | "))
