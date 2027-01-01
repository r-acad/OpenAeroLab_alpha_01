# who.jl <folders...>: the runs an earlier stop gets wrong, and what they do afterwards; the rule (residuals below 1e-3 and loads within 1e-4 for 20 steps), and the same rule asked to hold together with the transition points at rest
src = read(joinpath(@__DIR__, "rules.jl"), String); include_string(Main, first(split(src, "@printf(\"%8s %4s")))
moves(f) = [(parse(Int, m[1])) for l in eachline(f) for m in eachmatch(r"moves=(\d+)", l)]
for r in runs
    i = fire(r, 1e-3, 20, 1e-4); n = length(r.cl); i == 0 && continue
    e = abs(r.cd[i] - r.cd[n])/r.cd[n]; (e > 1e-3 || r.out != "STEADY") || continue
    tr = [l for l in eachline(r.f) if occursin(r"way 1:", l)]; w = isempty(tr) ? "" : first(last(tr), 420)
    pk = maximum(view(r.res, i:n)); @printf("%s\n  %s, %d steps, %.0f s; rule fires at %d: CL %.6f CD %.6f, end %.6f %.6f (CD %+.2f %%); largest residual after it %.1e\n  %s\n", join(splitpath(r.f)[max(1, end-3):end-1], "/"), r.out, n, r.wall, i, r.cl[i], r.cd[i], r.cl[n], r.cd[n], 100(r.cd[i]/r.cd[n] - 1), pk, w)
end
