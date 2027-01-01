# hist.jl <folders of *.history.csv...>: the earlier-stop rule on the stall set's histories. `rest`: the rule may fire only when no later transition move follows (what the solver knows and a history does not: judged here by a jump of the vortex/steady residual)
using Printf
function rd(f); L = readlines(f); h = split(L[1], ','); ix = [findfirst(==(s), h) for s in ("steady", "k", "w", "CL", "CD")]; any(isnothing, ix) && return nothing; P = [split(l, (',')) for l in L[2:end] if count(==(','), l) == length(h)-1]; M = [parse(Float64, p[i]) for p in P, i in ix]; M; end
runs = []; for r in ARGS, (d, _, fs) in walkdir(r), f in fs; endswith(f, ".history.csv") || continue; M = try rd(joinpath(d, f)) catch e; nothing end; (M === nothing || size(M, 1) < 41) && continue; push!(runs, (; f, M, settled=all(<=(1.0001e-6), M[end, 1:1]))); end
println(length(runs), " histories, ", count(r -> r.settled, runs), " settled to 1e-6")
function fire(M, R, w, tau); n = size(M, 1); for i in w:n; maximum(view(M, i-w+1:i, 1:3)) <= R || continue; a, b = extrema(view(M, i-w+1:i, 4)); c, d = extrema(view(M, i-w+1:i, 5)); (b-a) <= tau*max(abs(M[i, 4]), 0.1) && (d-c) <= tau*abs(M[i, 5]) && return i; end; 0; end
"steps at which the steady residual jumps by 30 or more: a new problem begins (transition moved)"
jumps(M) = [i for i in 2:size(M, 1) if M[i, 1] > 30*M[i-1, 1] && M[i-1, 1] < 1e-3]
for R in (1e-2, 1e-3, 1e-4), tau in (1e-3, 1e-4)
    for (lab, sel) in (("fixed", r -> r.settled && isempty(jumps(r.M))), ("moving", r -> r.settled && !isempty(jumps(r.M))), ("not settled", r -> !r.settled))
        rs = filter(sel, runs); sv = 0; tot = 0; e = Float64[]; worst = ""; wm = 0.; k = 0
        for r in rs; n = size(r.M, 1); tot += n; i = fire(r.M, R, 20, tau); i == 0 && continue; k += 1; sv += n-i; m = r.M; q = max(maximum(abs.(m[i:end, 4] .- m[i, 4]))/max(abs(m[i, 4]), 0.1), maximum(abs.(m[i:end, 5] .- m[i, 5]))/m[i, 5]); push!(e, q); q > wm && ((wm, worst) = (q, r.f)); end
        s = sort(e); @printf("res %.0e band %.0e %-12s fired %3d/%3d, steps saved %4.1f %%, largest later move of either load: median %.4f %%, 95 %% %.4f %%, worst %.3f %% (%s)\n", R, tau, lab, k, length(rs), 100sv/max(tot, 1), isempty(s) ? 0 : 100s[(end+1)÷2], isempty(s) ? 0 : 100s[ceil(Int, .95end)], 100wm, worst)
    end
end
