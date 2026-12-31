# r3_read.jl : step 1 of R3 (rules in R3.md): the low-speed solver's transition rule and the older e^N reader on XFOIL's own edge speeds
using Printf
const V = normpath(joinpath(@__DIR__, "..")); const X = joinpath(V, "ks_paper_20261114", "transition_en", "w111f", "xfoil")
const LOWFILE = normpath(joinpath(V, "..", "..", "01_PUBLIC_PROJECT_REPOSITORY", "solvers", "pbcav_s1030", "src", "pbcav", "transition.jl"))
module Old; include(joinpath(Main.V, "ks_paper_20261114", "transition_en", "en_bl.jl")); end
module Low                                                                       # only the definitions of the laminar march
    const WANT = Set([:_lam_hs, :_lam_cf, :_lam_di, :LAM_HS, :LAM_PARTS, :LAM_HM, :SEPARATION_ANGLE, :_amplification, :behind_separation, :laminar_end, :_laminar_march])
    nameof_(e) = e isa Symbol ? e : !(e isa Expr) ? nothing : e.head === :macrocall ? nameof_(e.args[end]) : e.head in (:const, :function, :(=), :call, :where, :(::), :let) ? nameof_(e.args[1]) : nothing
    for e in Meta.parseall(read(Main.LOWFILE, String)).args; nameof_(e) in WANT && Core.eval(@__MODULE__, e); end
end
cpof(u, m) = (t = 1 + 0.2m^2*(1 - u^2); (t^3.5 - 1)/(0.7m^2))
function dump(name)                                                              # lower trailing edge -> nose -> upper trailing edge; the speed with its sign
    R = [parse.(Float64, split(l)) for l in eachline(joinpath(X, name * "_bl.txt")) if !startswith(strip(l), "#") && !isempty(strip(l))]
    k = something(findfirst(r -> r[2] > 1 + 1e-6, R), length(R) + 1); R = reverse(R[1:k-1]); [r[2] for r in R], [r[3] for r in R], [r[4] for r in R]
end
function fine(x, y, u)                                                           # the older reader's best setting: 16 parts where the speed is small
    a, b, c = [x[1]], [y[1]], [u[1]]; for k in 2:length(x); m = abs(u[k-1]) < .6 && abs(u[k]) < .6 ? 16 : 1
        for j in 1:m; w = j/m; push!(a, (1-w)*x[k-1] + w*x[k]); push!(b, (1-w)*y[k-1] + w*y[k]); push!(c, (1-w)*u[k-1] + w*u[k]); end; end; a, b, c
end
old(x, y, u; m, re) = (q = fine(x, y, u); r = Old.en_transition(q[1], q[2], [cpof(abs(v), m) for v in q[3]]; mach=m, re, ncrit=9.0); ((r.upper, r.how_upper), (r.lower, r.how_lower)))
lin(X, Y, q) = (k = clamp(searchsortedlast(X, q), 1, length(X) - 1); Y[k] + (Y[k+1] - Y[k])*(q - X[k])/(X[k+1] - X[k]))
function low(x, y, u; re, m=0.0)
    S = vcat(0.0, cumsum(hypot.(diff(x), diff(y)))); k = findfirst(i -> u[i]*u[i+1] <= 0, 1:length(u)-1); s0 = S[k] - u[k]*(S[k+1] - S[k])/(u[k+1] - u[k])
    map((k+1:length(x), k:-1:1)) do I; s = abs.(S[I] .- s0); q = Low.laminar_end(s, abs.(u[I]), re, 9.0); (lin(s, x[I], q[1]), String(q[2])); end
end
if abspath(PROGRAM_FILE) == @__FILE__
    println("surface            XFOIL     older reader              low-speed rule            distance: older     low-speed"); T = []
    for n in ("x00", "x05", "x10", "x15", "x15p240", "n66a0", "n66a2", "n66a4")
        m = startswith(n, "n") ? .02 : .15; x, y, u = dump(n); a = old(x, y, u; m, re=3e6); b = low(x, y, u; re=3e6)
        t = [parse(Float64, match(r"x/c =\s*([0-9.]+)", l)[1]) for l in eachline(joinpath(X, n * "_xfoil.log")) if occursin(r"free\s+transition at x/c", l)][end-1:end]
        for (i, side) in enumerate(("upper", "lower")); push!(T, (n, side, t[i], a[i]..., b[i]...)); @printf("%-8s %-6s   %7.4f   %7.4f %-14s   %7.4f %-14s   %+8.4f   %+8.4f\n", n, side, t[i], a[i][1], a[i][2], b[i][1], b[i][2], a[i][1] - t[i], b[i][1] - t[i]); end
    end
    N = filter(r -> r[5] == "N", T); Q = filter(r -> r[5] != "N", T); d1 = maximum(abs(r[6] - r[4]) for r in N); mo = sum(abs(r[4] - r[3]) for r in Q)/length(Q); mn = sum(abs(r[6] - r[3]) for r in Q)/length(Q); wn = maximum(abs(r[6] - r[3]) for r in Q)
    @printf("A1: %d surfaces, largest difference between the two %.4f: %s\nA2: %d surfaces, mean distance from XFOIL: older %.4f, low-speed %.4f, its largest %.4f: %s\n", length(N), d1, d1 <= .005 ? "met" : "MISSED", length(Q), mo, mn, wn, mn < mo && wn <= .02 ? "met" : "MISSED")
    ok = true
    for (p, q) in (("n66a0", "n66a2"), ("n66a2", "n66a4"))
        x, y, u = dump(p); x2, _, v = dump(q); x == x2 || error("other nodes"); w = range(0, 1; length=2001); A = Matrix{Any}(undef, 2001, 4)
        Threads.@threads for i in 1:2001; z = (1 - w[i]) .* u .+ w[i] .* v; a = old(x, y, z; m=.02, re=3e6); b = low(x, y, z; re=3e6); A[i, :] = [a[1], a[2], b[1], b[2]]; end
        for (c, side) in ((1, "upper"), (2, "lower")); J(k) = findmax(abs.(diff(first.(A[:, k])))); (ja, ia), (jb, ib) = J(c), J(c + 2); global ok &= jb <= ja
            @printf("A3 %s to %s %s: largest jump older %.4f (at %.3f, %s to %s), low-speed %.4f (at %.3f, %s to %s)\n", p, q, side, ja, w[ia], A[ia, c][2], A[ia+1, c][2], jb, w[ib], A[ib, c+2][2], A[ib+1, c+2][2]); end
    end
    println("A3: ", ok ? "met" : "MISSED")
end
