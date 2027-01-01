# others.jl <run> <from> <to> : H2 for the published eddy-resolving results of the same hump, read from the curves of Stich et al. 2019, Figure 23 (speeds; vector lines of the PDF, page 24) and Figure 26 (-uw, page 27), beside ours and NASA's RANS, all at the tunnel's heights up to 0.15.
# Axes: fitted on the tunnel's own squares in each panel against the tunnel's data file; the misfit is printed.
include("read_hump.jl")
const PAN = [(.65, 102.5, 60.4), (.8, 334.8, 60.4), (.9, 102.5, 222.6), (1., 334.8, 222.6), (1.1, 102.5, 384.7), (1.2, 334.8, 384.7), (1.3, 218.5, 546.8)]
const COL = ["82.42" => "NASA ZDES, 11 M cells", "17.60" => "NASA lattice-Boltzmann, 105 M", "33.30" => "NASA wall-resolved LES, 420 M", "66.79" => "PowerFLOW, 149 M", "dashed" => "PowerFLOW with side walls"]
function curves(f)
    D = Dict{Tuple{Float64,String},Vector{NTuple{2,Float64}}}()
    for l in eachline(f); m = match(r"<path[^>]*stroke=\"(rgb\([^\"]*\))\"[^>]* d=\"([^\"]*)\"", l); m === nothing && continue; N = [parse(Float64, x.match) for x in eachmatch(r"-?\d+\.?\d*", m[2])]; n = length(N)÷2; n < 2 && continue
        t = match(r"matrix\(([^)]*)\)", l); T = t === nothing ? [1., 0, 0, 1, 0, 0] : parse.(Float64, split(t[1], ',')); Q = [(T[1]*N[2i-1] + T[3]*N[2i] + T[5], T[2]*N[2i-1] + T[4]*N[2i] + T[6]) for i in 1:n]
        (a, b) = extrema(first.(Q)); (c, d) = extrema(last.(Q)); p = findfirst(q -> q[2] - 1 <= (a + b)/2 <= q[2] + 194 && q[3] - 1 <= (c + d)/2 <= q[3] + 135, PAN); p === nothing && continue; x = PAN[p][1]
        if m[1] == "rgb(0%, 0%, 0%)"; n == 5 && 3 < b - a < 5 && 3 < d - c < 5 && push!(get!(D, (x, "tunnel"), []), ((a + b)/2, (c + d)/2))
        else; k = findfirst(c -> occursin(c[1], m[1]), COL); k === nothing && continue; k == 4 && occursin("dasharray", l) && (k = 5); n == 2 && c == d && a > 110 && b < 135 && x == .65 && continue; append!(get!(D, (x, COL[k][2]), []), Q); end; end; D
end
function axes_of(sq, x, val)      # page -> (value, height), from the squares: matched by height (uniform offsets are fitted), least squares
    o = sort([(p[2], val(p)) for p in EXP[x]]); s = sort([(-q[2], q[1]) for q in sq]); h0 = [a[1] for a in s]; f(h, A, B) = A + B*h
    B = .15/134.05; A = -minimum(h0)*B + o[1][1]; for it in 1:20; near = [argmin([abs(f(h, A, B) - e[1]) for e in o]) for h in h0]; X = [ones(length(h0)) h0]; A, B = X \ [o[j][1] for j in near]; end
    near = [argmin([abs(f(h, A, B) - e[1]) for e in o]) for h in h0]; C = [ones(length(s)) [a[2] for a in s]] \ [o[j][2] for j in near]; mis = sqrt(sum((C[1] + C[2]*s[i][2] - o[near[i]][2])^2 for i in eachindex(s))/length(s)); mh = maximum(abs(f(h0[i], A, B) - o[near[i]][1]) for i in eachindex(s))
    (x, y) -> (C[1] + C[2]*x, f(-y, A, B)), mis, mh, length(s)
end
at(c, z) = (o = sort(c; by=last); lin([q[2] for q in o], [q[1] for q in o], z))
r = load(ARGS[1]); S, _ = means(r, parse(Float64, ARGS[2]), parse(Float64, ARGS[3]))
for (fig, name, val, ours, w) in (("p24.svg", "speeds", p -> p[3], (S, i, k) -> S[i, k, 1], 1/r.U), ("p27.svg", "-uw x 1000 at its greatest", p -> p[7], (S, i, k) -> S[i, k, 8] - S[i, k, 1]*S[i, k, 3], 1/r.U^2))
    D = curves("reference/stich_fig/$fig"); N = ["ours, 43 M cells"; last.(COL)]; name == "speeds" && append!(N, ["NASA RANS SA", "NASA RANS SST"]); E = Dict(n => Float64[] for n in N); TOP = Dict(n => Float64[] for n in N); println("== ", name)
    for x in ST; g, mis, mh, ns = axes_of(D[(x, "tunnel")], x, val); @printf("%.1f  (%d squares, read back within %.1e, heights %.1e; frame reads %.3f to %.3f, %.4f to %.4f)", x, ns, mis, mh, (P = PAN[findfirst(q -> q[1] == x, PAN)]; (g(P[2], 60.4)[1], g(P[2] + 193., 60.4)[1], g(P[2], P[3] + 134.05)[2], g(P[2], P[3])[2]))...); e = [p for p in EXP[x] if p[2] <= .149]
        for n in N; c = n == N[1] ? (q = column(r, S, x, ours; w); collect(zip(q[2], q[1]))) : startswith(n, "NASA RANS") ? (q = rans(occursin("SST", n) ? "sst" : "sa")(x); collect(zip(q[2], q[1]))) : haskey(D, (x, n)) ? [g(q...) for q in D[(x, n)]] : NTuple{2,Float64}[]; isempty(c) && (print("  ", n[1:9], "   -  "); push!(E[n], NaN); continue)
            v = name == "speeds" ? sqrt(sum((at(c, p[2]) - val(p))^2 for p in e)/length(e)) : 1e3maximum(-q[1] for q in c if q[2] < .149); push!(E[n], v); name == "speeds" && push!(TOP[n], sum(at(c, q) for q in .14:.001:.149)/10 - sum(at([(val(p), p[2]) for p in EXP[x]], q) for q in .14:.001:.149)/10); end; println(); name == "speeds" || @printf("     tunnel %.1f\n", 1e3maximum(-val(p) for p in e)); end
    for n in N; name == "speeds" ? @printf("%-32s off by %.4f   (%s)\n", n, sqrt(sum(abs2, E[n])/length(E[n])), join([@sprintf("%.3f", v) for v in E[n]], " ") * ";  stream at 0.140 to 0.149: " * join([@sprintf("%+.3f", v) for v in TOP[n]], " ")) : @printf("%-32s %s\n", n, join([@sprintf("%5.1f", v) for v in E[n]], " ")); end; end
