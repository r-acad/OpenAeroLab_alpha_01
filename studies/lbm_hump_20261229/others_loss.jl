# others_loss.jl <run> <from> <to> : momentum and displacement thickness (between the tunnel's lowest and its highest height under 0.149, over the largest speed there) for the published eddy-resolving results of the same hump, read from the curves of Stich et al. 2019, Figure 23 (speeds; vector lines of the PDF, page 24) and Figure 26 (-uw, page 27), beside ours and NASA's RANS, all at the tunnel's heights up to 0.15.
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
r = load(ARGS[1]); S, _ = means(r, parse(Float64, ARGS[2]), parse(Float64, ARGS[3])); D = curves("reference/stich_fig/p24.svg"); N = ["ours, 43 M cells"; last.(COL); "NASA RANS SA"; "NASA RANS SST"]
function thick(z, u); um = maximum(u); m = argmax(u); d = 0.; t = 0.; for j in 1:m-1; h = z[j+1] - z[j]; a, b = u[j]/um, u[j+1]/um; d += h*(2 - a - b)/2; t += h*(a*(1 - a) + b*(1 - b))/2; end; (d, t); end
R = Dict(n => NTuple{2,Float64}[] for n in N); println("tunnel: station, displacement, momentum thickness")
for x in ST; g, = axes_of(D[(x, "tunnel")], x, p -> p[3]); e = sort([(p[2], p[3]) for p in EXP[x] if p[2] <= .149]); z = first.(e); T = thick(z, last.(e)); @printf("  %.1f  %.4f %.4f\n", x, T...)
    for n in N; c = n == N[1] ? (q = column(r, S, x, (S, i, k) -> S[i, k, 1]); collect(zip(q[2], q[1]))) : startswith(n, "NASA RANS") ? (q = rans(occursin("SST", n) ? "sst" : "sa")(x); collect(zip(q[2], q[1]))) : [g(q...) for q in D[(x, n)]]; v = thick(z, [at(c, q) for q in z]); push!(R[n], (v[1]/T[1] - 1, v[2]/T[2] - 1)); end; end
for n in N; @printf("%-32s momentum %s | mean %+5.1f %%   displacement %s | mean %+5.1f %%\n", n, join([@sprintf("%+5.1f", 100v[2]) for v in R[n]], " "), 100sum(v[2] for v in R[n])/6, join([@sprintf("%+5.1f", 100v[1]) for v in R[n]], " "), 100sum(v[1] for v in R[n])/6); end
