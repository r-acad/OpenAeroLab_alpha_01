# read_hump.jl <name> [from] [to]: reads results/runs/<name>.bin by the rules H1, H2 and H3 of PLAN.md (means of the blocks between `from` and `to` chords of travel; default: the last 25 of 40). `read_hump.jl check`: the reader on NASA's own RANS files.
# Since 2 January 2027 the friction is read from the finest cells at each place (files <name>_2.bin, _3.bin of the patches); before, from the coarse box alone, whose cells under a patch only hold the patch's means.
using Printf; include(joinpath(@__DIR__, "..", "..", "solvers", "turbulence_box", "finest.jl"))
const TAP = [parse.(Float64, split(l)) for l in eachline("reference/noflow_cp.exp.dat") if occursin(r"^\s*-?\d", l)]
function zones(file, tag); D = Dict{Float64,Vector{Vector{Float64}}}(); z = NaN; for l in eachline(file); m = match(r"x/c=(-?[\d.]+)", l); if occursin(tag, l) && m !== nothing; z = parse(Float64, m[1]); D[z] = []; elseif occursin(r"^\s*-?\d", l) && !isnan(z); push!(D[z], parse.(Float64, split(l))); end; end; D; end
const EXP = zones("reference/noflow_vel_and_turb.exp.dat", "zone"); const ST = (.8, .9, 1., 1.1, 1.2, 1.3)
lin(X, Y, x) = (k = searchsortedlast(X, x); k < 1 ? Y[1] : k >= length(X) ? Y[end] : Y[k] + (Y[k+1] - Y[k])*(x - X[k])/(X[k+1] - X[k]))
"Mean square difference of the speed from the tunnel's at the six stations, prof(x) = (heights, speeds)."
function h2(prof); s = 0.; n = 0; each = Float64[]; for x in ST; (Y, V) = prof(x); e = [(lin(Y, V, r[2]) - r[3])^2 for r in EXP[x]]; push!(each, sqrt(sum(e)/length(e))); s += sum(e)/length(e); n += 1; end; sqrt(s/n), each; end
turns(x, c) = [(x[i] + (x[i+1] - x[i])*(0 - c[i])/(c[i+1] - c[i]), c[i+1] > 0) for i in 1:length(x)-1 if (c[i] > 0) != (c[i+1] > 0)]
"Leaves the wall: first change to backward behind 0.55; returns: last change to forward before 1.7."
function bubble(x, c); t = [a for a in turns(x, c) if .55 < a[1] < 1.7]; a = findfirst(!last, t); b = findlast(last, t); a === nothing || b === nothing ? (NaN, NaN) : (t[a][1], t[b][1]); end
rans(k) = (Z = zones("reference/nasahump_cfl3d_vel_noplenum_$k.dat", "ZONE"); x -> ([r[2] for r in Z[x]], [r[3] for r in Z[x]]))
const SST = h2(rans("sst"))
function load(name)
    open("results/runs/$name.bin") do io; nx, nz, nb, ny = read!(io, zeros(Int64, 4)); M, U, x0, nu, blk, base = read!(io, zeros(6)); zl = read!(io, zeros(nx + 1)); zu = read!(io, zeros(nx + 1)); vol = read!(io, zeros(Float32, nx, nz)); loc = read!(io, zeros(Float32, 3, nx, nz)); B = read!(io, zeros(Float32, nx, nz, 8, nb)); W = read!(io, zeros(Float32, 2nx, nb)); mid = read!(io, zeros(Float32, nx, nz, 4)); (; nx, nz, nb, ny, M, U, x0, nu, blk, base, zl, zu, vol, loc, B, W, mid); end; end
function means(r, a, b); I = [k for k in 1:r.nb if (k - 1)*r.blk >= a - 1e-6 && k*r.blk <= b + 1e-6]; isempty(I) && error("no blocks between $a and $b"); dropdims(sum(r.B[:, :, :, I]; dims=4); dims=4) ./ length(I), vec(sum(r.W[:, I]; dims=2)) ./ length(I); end
function smooth(c, n); [sum(@view c[max(1, i-n):min(end, i+n)])/length(max(1, i-n):min(length(c), i+n)) for i in eachindex(c)]; end
"Speed (or another mean) along the vertical at x/c = x."
function column(r, S, x, q; w=1/r.U); p = (x - r.x0)*r.M + .5; i = floor(Int, p); t = p - i; f(i) = (K = [k for k in 1:r.nz if r.vol[i, k] > 0]; ([(k - 1 + r.loc[3, i, k] - r.base)/r.M for k in K], [q(S, i, k)*w for k in K])); (Y1, V1) = f(i); (Y2, V2) = f(i + 1); Y1, [(1 - t)*V1[n] + t*lin(Y2, V2, Y1[n]) for n in eachindex(Y1)]; end
function pressure(r, S)      # at the lower wall: density of the cell next to it, two columns' mean; shifted to the tunnel's value at -0.62
    p = [(k = findfirst(>(.5), r.vol[i, :]); 2*S[i, k, 4]/3/r.U^2) for i in 1:r.nx]; x = [r.x0 + (i - .5)/r.M for i in 1:r.nx]; p = smooth(p, max(1, round(Int, .005r.M))); x, p .- lin(x, p, -.61762) .- .0062; end
"Friction along the lower wall from the finest cells at each place. R: the box and its patches."
wall(R, a, b) = ((x, c, m) = finest([(q.x0, q.M, 2 .* means(q, a, b)[2][1:q.nx] ./ q.U^2) for q in R]); (x, smoothed(x, c, m, .005)))
function reading(name, a, b; show=true)
    r = load(name); R = [r; [load("$(name)_$l") for l in 2:9 if isfile("results/runs/$(name)_$l.bin")]]; S, W = means(r, a, b); x = [r.x0 + (i - .5)/r.M for i in 1:r.nx]; xw, cf = wall(R, a, b); (s, e) = bubble(xw, cf); h = (a + b)/2; hs = map(((a, h), (h, b))) do (a, b); try; g = bubble(wall(R, a, b)...); g[2] - g[1]; catch; NaN; end; end
    rm, each = h2(x -> column(r, S, x, (S, i, k) -> S[i, k, 1])); L = e - s; xp, p = pressure(r, S); ep = sqrt(sum((lin(xp, p, t[1]) - t[2])^2 for t in TAP if -.6 < t[1] < 1.6)/count(t -> -.6 < t[1] < 1.6, TAP))
    if show; @printf("%s, %.1f to %.1f chords of travel, %d cells a chord:\n  leaves the wall at %.3f (tunnel 0.665), returns at %.3f (1.10), length %.3f (0.435): %+.1f %%  H1 %s\n", name, a, b, r.M, s, e, L, 100(L/.435 - 1), abs(L/.435 - 1) <= .1 ? "met" : "MISSED"); @printf("  speed profiles off by %.4f U (mean square, six stations: %s); NASA's SST %.4f; ratio %.2f, limit 0.040  H2 %s\n", rm, join([@sprintf("%.3f", v) for v in each], " "), SST[1], rm/SST[1], rm <= .04 ? "met" : "MISSED"); @printf("  length in the two halves %.3f and %.3f  H3 %s\n  pressure at the taps off by %.3f (mean square)\n", hs..., abs(hs[1] - hs[2]) < .05*.435 ? "met" : "MISSED", ep); println("  all changes of sign: ", join([@sprintf("%.3f%s", t[1], t[2] ? "+" : "-") for t in turns(xw, cf)], " ")); end
    (; r, S, W, x, xw, cf, s, e, L, rm, xp, p)      # cf stands at the places xw, the means S at the columns x of the box
end
if abspath(PROGRAM_FILE) == @__FILE__
    if ARGS[1] == "check"; for k in ("sst", "sa"); C = [parse.(Float64, split(l)) for l in eachline("reference/nasahump_cfl3d_cf_noplenum_$k.dat") if occursin(r"^\s*-?\d", l)]; g = bubble([c[1] for c in C], [c[2] for c in C]); v = h2(rans(k)); @printf("NASA %s: leaves at %.3f, returns at %.3f, length %.3f (%+.0f %%); speed profiles off by %.4f U (%s)\n", k, g..., g[2] - g[1], 100((g[2] - g[1])/.435 - 1), v[1], join([@sprintf("%.3f", x) for x in v[2]], " ")); end
        z = h2(x -> (y = [r[2] for r in EXP[x]]; o = sortperm(y); (y[o], [r[3] for r in EXP[x]][o]))); @printf("the tunnel against itself: %.1e\n", z[1])
    else; reading(ARGS[1], length(ARGS) > 1 ? parse(Float64, ARGS[2]) : 15., length(ARGS) > 2 ? parse(Float64, ARGS[3]) : 40.); end
end
