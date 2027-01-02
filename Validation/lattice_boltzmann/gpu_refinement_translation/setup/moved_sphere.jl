# moved_sphere.jl : the same sphere in the middle of a box that repeats sideways, and on its edge; three cell sizes, which are then cut by the edge. Both flows must be the same, cell for cell.
#   julia moved_sphere.jl make <folder>      writes <folder>/CASES/sphere_middle and sphere_edge (config.yaml beside this program, and the body)
#   then, from the repository's folder, for each of the two names:   julia --project=src -t 4 --check-bounds=no -O3 src/main.jl --case <folder>/CASES/<name>      (on the processor set CUDA_VISIBLE_DEVICES=-1 first)
#   julia moved_sphere.jl read <folder> <output folder>      differences.csv, drag.csv, plane.csv
using Printf
const V3 = NTuple{3,Float64}; const LY = 12.; unit(v) = v ./ sqrt(sum(abs2, v))
function sphere(r, c)                                                   # twenty triangles, each cut in four three times, pushed out to the sphere
    t = (1 + sqrt(5))/2; P = unit.(V3[(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t), (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)])
    T = [(P[a], P[b], P[d]) for (a, b, d) in ((1, 12, 6), (1, 6, 2), (1, 2, 8), (1, 8, 11), (1, 11, 12), (2, 6, 10), (6, 12, 5), (12, 11, 3), (11, 8, 7), (8, 2, 9), (4, 10, 5), (4, 5, 3), (4, 3, 7), (4, 7, 9), (4, 9, 10), (5, 10, 6), (3, 5, 12), (7, 3, 11), (9, 7, 8), (10, 9, 2))]
    for _ in 1:3; T = [q for (a, b, d) in T for (x, y, z) in ((unit((a .+ b) ./ 2), unit((b .+ d) ./ 2), unit((d .+ a) ./ 2)),) for q in ((a, x, z), (b, y, x), (d, z, y), (x, y, z))]; end
    [map(v -> r .* v .+ c, q) for q in T]
end
function stl(path, T); open(path, "w") do o; write(o, zeros(UInt8, 80), UInt32(length(T))); for (a, b, c) in T
    u = b .- a; w = c .- a; n = unit((u[2]*w[3] - u[3]*w[2], u[3]*w[1] - u[1]*w[3], u[1]*w[2] - u[2]*w[1])); for v in (n, a, b, c), q in v; write(o, Float32(q)); end; write(o, UInt16(0)); end; end; end
"One level of a whole field: density and speed by cell, keyed by the cell's place in the whole box."
function level(path); open(path) do o
    read(o, Int32) == Int32(0x4C424D31) || error("not a field file: ", path); l, n, b, gx, gy, gz = (Int(read(o, Int32)) for _ in 1:6); dx = read(o, Float64); c = Matrix{Int32}(undef, 3, n); read!(o, c); r = Array{Float32}(undef, b, b, b, n); read!(o, r); v = Array{Float32}(undef, b, b, b, n, 3); read!(o, v)
    M = Dict{NTuple{3,Int},NTuple{4,Float32}}(); for q in 1:n, k in 1:b, j in 1:b, i in 1:b; M[((c[1, q] - 1)*b + i, (c[2, q] - 1)*b + j, (c[3, q] - 1)*b + k)] = (r[i, j, k, q], v[i, j, k, q, 1], v[i, j, k, q, 2], v[i, j, k, q, 3]); end; (; l, dx, M); end; end
folder(f, name) = joinpath(f, "CASES", name, "RESULTS"); levels(f, name) = (d = joinpath(folder(f, name), "raw_state", "step_000200"); [level(joinpath(d, q)) for q in sort(readdir(d)) if endswith(q, ".bin")])
if ARGS[1] == "make"
    for (name, T) in (("sphere_middle", sphere(.5, (0., 0., 0.))), ("sphere_edge", vcat(sphere(.5, (0., 0., 0.)), sphere(.5, (0., LY, 0.))))); d = joinpath(ARGS[2], "CASES", name); mkpath(d); stl(joinpath(d, "body.stl"), T); write(joinpath(d, "config.yaml"), replace(read(joinpath(@__DIR__, "config.yaml"), String), "BODY" => "body.stl")); println(d); end
else
    f, out = ARGS[2], ARGS[3]; mkpath(out); A = levels(f, "sphere_middle"); B = levels(f, "sphere_edge"); dx0 = maximum(a.dx for a in A)
    open(joinpath(out, "differences.csv"), "w") do o; println(o, "level,cell,cells,without_partner,density,speed")
        for (a, b) in zip(A, B); ny = round(Int, LY/a.dx); s = ny ÷ 2; lost = 0; dr = du = 0f0; for (k, p) in a.M; q = get(b.M, (k[1], mod1(k[2] - s, ny), k[3]), nothing); q === nothing && (lost += 1; continue); dr = max(dr, abs(p[1] - q[1])); du = max(du, maximum(abs, p[2:4] .- q[2:4])); end
            @printf(o, "%d,%g,%d,%d,%.3e,%.3e\n", a.l, a.dx, length(a.M), lost + length(b.M) - length(a.M) + lost, dr, du); end; end
    open(joinpath(out, "plane.csv"), "w") do o; println(o, "case,level,size,x,y,speed"); for (name, S) in (("middle", A), ("edge", B)), a in S; zs = sort(unique(k[3] for k in keys(a.M))); m = round(Int, sum(extrema(zs))/2); for (k, p) in a.M; k[3] == m && @printf(o, "%s,%d,%g,%.4f,%.4f,%.5f\n", name, a.l, a.dx, (k[1] - .5)*a.dx, (k[2] - .5)*a.dx, hypot(p[2], p[3], p[4])/.08); end; end; end
    open(joinpath(out, "drag.csv"), "w") do o; println(o, "case,step,drag"); for name in ("sphere_middle", "sphere_edge"); p = joinpath(folder(f, name), "csv", "forces.csv"); isfile(p) || continue; R = [split(l, ',') for l in eachline(p) if !isempty(l) && !startswith(l, '#')]; h = lowercase.(strip.(R[1])); c = findfirst(q -> q in ("cd", "c_d", "drag_coefficient"), h); t = findfirst(==("step"), h); for r in R[2:end]; println(o, name, ",", strip(r[something(t, 1)]), ",", strip(r[c])); end; end; end
    foreach(q -> println(read(joinpath(out, q), String)), ("differences.csv", "drag.csv"))
end
