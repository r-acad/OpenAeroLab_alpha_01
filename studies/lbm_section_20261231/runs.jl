# runs.jl: the result files of code/section.jl and the means at a place; NAME and the folder results/runs must be set by the caller
rd(f) = open(f) do io; nx, nz, done, ny = read!(io, zeros(Int64, 4)); M, U, x0, nu, block, base = read!(io, zeros(6)); zl = read!(io, zeros(nx+1)); zu = read!(io, zeros(nx+1)); vol = read!(io, zeros(Float32, nx, nz)); loc = read!(io, zeros(Float32, 3, nx, nz)); B = read!(io, zeros(Float32, nx, nz, 8, done)); W = read!(io, zeros(Float32, 2nx, done)); mid = read!(io, zeros(Float32, nx, nz, 4)); (; nx, nz, done, ny, M, U, x0, nu, block, base, zl, zu, vol, loc, B, W, mid); end
const L = [rd("results/runs/$NAME$k.bin") for k in ("", "_2", "_3", "_4") if isfile("results/runs/$NAME$k.bin")]
mean_(a, t1, t2) = (b = round(Int, t1/a.block)+1:round(Int, t2/a.block); dropdims(sum(view(a.B, :, :, :, b), dims=4), dims=4) ./ length(b))
"Means at (x, y): the finest cells that reach there (the two outer columns and top layers of a patch left out), straight between the four cells around; below the lowest cells straight to rest at the wall."
function val(S, x, y, ds...)
    for l in length(L):-1:1; a = L[l]; i = (x - a.x0)*a.M + .5; k = y*a.M + a.base + .5; i0 = floor(Int, i); k0 = floor(Int, k); m = l == 1 ? 1 : 3; m <= i0 < a.nx - m + 1 && 2 < k0 < a.nz - (l == 1 ? 2 : 5) || continue
        w = [((1 - abs(i - p))*(1 - abs(k - q)), p, q) for p in i0:i0+1, q in k0:k0+1]; all(a.vol[p, q] > .5 for (_, p, q) in w) && return map(d -> sum(z*S[l][p, q, d] for (z, p, q) in w), ds)
        t0 = (x - a.x0)*a.M; p = clamp(ceil(Int, t0), 1, a.nx); h = y*a.M + a.base - a.zl[p] - (a.zl[p+1] - a.zl[p])*(t0 - p + 1); q = findfirst(>(.5), a.vol[p, :]); hc = q - .5 - (a.zl[p] + a.zl[p+1])/2; t = clamp(h/hc, 0, 1); return map(d -> (d > 4 ? t^2 : t)*S[l][p, q, d], ds); end
    error("($x, $y) lies outside the box"); end
