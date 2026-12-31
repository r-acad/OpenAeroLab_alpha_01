# split.jl <saved field> <mix> <sgs 0/1> ...: who carries the friction near the wall: resolved eddies, the eddy model (WALE), the near-wall mixing length; means over a saved field (one instant), by distance from the wall in cells. Units: friction speed squared.
using Printf
include("box.jl"); using .LBMBox; const B = LBMBox
function split(file, hm, wale)
    io = open(file); nx, ny, nz = read!(io, zeros(Int64, 3)); q = read!(io, zeros(8)); N = nx*ny*nz; d = read!(io, zeros(Float32, N)); u = read!(io, zeros(Float32, 3N)); close(io); H, ut = q[1], q[2]; dir = q[3:5]; nr = q[6:8]; S = dir[3]/dir[1]; sh = mod(round(Int, nx*S), nz)
    nb = 8; a = zeros(8, nb); ix(i, j, k) = B.at(i, j, k, nx, ny, nz, sh)
    for k in 1:nz, j in 1:ny, i in 1:nx; c = ix(i, j, k); d[c] > 0 || continue; b = ceil(Int, d[c]); b <= nb || continue; nb6 = (ix(i+1, j, k), ix(i-1, j, k), ix(i, j+1, k), ix(i, j-1, k), ix(i, j, k+1), ix(i, j, k-1)); all(m -> d[m] > 0, nb6) || continue
        xs = i - .5; zs = k - .5; e = mod(zs - S*xs - 2, nz)*(dir[1]); sg = S == 0 ? (k <= nz/2 ? 1. : -1.) : (e <= H ? 1. : -1.)
        g = ntuple(m -> (p = (m - 1) ÷ 3; r = (m - 1) % 3; .5*(u[nb6[2p+1]+r*N] - u[nb6[2p+2]+r*N])), 9)        # g[3(axis-1)+component]
        sn = sum(g[3(p-1)+r]*(dir[p]*nr[r] + nr[p]*dir[r]) for p in 1:3, r in 1:3)*sg; nw = wale == 1 ? B.nu_wale(g, .5) : 0.; l = .4d[c]*exp(-(d[c]/hm)^2); mag = sqrt(2(g[1]^2 + g[5]^2 + g[9]^2) + (g[2] + g[4])^2 + (g[3] + g[7])^2 + (g[6] + g[8])^2); nm = l*l*mag
        us = u[c]*dir[1] + u[c+2N]*dir[3]; un = (u[c]*nr[1] + u[c+2N]*nr[3])*sg; a[:, b] .+= (1, d[c], us/ut, un/ut, us*un/ut^2, nw*sn/ut^2, nm*sn/ut^2, nw/ut); end
    println(basename(file)); for b in 1:nb; n = a[1, b]; n == 0 && continue; m = a[2:8, b] ./ n; r = -(m[4] - m[2]*m[3]); @printf("  %.1f cells: needed %.2f | eddies %.2f  WALE %.2f  mixing length %.2f  sum %.2f | WALE viscosity %.3f friction speeds x cell, mean speed %.2f\n", m[1], 1 - m[1]/H, r, m[5], m[6], r + m[5] + m[6], m[7], m[2]); end; end
for a in Iterators.partition(ARGS, 3); split(a[1], parse(Float64, a[2]), parse(Int, a[3])); end
