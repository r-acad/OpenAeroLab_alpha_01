# missing.jl: the share of the push of a pressure difference along the wall that a wall cell does not feel, because what comes from the solid side is made from the cell's own state instead of the state one link away along the wall.
# The push along direction a on a cell is minus the sum over directions of w cx_a cx_a; the hidden directions contribute nothing when they carry the cell's own density.
include("box.jl"); const B = LBMBox; using Printf
for (nm, S) in (("flat", 0.), ("14 deg", .25), ("27 deg", .5), ("45 deg", 1.)); c = 1/sqrt(1 + S^2); nz = S == 0 ? 42 : round(Int, 40/c) + 4; nx = 16; H = S == 0 ? 20. : (nz - 4)*c/2; sh = mod(round(Int, nx*S), nz)
    sd = S == 0 ? ((x, y, z) -> min(z - 1, 41 - z)) : ((x, y, z) -> (d = mod(z - S*x - 2, nz)*c; d <= 2H ? min(d, 2H - d) : -min(d - 2H, nz*c - d)))
    s = B.setup(sd; nx, ny=4, nz, sh, nu=1e-4, wall=:ghost, sample=3.5, mix=3.); w = s.nw; t = (c, 0., S*c); a = zeros(2); A = 0.; v = 0.
    for m in 1:w, q in 2:19; s.wq[q, m] == 0 && continue; ct = B.CX[q]*t[1] + B.CZ[q]*t[3]; a[1] += B.WT[q]*ct^2; a[2] += B.WT[q]*B.CY[q]^2; end; area = nx*4*2/c
    @printf("%-7s: %.2f wall cells per unit of wall; push missing along the stream %.3f, across it %.3f of a full cell; as a thickness of fluid without push: %.2f and %.2f cells\n", nm, w/area, 3a[1]/w, 3a[2]/w, 3a[1]/area, 3a[2]/area); end
