# R4: the blocks of a vector, Newton steps from a settled flow, and the rules J1 to J4 on one case
using Random
part(p, v) = [maximum(abs, view(v, i); init=0.0) for i in (1:5:5p.nc, 2:5:5p.nc, 3:5:5p.nc, 4:5:5p.nc, 5:5:5p.nc, 5p.nc+1:5p.nc+p.nf, 5p.nc+p.nf+1:p.n-1, p.n:p.n)]
show8(x) = join([@sprintf("%.1e", y) for y in x], " ")
relp(p, u, v) = [m2 == 0 ? m1 : m1/m2 for (m1, m2) in zip(part(p, u .- v), part(p, v))]
"Newton from q at the angle a; returns (q, last Jacobian, last factors)."
function newton(SD, p, pat, q, a; steps=10, goal=1e-12, log=true)
    q = copy(q); local E, L
    for it in 1:steps
        tj = @elapsed E = jacobian(SD, p, pat, q, a); t = @elapsed L = solver(E.A, q, p); s = scaled(L, E.r)
        log && (@printf("Newton %d: largest scaled balance %.2e, C_L %.10f C_D %.10f; Jacobian %.0f s, factors %.0f s, %.0f million entries\n", it - 1, s, E.cl, E.cd, tj, t, nnz(L.lu)/1e6); flush(stdout))
        it == 1 && log && @printf("  solves checked: A x = g to %.1e, A' y = g to %.1e\n", solvecheck(E.A, L)...)
        s < goal && break
        d = solve(L, -E.r); nl = 0; for i in 1:p.nc, k in 4:5; j = cu(i, k); d[j] < -0.9q[j] && (d[j] = -0.9q[j]; nl += 1); end       # k and omega stay positive, cell by cell
        nl > 0 && log && @printf("  %d values of k or omega held above a tenth of what they were\n", nl); q .+= d
    end
    q, E, L
end
"Rows where the central difference at h misses J x by more than 1e-6 of the block's largest: a kink within h if a one-sided difference still matches."
function kinks(S, p, q, a, x, Ax; h=1e-8)
    r0 = zeros(p.n); rp = similar(r0); rm = similar(r0); residual!(r0, S, p, q, a); residual!(rp, S, p, q .+ h.*x, a); residual!(rm, S, p, q .- h.*x, a)
    for (nm, rg) in (("k", 4:5:5p.nc), ("omega", 5:5:5p.nc)); g = maximum(abs, view(Ax, rg)); bad = [i for i in rg if abs((rp[i] - rm[i])/2h - Ax[i]) > 1e-6g]
        near = count(i -> min(abs((rp[i] - r0[i])/h - Ax[i]), abs((r0[i] - rm[i])/h - Ax[i])) < 0.05abs((rp[i] - rm[i])/2h - Ax[i]), bad)
        println("rows of $nm off by more than 1e-6 at h = $h: $(length(bad)), a one-sided difference matches in $near")
        for i in sort(bad; by=i -> -abs((rp[i] - rm[i])/2h - Ax[i]))[1:min(6, length(bad))]; c = (i - 1) ÷ 5 + 1
            @printf("   x %.4f y %+.5f: J x %.6e, forward %.6e, backward %.6e (largest of the block %.2e)\n", p.m.xc[c], p.m.yc[c], Ax[i], (rp[i] - r0[i])/h, (r0[i] - rm[i])/h, g); end
    end; flush(stdout)
end
function run_checks(S, SD, p, q, a; hs=(0.01,), keep=(x...) -> nothing)
    r = zeros(p.n); _, cl, cd = residual!(r, S, p, q, a); @printf("balances at the settled flow: C_L %.8f C_D %.8f\n", cl, cd)
    println("largest balance per block (x, y, mass, k, omega, flux, boundary flux, circulation): ", show8(part(p, r)))
    tp = @elapsed pat = Pattern(p); @printf("colours %d, slots %d, %d directions, %.1f s\n", pat.ncol, pat.nslot, pat.ncol*pat.nslot, tp); flush(stdout)
    tj = @elapsed E = jacobian(SD, p, pat, q, a); @printf("Jacobian %d x %d, %d entries, %.1f s\n", p.n, p.n, nnz(E.A), tj); flush(stdout)
    m = p.m; x = randn(MersenneTwister(1), p.n); for i in 1:p.nc, s in 4:5; x[cu(i, s)] *= q[cu(i, s)]; end
    for f in 1:p.nf; x[fu(p, f)] *= hypot(m.Sx[f], m.Sy[f]); end; for b in 1:p.nb; x[bu(p, b)] *= P.is_wall_bc(p.bc.kind[b]) ? 0.0 : m.bSmag[b]; end    # a wall's flux is pinned at 0, a kink of the upwinding
    Ax = E.A*x; println("J1 coloured against directional: ", show8(relp(p, Ax, directional(SD, p, q, a, x)))); rp = similar(r); rm = similar(r)
    for h in (1e-6, 1e-7, 1e-8); residual!(rp, S, p, q .+ h.*x, a); residual!(rm, S, p, q .- h.*x, a); println("J2 step $h: ", show8(relp(p, Ax, (rp .- rm)./2h))); end; flush(stdout)
    kinks(S, p, q, a, x, Ax)
    q1, E1, L1 = newton(SD, p, pat, q, a); tt = @elapsed (yl = tsolve(L1, E1.gl); yd = tsolve(L1, E1.gd))
    dcl = deg2rad(E1.la - dot(yl, E1.ra)); dcd = deg2rad(E1.da - dot(yd, E1.ra)); keep(q1, E1, yl, yd, dcl, dcd); @printf("adjoint (%.1f s for both): dC_L/dalpha %.8f /deg  dC_D/dalpha %.8f /deg\n", tt, dcl, dcd); flush(stdout)
    for h in hs
        _, Ep, _ = newton(SD, p, pat, q1, a + h; log=false); _, Em, _ = newton(SD, p, pat, q1, a - h; log=false); dl = (Ep.cl - Em.cl)/2h; dd = (Ep.cd - Em.cd)/2h
        @printf("J4 re-converged at +-%.3f deg: %.8f  %.8f  (adjoint over these %.6f %.6f)\n", h, dl, dd, dcl/dl, dcd/dd); flush(stdout)
    end
    (; q=q1, E=E1, L=L1, pat, yl, yd)
end
