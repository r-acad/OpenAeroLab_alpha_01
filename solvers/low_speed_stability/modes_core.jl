# modes_core.jl: the modes nearest to a shift, for modes.jl and small_check.jl (needs P = PBCav, S = PBCavSensitivity, and the mass diagonal `massdiag(C)`)
"The mass matrix's diagonal, density 1: the cell's volume on momentum, rho k and rho omega, nought on mass, face fluxes and circulation."
massdiag(C) = (C.fs.rho == 1 || error("the mass matrix is written for density 1"); [i <= 5C.nc && (i - 1)%5 + 1 != 3 ? C.m.vol[(i-1)÷5+1] : 0.0 for i in 1:C.n])
"Factors of A - sigma M for a complex sigma, made as Factors of sensitivity.jl (mass rows with their faces' flux rows, circulation as a border)."
function shifted(C, A, q, sigma; MD=massdiag(C))
    c = S.sizes(C, q); T = S.mass_rows(C); B = T*(A - sigma*spdiagm(0 => MD))*Diagonal(c); d = 1 ./ vec(maximum(abs, B; dims=2)); B = Diagonal(d)*B; n = C.n; k = 1:n-1; Z = eltype(B)
    set = SparseArrays.UMFPACK.get_umfpack_control(Z, Int); set[SparseArrays.UMFPACK.JL_UMFPACK_ORDERING] = 3; set[6] = 3; BLAS.set_num_threads(min(4, Threads.nthreads())); F = lu(B[k, k]; control=set); BLAS.set_num_threads(1)
    b = Vector(B[k, n]); r = Vector(B[n, k]); w = F \ b; e = B[n, n]; den = e - sum(r .* w)
    g -> (h = d .* (T*g); z = F \ h[k]; x = (h[n] - sum(r .* z))/den; c .* vcat(z .- x .* w, x))
end
"Modes nearest to sigma: (lambda, vector, remainder of the scaled equations over their largest term)."
function modes_near(C, A, q, sigma; m=60, keep=8, MD=massdiag(C))
    c = S.sizes(C, q); t = time(); sol = shifted(C, A, q, sigma == 0 ? 0.0 : ComplexF64(sigma)); tf = time() - t; n = C.n; V = zeros(ComplexF64, n, m + 1); H = zeros(ComplexF64, m + 1, m); v = randn(MersenneTwister(1), ComplexF64, n); V[:, 1] = v ./ norm(v)
    ap(x) = sigma == 0 ? complex.(sol(real(x)), sol(imag(x))) : sol(x)
    for k in 1:m; w = ap(MD .* c .* V[:, k]) ./ c; for _ in 1:2, j in 1:k; h = dot(view(V, :, j), w); H[j, k] += h; w .-= h .* view(V, :, j); end; H[k+1, k] = norm(w); V[:, k+1] = w ./ H[k+1, k]; end
    E = eigen(H[1:m, 1:m]); o = sortperm(abs.(E.values); rev=true)[1:keep]; s = 1 ./ S.rowmax(A*Diagonal(c)); out = []
    for i in o; l = sigma + 1/E.values[i]; x = c .* (V[:, 1:m]*E.vectors[:, i]); x ./= maximum(abs, x ./ c); r = A*x .- l .* MD .* x; push!(out, (; lambda=l, x, rem=maximum(abs, s .* r)/maximum(s .* (abs.(A)*abs.(x))))); end
    @printf("   shift %s: factors %.0f s, %d solves %.0f s\n", string(sigma), tf, m, time() - t - tf); flush(stdout); out
end
