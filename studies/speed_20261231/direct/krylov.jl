# krylov.jl <matrix .jls> <threads>: PARDISO's 32-bit factors inside 64-bit GMRES, for the flow's system and for the transposed (gradient) system: iterations, seconds and true residuals
using Serialization, SparseArrays, LinearAlgebra, Printf
include("pardiso.jl"); using .Pardiso
"y = A x (or A' x) with the columns shared among threads; A' needs no write sharing, A is applied through its transpose stored once"
function mulT!(y, At, x); n = size(At, 2); nt = Threads.nthreads(); Threads.@threads for t in 1:nt; for j in (t-1)*n÷nt+1:t*n÷nt; s = 0.0; @inbounds for k in At.colptr[j]:At.colptr[j+1]-1; s += At.nzval[k]*x[At.rowval[k]]; end; y[j] = s; end; end; y; end
function gmres(mul!, prec, b; tol=1e-12, m=30)
    n = length(b); x = zeros(n); r = copy(b); nb = norm(b); V = zeros(n, m+1); Z = zeros(n, m); H = zeros(m+1, m); y = similar(b); its = 0; hist = Float64[]
    for outer in 1:4
        be = norm(r); be <= tol*nb && break; V[:, 1] .= r ./ be; fill!(H, 0); jl = 0; c = Float64[]
        for j in 1:m
            Z[:, j] .= prec(view(V, :, j)); mul!(y, view(Z, :, j)); its += 1; jl = j
            for _ in 1:2; h = view(V, :, 1:j)'*y; H[1:j, j] .+= h; mul!_sub(y, V, h, j); end
            H[j+1, j] = norm(y); V[:, j+1] .= y ./ H[j+1, j]; g = zeros(j+1); g[1] = be; c = H[1:j+1, 1:j] \ g; e = norm(H[1:j+1, 1:j]*c - g)/nb; push!(hist, e); e <= tol && break
        end
        x .+= view(Z, :, 1:jl)*c; mul!(y, x); r .= b .- y
    end
    x, its, norm(r)/nb, hist
end
mul!_sub(y, V, h, j) = BLAS.gemv!('N', -1.0, view(V, :, 1:j), h, 1.0, y)
M = deserialize(ARGS[1]); A = M.B; nt = parse(Int, ARGS[2]); Pardiso.threads!(nt); BLAS.set_num_threads(4); At = sparse(transpose(A))
F, t1, t2 = Pardiso.Factors(A; single=true, matching=false, type=1); @printf("32-bit factors: ordering %.1f s, factors %.1f s\n", t1, t2)
for (name, b, m!, tr) in (("flow", M.rhs, (y, x) -> mulT!(y, At, x), false), ("gradient", M.g, (y, x) -> mulT!(y, A, x), true))
    t = @elapsed (x, its, e, h) = gmres(m!, v -> Pardiso.solve(F, v; transposed=tr), b); @printf("%-9s %d iterations, %.1f s, true residual %.1e; history %s\n", name, its, t, e, join((@sprintf("%.0e", v) for v in h), " ")); flush(stdout)
end
