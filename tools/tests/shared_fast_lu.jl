# The direct solver of solvers/shared/linear: right answers for real and complex matrices, turned or not, on a kept ordering, with awkward matrices, from several tasks at once; and the way back to UMFPACK.
using Test, SparseArrays, LinearAlgebra, Random
include(joinpath(@__DIR__, "..", "..", "solvers", "shared", "linear", "fast_lu.jl")); using .FastLU
Random.seed!(1); left(A, x, b) = norm(A*x .- b)/norm(b); good(A, x, b) = left(A, x, b) <= max(1e-10, 2*left(A, lu(sparse(A)) \ b, b)); const MKL = fast_lu_ready(); println("MKL: ", MKL)
"A matrix like the solvers': blocks of five unknowns on a grid, neighbours on one side stronger, sizes of rows and columns over ten decades, some diagonal entries nearly zero (the matrix is then close to singular, and the measure is what 64-bit UMFPACK leaves)."
function like(T, ni, nj; weak=false)
    n = 5ni*nj; I = Int[]; J = Int[]; V = T[]; at(i, j, s) = 5*((j - 1)*ni + i - 1) + s; add(a, b, v) = (push!(I, a); push!(J, b); push!(V, v))
    for j in 1:nj, i in 1:ni, s in 1:5, t in 1:5; for (di, dj, w) in ((0, 0, 4.), (1, 0, .3), (-1, 0, 1.), (0, 1, 1.), (0, -1, 1.), (-2, 0, .2)); 1 <= i + di <= ni && 1 <= j + dj <= nj || continue; add(at(i, j, s), at(i + di, j + dj, t), w*(randn(T) + (s == t && di == dj == 0 ? 6 : 0))); end; end
    A = sparse(I, J, V, n, n); weak && for k in 1:7:n; A[k, k] = 1e-9; end; Diagonal(exp10.(5 .* rand(n)))*A*Diagonal(exp10.(-5 .* rand(n)))
end
@testset "the fast direct solver" begin
    for T in (Float64, ComplexF64), weak in (false, true)
        A = like(T, 24, 17; weak); n = size(A, 1); b = randn(T, n); F = fast_lu(A); x = F \ b
        @test good(A, x, b)
        for (turn, M) in ((transpose, transpose(A)), (adjoint, A')); @test good(M, turn(F) \ b, b); end
        @test F.left <= 1e-9 && F \ zeros(T, n) == zeros(T, n) && size(F \ randn(T, n, 3)) == (n, 3) && size(F) == (n, n) && nnz(F) > nnz(A)
        B = hcat(randn(T, n, 6), zeros(T, n)); for (M, G) in ((A, F), (transpose(A), transpose(F)), (A', F')); X = G \ B; @test all(good(M, X[:, j], B[:, j]) for j in 1:6) && all(iszero, X[:, 7]); end      # several right sides at once
        A2 = copy(A); nonzeros(A2) .*= 1 .+ .01 .* randn(nnz(A2)); F2 = fast_lu!(F, A2); @test good(A2, F2 \ b, b) && (!MKL || F2 === F)
        A3 = A + sparse([1], [n], T[1.], n, n); F3 = fast_lu!(F2, A3); @test good(A3, F3 \ b, b)
    end
    As = [like(Float64, 20, 12 + k) for k in 1:4]; bs = [randn(size(A, 1)) for A in As]; xs = fetch.([Threads.@spawn fast_lu(A) \ b for (A, b) in zip(As, bs)]); @test all(left(A, x, b) < 1e-8 for (A, x, b) in zip(As, xs, bs))
    # many at once: with a number of threads that changed on the way this hung within a second
    @test all(all(fetch.([Threads.@spawn(left(A, fast_lu(A) \ b, b) < 1e-8) for (A, b) in zip(As, bs)])) for _ in 1:40)
    # a solve the 32-bit factors cannot do goes to UMFPACK: factors of another matrix in the place of A's
    A = like(Float64, 20, 15); b = randn(size(A, 1)); F = fast_lu(A); if MKL; z = zeros(Float32, 1); F.low .= Float32.(nonzeros(sparse(transpose(FastLU.balance(like(Float64, 20, 15))[1])))); FastLU.pardiso!(F, 22, z, z); @test left(A, F \ b, b) < 1e-8 && F.fallbacks == 1; end
    withenv("SOLVER_LU" => "umfpack") do; F = fast_lu(A); @test isempty(F.low) && left(A, F \ b, b) < 1e-10; end
    @test_throws DimensionMismatch F \ ones(3); @test_throws ErrorException fast_lu(sprandn(4, 5, .5)); @test_throws ErrorException F \ fill(NaN, size(A, 1))
end
@testset "factors thrown away while others are made" begin      # the clean-up may not wait for anything: where it did, this broke off within seconds (1 January 2027)
    As = [sprandn(300 + 50k, 300 + 50k, 0.01) + 10I for k in 1:6]; bs = [randn(size(A, 1)) for A in As]; worst = Threads.Atomic{Float64}(0.0); t0 = time()
    while time() - t0 < 12; @sync for (A, b) in zip(As, bs); Threads.@spawn for _ in 1:20; Threads.atomic_max!(worst, left(A, fast_lu(A; threads=1) \ b, b)); end; end; GC.gc(false); end
    @test worst[] < 1e-10; for _ in 1:3; GC.gc(); sleep(0.5); end; @test FastLU.HELD[] == 0 && FastLU.LEAVING[] == 0      # and all of PARDISO's memory has come back
end
