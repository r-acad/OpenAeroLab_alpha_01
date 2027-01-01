# fast_lu.jl: factors of a sparse matrix, for the solvers that work with the exact matrix (hydrofoil, transonic design, exact sensitivities, disturbance modes).
#   F = fast_lu(A); x = F \ b; y = F' \ g; fast_lu!(F, A2)      (A2 with the entries of A in the same places: the ordering is kept)
# MKL's PARDISO makes the factors on all threads and in 32 bits; every solve then runs a few steps of GMRES with the 64-bit matrix, so the answer has the accuracy of 64-bit factors.
# Measured on a Ryzen 9 5950X with 12 threads, seconds for the factors, by UMFPACK / by this / by this again on the same ordering: hydrofoil 286,720 unknowns 18.2 / 1.8 / 0.9; transonic 294,913 unknowns 21.0 / 2.6 / 0.9,
# 1,179,649 unknowns 90.7 / 13.4 / 7.1; low-speed 363,058 unknowns 51.2 / 19.7 / 12.1. A solve takes 0.2 to 1.8 s, as before.
# MKL is optional (a download of 400 MB): once  julia --project=solvers/shared/linear -e "using Pkg; Pkg.instantiate()".  Without it, or with SOLVER_LU=umfpack, UMFPACK does the work as before.
# A solve that does not reach `ok` (relative, on the balanced equations) makes UMFPACK's factors of the same matrix and answers with those.
module FastLU
using SparseArrays, LinearAlgebra
export fast_lu, fast_lu!, fast_lu_ready, direct_lu
const LIB = Ref(""); const PARDISO = Ref(C_NULL); const SET_THREADS = Ref(C_NULL)        # the library and its two entries, set once
const MKL_ID = Base.PkgId(Base.UUID("856f044c-d86e-5d09-b602-aeab76dc8ba7"), "MKL_jll")
const LOOKED = Ref(false); const LOOK = ReentrantLock(); const AT_WORK = Threads.Atomic{Int}(0)
const SHARE = Ref(1)                          # how many tasks of the program will factorise at once: each gets its part of the threads
const HELD = Threads.Atomic{Int}(0)           # bytes PARDISO holds: Julia does not see them and would clear away unused factors too late
const LEAVING = Threads.Atomic{Int}(0)        # factors nobody holds any more whose memory is being given back
"Is MKL there? Looked for once, first among the packages of the running project, then in this folder's own project."
function fast_lu_ready()
    get(ENV, "SOLVER_LU", "") == "umfpack" && return false
    lock(LOOK) do
        LOOKED[] && return; LOOKED[] = true
        try
            here = @__DIR__; own = !(here in LOAD_PATH); own && push!(LOAD_PATH, here)
            try; m = Base.require(MKL_ID); path = Base.invokelatest(getproperty, m, :libmkl_rt_path); lib = Libc.Libdl.dlopen(path); PARDISO[] = Libc.Libdl.dlsym(lib, :pardiso_64); SET_THREADS[] = Libc.Libdl.dlsym(lib, :MKL_Set_Num_Threads_Local); LIB[] = path; finally; own && filter!(!=(here), LOAD_PATH); end
        catch; LIB[] = ""; end
    end
    LIB[] != ""
end
mutable struct Factors{T,S}
    A::SparseMatrixCSC{T,Int}           # the matrix, balanced: rows then columns to a largest entry of 1
    At::SparseMatrixCSC{T,Int}          # its transpose, so that both products run over columns
    r::Vector{Float64}; c::Vector{Float64}
    pt::Vector{Int}; iparm::Vector{Int}; kind::Int; low::Vector{S}
    spare::Any                          # UMFPACK's factors of the balanced matrix, once they were needed
    left::Float64; its::Int; bytes::Int; threads::Int; ok::Float64; fallbacks::Int
end
# F.threads never changes: PARDISO hangs when one of several factorisations at work goes on with another number of threads than it began with (31 December 2026)
function pardiso!(F::Factors{T,S}, phase, b, x; sides=1) where {T,S}
    err = Ref(0); perm = Int[0]; n = size(F.A, 1); work = phase > 0 ? 1 : 0; Threads.atomic_add!(AT_WORK, work)
    try
        k = F.threads
        # one call into the library sets the threads of this system thread, the next works: nothing between them may move the task
        GC.@preserve F b x perm begin
            old = @ccall $(SET_THREADS[])(k::Int32)::Int32
            @ccall gc_safe=true $(PARDISO[])(F.pt::Ptr{Int}, 1::Ref{Int}, 1::Ref{Int}, F.kind::Ref{Int}, phase::Ref{Int}, n::Ref{Int}, pointer(F.low)::Ptr{Cvoid}, F.At.colptr::Ptr{Int}, F.At.rowval::Ptr{Int}, perm::Ptr{Int}, sides::Ref{Int}, F.iparm::Ptr{Int}, 0::Ref{Int}, pointer(b)::Ptr{Cvoid}, pointer(x)::Ptr{Cvoid}, err::Ref{Int})::Cvoid
            @ccall $(SET_THREADS[])(old::Int32)::Int32
        end
    finally; Threads.atomic_sub!(AT_WORK, work); end
    err[] == 0 || error("PARDISO, phase $phase: error $(err[])"); nothing
end
function balance(A::SparseMatrixCSC{T}) where T
    m, n = size(A); r = zeros(m); c = zeros(n); v = nonzeros(A); w = rowvals(A)
    for k in eachindex(v); a = abs(v[k]); a > r[w[k]] && (r[w[k]] = a); end; r .= ifelse.(r .> 0, 1 ./ r, 1.)
    B = SparseMatrixCSC{T,Int}(m, n, Vector{Int}(A.colptr), Vector{Int}(w), Vector{T}(v)); z = nonzeros(B)
    for j in 1:n; for k in nzrange(B, j); z[k] *= r[w[k]]; a = abs(z[k]); a > c[j] && (c[j] = a); end; c[j] = c[j] > 0 ? 1/c[j] : 1.; for k in nzrange(B, j); z[k] *= c[j]; end; end
    B, r, c
end
"""
    fast_lu(A; ok=1e-9, threads=0)

Factors of the square sparse matrix A (real or complex). `F \\ b`, `F' \\ g`, `transpose(F) \\ g`. threads: 0, all of Julia's, fewer while other tasks factorise; give it where several tasks begin together. F.left: what the last solve left of its right side.
"""
function fast_lu(A::SparseMatrixCSC; ok=1e-9, threads=0)
    size(A, 1) == size(A, 2) || error("the matrix is not square"); T = eltype(A) <: Complex ? ComplexF64 : Float64; S = T === Float64 ? Float32 : ComplexF32
    B, r, c = balance(convert(SparseMatrixCSC{T,Int}, A)); Bt = sparse(transpose(B)); p = zeros(Int, 64)
    p[1] = 1; p[2] = 3; p[10] = 13; p[18] = -1; p[21] = 1; p[24] = 1; p[28] = 1       # threaded METIS ordering, small pivots raised instead of exchanged, two-level scheme, 32 bits
    F = Factors{T,S}(B, Bt, r, c, zeros(Int, 64), p, T === Float64 ? 11 : 13, S[], nothing, NaN, 0, 0, threads > 0 ? threads : max(1, Threads.nthreads() ÷ max(SHARE[], 1 + AT_WORK[])), ok, 0)
    if fast_lu_ready()
        if HELD[] > Sys.total_memory() ÷ 10; GC.gc(); t0 = time(); while LEAVING[] > 0 && time() - t0 < 30; sleep(0.001); end; end
        F.low = Vector{S}(nonzeros(Bt)); z = zeros(S, 1); finalizer(drop!, F)
        try; pardiso!(F, 12, z, z); F.bytes = 1024*max(p[15], p[16] + p[17]); Threads.atomic_add!(HELD, F.bytes); catch e; e isa ErrorException || rethrow(); free!(F); F.low = S[]; end
    end
    isempty(F.low) && spare!(F); F
end
"New values in the same places: the ordering is kept. A matrix with other places gets factors of its own."
function fast_lu!(F::Factors{T,S}, A::SparseMatrixCSC) where {T,S}
    B, r, c = balance(convert(SparseMatrixCSC{T,Int}, A)); B.colptr == F.A.colptr && B.rowval == F.A.rowval && !isempty(F.low) || return (free!(F); fast_lu(A; ok=F.ok, threads=F.threads))
    F.A = B; F.At = sparse(transpose(B)); F.r = r; F.c = c; F.spare = nothing; F.low .= nonzeros(F.At); z = zeros(S, 1); pardiso!(F, 22, z, z); F
end
function free!(F::Factors{T,S}) where {T,S}
    any(!=(0), F.pt) || return nothing; z = zeros(S, 1); try; pardiso!(F, -1, z, z); catch; end; fill!(F.pt, 0); Threads.atomic_sub!(HELD, F.bytes); F.bytes = 0; nothing
end
# Julia calls this when nobody holds F any more, in the middle of whatever a thread is doing. Nothing may wait there, and giving PARDISO's memory back can: a task of its own does it.
# (Until 1 January 2027 it was done here, and a program with several factorisations at once could break off with "val already in a list".)
function drop!(F::Factors)
    any(!=(0), F.pt) || return nothing; Threads.atomic_add!(LEAVING, 1)
    Threads.@spawn try; free!($F); finally; Threads.atomic_sub!(LEAVING, 1); end; nothing
end
function spare!(F::Factors)
    F.spare === nothing || return F.spare
    set = SparseArrays.UMFPACK.get_umfpack_control(eltype(F.A), Int); set[SparseArrays.UMFPACK.JL_UMFPACK_ORDERING] = 3; F.spare = lu(F.A; control=set)
end
"y = M x or conj(M) x, M given by its transpose Mt."
function times!(y, Mt, x, con)
    n = size(Mt, 2); nt = Threads.nthreads(); v = nonzeros(Mt); w = rowvals(Mt)
    Threads.@threads :dynamic for t in 1:nt
        for j in (t-1)*n÷nt+1:t*n÷nt; s = zero(eltype(y)); if con; @inbounds for k in nzrange(Mt, j); s += conj(v[k])*x[w[k]]; end; else; @inbounds for k in nzrange(Mt, j); s += v[k]*x[w[k]]; end; end; y[j] = s; end
    end; y
end
# `op`: 'N', 'T' or 'C', as in LAPACK. PARDISO holds the rows of the balanced matrix.
function near!(F::Factors{T,S}, z, v, op, b, x) where {T,S}
    b .= v; F.iparm[12] = op == 'N' ? 0 : op == 'T' ? 2 : 1; pardiso!(F, 33, b, x); z .= x; z
end
function solve(F::Factors{T}, g::AbstractVector, op) where T
    n = size(F.A, 1); length(g) == n || throw(DimensionMismatch("the right side has $(length(g)) entries, the matrix $n rows")); G = eltype(g) <: Complex && T === Float64 ? error("a real matrix takes a real right side") : T
    left, right = op == 'N' ? (F.r, F.c) : (F.c, F.r); rhs = Vector{G}(left .* g); nb = norm(rhs); x = zeros(T, n); F.its = 0; F.left = 0.
    nb == 0 && return x; isfinite(nb) || error("the right side is not finite")
    F.left = Inf
    if !isempty(F.low)
        S = eltype(F.low); bs = Vector{S}(undef, n); xs = Vector{S}(undef, n); y = Vector{T}(undef, n); res = copy(rhs); M = op == 'N' ? F.At : F.A; con = op == 'C' && T <: Complex; most = 12; V = Matrix{T}(undef, n, most + 1); Z = Matrix{T}(undef, n, most)
        for round in 1:3                                                              # GMRES of up to 12 steps, begun again from the true residual
            be = norm(res); now = be/nb; (isfinite(now) && now < 0.5*F.left) || break; F.left = now; now <= 1e-14 && break; round == 3 && break
            V[:, 1] .= res ./ be; H = zeros(T, most + 1, most); k = 0; a = T[]
            for j in 1:most
                k = j; near!(F, view(Z, :, j), view(V, :, j), op, bs, xs); times!(y, M, view(Z, :, j), con); F.its += 1; W = view(V, :, 1:j)
                for _ in 1:2; h = W'*y; H[1:j, j] .+= h; mul!(y, W, h, -one(T), one(T)); end
                H[j+1, j] = norm(y); e = zeros(T, j + 1); e[1] = be; Hj = H[1:j+1, 1:j]; all(isfinite, Hj) || (k = 0; break); a = Hj \ e; last = norm(Hj*a .- e)
                (last <= 1e-15*nb || last <= 1e-13*be || real(H[j+1, j]) == 0) && break; V[:, j+1] .= y ./ H[j+1, j]
            end
            k == 0 && break; d = view(Z, :, 1:k)*a; x .+= d; times!(y, M, x, con); old = res; res = rhs .- y; norm(res) < be || (x .-= d; res = old; break)
        end
        F.left = norm(res)/nb
    end
    if !(F.left <= F.ok)
        F.fallbacks += 1; L = spare!(F); by(v) = op == 'N' ? L \ v : op == 'T' ? transpose(L) \ v : L' \ v; x = zeros(T, n); y = zeros(T, n); F.left = Inf
        for _ in 1:3; d = by(rhs .- y); times!(y, op == 'N' ? F.At : F.A, x .+ d, op == 'C' && T <: Complex); now = norm(rhs .- y)/nb; now < F.left || break; x .+= d; F.left = now; now <= 1e-15 && break; end
    end
    right .* x
end
"Several right sides: PARDISO takes them all at once, refined with the 64-bit matrix; a side that this does not bring to 1e-13 is solved again by itself."
function solve(F::Factors{T}, B::AbstractMatrix, op) where T
    n, m = size(B); n == size(F.A, 1) || throw(DimensionMismatch("the right sides have $n entries, the matrix $(size(F.A, 1)) rows"))
    (m < 2 || isempty(F.low) || (eltype(B) <: Complex && T === Float64)) && return reduce(hcat, [solve(F, b, op) for b in eachcol(B)]; init=zeros(T, n, 0))
    left, right = op == 'N' ? (F.r, F.c) : (F.c, F.r); S = eltype(F.low); rhs = Matrix{T}(left .* B); nb = max.(norm.(eachcol(rhs)), floatmin()); X = zeros(T, n, m); R = copy(rhs); y = Vector{T}(undef, n)
    bs = Matrix{S}(undef, n, m); xs = similar(bs); M = op == 'N' ? F.At : F.A; con = op == 'C' && T <: Complex; F.iparm[12] = op == 'N' ? 0 : op == 'T' ? 2 : 1; now = fill(Inf, m)
    for _ in 1:5
        be = max.(norm.(eachcol(R)), floatmin()); bs .= R ./ be'; pardiso!(F, 33, bs, xs; sides=m); done = true
        for j in 1:m
            now[j] <= 1e-14 && continue; x = X[:, j] .+ be[j] .* view(xs, :, j); times!(y, M, x, con); r = view(rhs, :, j) .- y; e = norm(r)/nb[j]
            e < now[j] && (done &= e <= 1e-14 || e > 0.5*now[j]; X[:, j] = x; R[:, j] = r; now[j] = e)
        end
        done && break
    end
    for j in 1:m; now[j] <= 1e-13 || (X[:, j] = solve(F, view(B, :, j), op) ./ right); end
    F.left = maximum(now); right .* X
end
struct Turned{O,K}; F::K; end
Base.transpose(F::Factors) = Turned{'T',typeof(F)}(F); Base.adjoint(F::Factors) = Turned{'C',typeof(F)}(F)
Base.:\(F::Factors, b::AbstractVector) = solve(F, b, 'N'); Base.:\(F::Factors, B::AbstractMatrix) = solve(F, B, 'N')
Base.:\(F::Turned{O}, b::AbstractVector) where O = solve(F.F, b, O); Base.:\(F::Turned{O}, B::AbstractMatrix) where O = solve(F.F, B, O)
Base.size(F::Factors) = size(F.A); Base.size(F::Factors, d) = size(F.A, d)
LinearAlgebra.issuccess(F::Factors) = true
"""
    direct_lu(A; control=nothing, keep=nothing, threads=0)

What the solvers call: `fast_lu(A)` where MKL is installed, else UMFPACK's `lu(A; control)` as ever. keep: a `Ref{Any}` that carries the last factors from step to step, so that their ordering serves again (the factors of the step before are then gone).
"""
function direct_lu(A::SparseMatrixCSC; control=nothing, keep=nothing, threads=0)
    fast_lu_ready() || return control === nothing ? lu(A) : lu(A; control)
    F = keep !== nothing && keep[] isa Factors ? fast_lu!(keep[], A) : fast_lu(A; threads); keep === nothing || (keep[] = F); F
end
"Entries of the factors."
SparseArrays.nnz(F::Factors) = isempty(F.low) ? nnz(F.spare) : F.iparm[18]
end
