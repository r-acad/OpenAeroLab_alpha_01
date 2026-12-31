# The scalable linear solver, first piece (25 Nov 2026): a block incomplete factorisation with no fill, BILU(0), of the systems
# of cav_lin.jl (one dense block per pair of coupled cells, NQ x NQ), used as the preconditioner of GMRES. Its memory and its
# work per iteration are those of the matrix itself (the direct factorisation of the 384 x 64 mesh holds 17 times the matrix's
# entries and costs four fifths of a time-accurate step). Self-contained: needs only the assembled matrix and the block size.
#   F = bilu0(A, NB; perm)          factorise (perm: the order of the cells in the factorisation, position -> cell)
#   x = F \ b                       apply: solve L U x = b
#   x, its, ok = gmres_lu(A, b, F)  cav_lin.jl's flexible GMRES takes it as it takes a direct factorisation
#   line_order(NI, NJ)              the cell order that runs along the wall-normal lines first (strongest coupling adjacent)
using StaticArrays, SparseArrays, LinearAlgebra

struct BILU{NB,L}
    n::Int                                     # cells
    rp::Vector{Int}                            # row pointers of the block rows (in factorisation order)
    ci::Vector{Int}                            # column (position in the order) of each block
    dp::Vector{Int}                            # the diagonal block of each row
    V::Vector{SMatrix{NB,NB,Float64,L}}        # L (strictly lower, unit diagonal) and U (upper) in place of the matrix's blocks
    Dinv::Vector{SMatrix{NB,NB,Float64,L}}     # the inverses of U's diagonal blocks
    perm::Vector{Int}                          # position -> cell
    work::Vector{SVector{NB,Float64}}
end

"The cell order with the wall-normal index fastest (cell index = i + NI (j - 1) in cav_lin.jl): position -> cell."
line_order(NI, NJ) = [i + NI * (j - 1) for i in 1:NI for j in 1:NJ]

"""Block ILU(0) of the square sparse matrix A whose unknowns come in consecutive groups of NB a cell. `perm` (position -> cell,
default the natural order) is the elimination order. The pattern of the factors is the block pattern of A."""
function bilu0(A::SparseMatrixCSC{Float64,Int}, NB::Int; perm::Vector{Int}=collect(1:size(A, 1)÷NB))
    n = size(A, 1) ÷ NB; n * NB == size(A, 1) == size(A, 2) || error("the matrix is not made of blocks of $NB")
    iperm = zeros(Int, n); iperm[perm] .= 1:n; rows = rowvals(A); vals = nonzeros(A)
    # the block pattern, by rows in factorisation order (the columns of the transposed pattern)
    I = Int[]; J = Int[]; mark = zeros(Int, n)
    for cc in 1:n, j in NB*(cc-1)+1:NB*cc, k in nzrange(A, j)
        rc = (rows[k] - 1) ÷ NB + 1
        mark[rc] != cc && (mark[rc] = cc; push!(I, iperm[rc]); push!(J, iperm[cc]))
    end
    Bt = sparse(J, I, true, n, n); rp = Bt.colptr; ci = Bt.rowval; nb = length(ci)
    dp = [(p = searchsortedfirst(view(ci, rp[r]:rp[r+1]-1), r) + rp[r] - 1; (p < rp[r+1] && ci[p] == r) || error("no diagonal block in row $r"); p) for r in 1:n]
    # the values
    W = zeros(NB, NB, nb); fill!(mark, 0); where = zeros(Int, n)
    for cc in 1:n
        pc = iperm[cc]
        for j in NB*(cc-1)+1:NB*cc, k in nzrange(A, j)
            i = rows[k]; rc = (i - 1) ÷ NB + 1
            if mark[rc] != cc
                pr = iperm[rc]; mark[rc] = cc; where[rc] = searchsortedfirst(view(ci, rp[pr]:rp[pr+1]-1), pc) + rp[pr] - 1
            end
            W[(i-1)%NB+1, (j-1)%NB+1, where[rc]] = vals[k]
        end
    end
    V = collect(reinterpret(SMatrix{NB,NB,Float64,NB * NB}, vec(W)))
    _bilu0!(Val(NB), n, rp, ci, dp, V, perm)
end
function _bilu0!(::Val{NB}, n, rp, ci, dp, V::Vector{SMatrix{NB,NB,Float64,L}}, perm) where {NB,L}
    Dinv = Vector{SMatrix{NB,NB,Float64,L}}(undef, n); pos = zeros(Int, n)
    @inbounds for i in 1:n
        for p in rp[i]:rp[i+1]-1; pos[ci[p]] = p; end
        for p in rp[i]:dp[i]-1                                   # the blocks left of the diagonal, in ascending order of k
            k = ci[p]; Lik = V[p] * Dinv[k]; V[p] = Lik
            for pk in dp[k]+1:rp[k+1]-1                          # row k's blocks right of its diagonal
                pj = pos[ci[pk]]; pj == 0 || (V[pj] -= Lik * V[pk])
            end
        end
        Dinv[i] = inv(V[dp[i]])
        for p in rp[i]:rp[i+1]-1; pos[ci[p]] = 0; end
    end
    BILU{NB,L}(n, rp, ci, dp, V, Dinv, perm, Vector{SVector{NB,Float64}}(undef, n))
end

"Solve L U x = b."
function Base.:\(F::BILU{NB,L}, b::Vector{Float64}) where {NB,L}
    n = F.n; y = F.work; x = similar(b); rp = F.rp; ci = F.ci; dp = F.dp; V = F.V
    @inbounds for r in 1:n
        o = NB * (F.perm[r] - 1); s = SVector{NB,Float64}(ntuple(m -> b[o+m], Val(NB)))
        for p in rp[r]:dp[r]-1; s -= V[p] * y[ci[p]]; end
        y[r] = s
    end
    @inbounds for r in n:-1:1
        s = y[r]
        for p in dp[r]+1:rp[r+1]-1; s -= V[p] * y[ci[p]]; end
        s = F.Dinv[r] * s; y[r] = s; o = NB * (F.perm[r] - 1)
        for m in 1:NB; x[o+m] = s[m]; end
    end
    x
end

# ---- second piece (25 Nov 2026): a multigrid cycle as the preconditioner ---------------------------------------------------------
# BILU(0) in the line order solves the wall-normal coupling and leaves the error that is smooth along the stream, which is why
# its iteration count grows with the time step (40 -> 60 -> 141 at 0.005 -> 0.01 -> 0.02). Levels coarsened along the stream
# only (pairs of mesh columns merged: the residuals of the two cells added, the correction the same in both, the coarse matrix
# the Galerkin product P' A P) carry that error; every level is smoothed by its own line-ordered BILU(0), the coarsest solved
# directly. One V cycle is the preconditioner; `M \ r` applies it, so gmres_lu takes it as any other.
struct MGLevel
    A::SparseMatrixCSC{Float64,Int}
    F::Any                                                     # the level's smoother (BILU(0), line order), or the direct factorisation at the coarsest
    P::Union{Nothing,SparseMatrixCSC{Float64,Int}}             # from the next coarser level to this one (nothing at the coarsest)
end
struct MG
    levels::Vector{MGLevel}
    nu::Int                                                    # smoothing sweeps before and after the coarse correction
end
"""Levels for the matrix A of an NI x NJ mesh (cell index i + NI (j - 1), NB unknowns a cell): the columns i are merged in pairs
until NI <= minNI or NI is odd."""
function mg_setup(A::SparseMatrixCSC{Float64,Int}, NB::Int, NI::Int, NJ::Int; minNI::Int=24, nu::Int=1)
    levels = MGLevel[]; Al = A; ni = NI
    while ni > minNI && iseven(ni)
        nic = ni ÷ 2; I = Int[]; J = Int[]
        for j in 1:NJ, i in 1:ni, m in 1:NB
            push!(I, NB * (i + ni * (j - 1) - 1) + m); push!(J, NB * ((i + 1) ÷ 2 + nic * (j - 1) - 1) + m)
        end
        P = sparse(I, J, ones(length(I)), NB * ni * NJ, NB * nic * NJ)
        push!(levels, MGLevel(Al, bilu0(Al, NB; perm=line_order(ni, NJ)), P)); Al = sparse(transpose(P) * Al * P); ni = nic
    end
    push!(levels, MGLevel(Al, lu(Al), nothing)); MG(levels, nu)
end
function vcycle(M::MG, l::Int, r::Vector{Float64})
    L = M.levels[l]; L.P === nothing && return L.F \ r
    x = L.F \ r
    for _ in 2:M.nu; x .+= L.F \ (r .- L.A * x); end
    x .+= L.P * vcycle(M, l + 1, transpose(L.P) * (r .- L.A * x))
    for _ in 1:M.nu; x .+= L.F \ (r .- L.A * x); end
    x
end
Base.:\(M::MG, r::Vector{Float64}) = vcycle(M, 1, r)
