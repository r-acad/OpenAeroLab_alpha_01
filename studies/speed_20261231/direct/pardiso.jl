# pardiso.jl: MKL's multithreaded sparse direct solver (PARDISO), called directly; A in Julia's column form is what PARDISO reads as the rows of A', so its "transposed" solve is ours
module Pardiso
using MKL_jll, SparseArrays, LinearAlgebra
const LIB = MKL_jll.libmkl_rt
threads!(n) = ccall((:MKL_Set_Num_Threads, LIB), Cvoid, (Int32,), n)
mutable struct Factors; pt::Vector{Int}; iparm::Vector{Int}; n::Int; type::Int; ap::Vector{Int}; ai::Vector{Int}; ax::Vector; end
function call!(F::Factors, phase, ax, b, x; nrhs=1, msg=0)
    err = Ref(0); perm = zeros(Int, F.n)
    ccall((:pardiso_64, LIB), Cvoid, (Ptr{Int}, Ref{Int}, Ref{Int}, Ref{Int}, Ref{Int}, Ref{Int}, Ptr{Cvoid}, Ptr{Int}, Ptr{Int}, Ptr{Int}, Ref{Int}, Ptr{Int}, Ref{Int}, Ptr{Cvoid}, Ptr{Cvoid}, Ref{Int}),
        F.pt, 1, 1, F.type, phase, F.n, ax, F.ap, F.ai, perm, nrhs, F.iparm, msg, b, x, err)
    err[] == 0 || error("PARDISO phase $phase: error $(err[])"); nothing
end
"""
    Factors(A; matching, single, type, order, eps)

type 11: unsymmetric; 1: unsymmetric values on a symmetric pattern. matching: scaling and a permutation that brings large entries to the diagonal. single: factors in 32 bits (then to be used inside GMRES). order: 2 METIS, 3 its threaded form. eps: pivots below 10^-eps of the matrix are raised.
"""
function Factors(A::SparseMatrixCSC{Float64,Int}; matching=true, single=false, type=11, order=3, eps=13, two=true, msg=0)
    n = size(A, 1); p = zeros(Int, 64); p[1] = 1; p[2] = order; p[8] = 0; p[10] = eps; p[11] = matching; p[13] = matching; p[18] = -1; p[24] = two ? (matching ? 10 : 1) : 0; p[21] = 1; p[27] = 0; p[28] = single
    F = Factors(zeros(Int, 64), p, n, type, copy(A.colptr), copy(A.rowval), single ? Float32.(A.nzval) : copy(A.nzval)); z = zeros(single ? Float32 : Float64, 1)
    t1 = @elapsed call!(F, 11, F.ax, z, z; msg); t2 = @elapsed call!(F, 22, F.ax, z, z; msg); finalizer(free!, F); F, t1, t2
end
"New values on the same pattern: the ordering is kept."
refactor!(F::Factors, A) = (F.ax .= A.nzval; z = zeros(eltype(F.ax), 1); call!(F, 22, F.ax, z, z); F)
function solve(F::Factors, b::AbstractVector; transposed=false)
    T = eltype(F.ax); F.iparm[12] = transposed ? 0 : 2; c = Vector{T}(b); x = similar(c); call!(F, 33, F.ax, c, x); Float64.(x)
end
free!(F::Factors) = (any(!=(0), F.pt) && (z = zeros(eltype(F.ax), 1); call!(F, -1, F.ax, z, z); fill!(F.pt, 0)); nothing)
end
