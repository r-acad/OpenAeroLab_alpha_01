"""Row q of a line after K parallel-cyclic-reduction steps, from the stored tridiagonal and right side: its couplings then reach the cells q - 2^K and
q + 2^K, so the cells a0 + j, a0 + j + 2^K, ... of a line form a system of their own (K = 1: the odd and the even cells)."""
@inline _pcr_row(::Val{0}, ::Type{T}, q, a0, a1, r, cell, ta, td, tc) where {T} = @inbounds (ta[q], td[q], tc[q], convert(T, r[cell[q]]))
@inline function _pcr_row(::Val{K}, ::Type{T}, q, a0, a1, r, cell, ta, td, tc) where {K, T}
    s = Int32(1) << (K - 1); a, b, c, d = _pcr_row(Val(K - 1), T, q, a0, a1, r, cell, ta, td, tc); na = zero(T); nc = zero(T)
    if q - s >= a0
        am, bm, cm, dm = _pcr_row(Val(K - 1), T, q - s, a0, a1, r, cell, ta, td, tc); k1 = a/bm
        na = -am*k1; b -= cm*k1; d -= dm*k1
    end
    if q + s <= a1
        ap, bp, cp, dp = _pcr_row(Val(K - 1), T, q + s, a0, a1, r, cell, ta, td, tc); k2 = c/bp
        nc = -cp*k2; b -= ap*k2; d -= dp*k2
    end
    (na, b, nc, d)
end

"""The workgroup PCR of `_k_line_pcr!` on a line cut into 2^K interleaved parts, one workgroup per part: the first K reduction steps are made
while the part is loaded (`_pcr_row`), the others in shared memory. NM: at least the longest part, a power of two."""
@kernel function _k_line_pcr_split!(x, z, r, lines, ptr, cell, ta, td, tc, mode::Int32, ::Val{NM}, ::Val{NPT},
                                    ::Val{LG}, ::Val{K}) where {NM, NPT, LG, K}
    g = @index(Group, Linear)
    li = @index(Local, Linear)
    @uniform T = eltype(td)
    @uniform W = @groupsize()[1]
    @uniform P = Int32(1) << K
    sa = @localmem T (NM,)
    sb = @localmem T (NM,)
    sc = @localmem T (NM,)
    sd = @localmem T (NM,)
    na = @private T (NPT,)
    nb = @private T (NPT,)
    nc = @private T (NPT,)
    nd = @private T (NPT,)
    @inbounds begin
        l = lines[((g - 1) >> K) + 1]; a0 = ptr[l] + Int32((g - 1) & (P - 1)); a1 = ptr[l+1] - Int32(1); n = (a1 - a0 + P) >> K
        for k in 1:NPT
            q = li + (k - 1)*W
            if q <= n
                sa[q], sb[q], sc[q], sd[q] = _pcr_row(Val(K), T, a0 + Int32((q - 1) << K), ptr[l], a1, r, cell, ta, td, tc)
            end
        end
    end
    @synchronize
    for st in 0:LG-1
        @inbounds begin
            l = lines[((g - 1) >> K) + 1]; n = (ptr[l+1] - Int32(1) - ptr[l] - Int32((g - 1) & (P - 1)) + P) >> K; s = 1 << st
            for k in 1:NPT
                q = li + (k - 1)*W
                if q <= n
                    bq = sb[q]; dq = sd[q]; qm = q - s; qp = q + s
                    if qm >= 1
                        k1 = sa[q]/sb[qm]
                        na[k] = -sa[qm]*k1; bq -= sc[qm]*k1; dq -= sd[qm]*k1
                    else
                        na[k] = zero(T)
                    end
                    if qp <= n
                        k2 = sc[q]/sb[qp]
                        nc[k] = -sc[qp]*k2; bq -= sa[qp]*k2; dq -= sd[qp]*k2
                    else
                        nc[k] = zero(T)
                    end
                    nb[k] = bq; nd[k] = dq
                end
            end
        end
        @synchronize
        @inbounds begin
            l = lines[((g - 1) >> K) + 1]; n = (ptr[l+1] - Int32(1) - ptr[l] - Int32((g - 1) & (P - 1)) + P) >> K
            for k in 1:NPT
                q = li + (k - 1)*W
                if q <= n
                    sa[q] = na[k]; sb[q] = nb[k]; sc[q] = nc[k]; sd[q] = nd[k]
                end
            end
        end
        @synchronize
    end
    @inbounds begin
        l = lines[((g - 1) >> K) + 1]; a0 = ptr[l] + Int32((g - 1) & (P - 1)); n = (ptr[l+1] - Int32(1) - a0 + P) >> K
        for k in 1:NPT
            q = li + (k - 1)*W
            if q <= n
                c = cell[a0 + Int32((q - 1) << K)]; zq = sd[q]/sb[q]
                if mode == Int32(0)
                    x[c] = convert(eltype(x), x[c] + zq)
                elseif mode == Int32(1)
                    x[c] = convert(eltype(x), zq)
                else
                    z[c] = convert(eltype(z), zq)
                end
            end
        end
    end
end
