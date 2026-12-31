include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));rep(joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav","assemble_komega.jl"),
"\"x = xo + a d and r = r - a q; then d and q scaled by s.\"\n"=>
"\"q and d less their parts h[i] along the stored columns i <= nw, but for column j (their own).\"
@kernel function _k_kw_orth!(d, q, D, Q, h, nw::Int32, j::Int32)
    c = @index(Global)
    @inbounds begin
        dc = d[c]; qc = q[c]
        for i in Int32(1):nw
            i == j && continue
            dc -= D[c, i]*h[i]; qc -= Q[c, i]*h[i]
        end
        d[c] = dc; q[c] = qc
    end
end
\"x = xo + a d and r = r - a q; then d and q scaled by s.\"\n",
"h=z(W), xo=z(n), r=z(n), wt=z(n))\n"=>"h=z(W), part=z(max(cld(n, PB_DOT_CHUNK), 1)), xo=z(n), r=z(n), wt=z(n))\n",
"        for c in (1:j-1, j+1:min(s - 1, W))                    # against the other corrections in the window
            isempty(c) && continue
            h = view(A.h, c); Qc = view(A.Q, :, c)
            mul!(h, transpose(Qc), q); mul!(q, Qc, h, -1.0, 1.0); mul!(d, view(A.D, :, c), h, -1.0, 1.0)
        end\n"=>
"        nw = min(s - 1, W)                                      # against the other corrections in the window
        for i in 1:nw; i == j || _dot_dev!(A.h, i, q, view(A.Q, :, i), A.part; backend=be); end
        nw > 0 && _launch!(_k_kw_orth!, be, n, d, q, A.D, A.Q, A.h, Int32(nw), Int32(j))\n")
