# Hook (bench.jl hook=diag_aa.jl): what the accelerated steps' change is made of, every fifth step: sum of squares of u, v, p, ln k, ln omega,
# and for ln k and ln omega the largest cell's share, position and value.
const DIAG_N=Ref(0)
function _anderson_push!(A::AndersonWork, st::PBState, m::PBMesh, cfg, G::Float64)
    be = cfg.backend; nc = m.nc; o = A.x0[1]
    s, f = isempty(A.pool) ? (nothing, KernelAbstractions.zeros(be, Float64, 5nc)) : pop!(A.pool)
    s = _steady_snapshot(st, 0.0, s); n = s[1]
    _launch!(_k_scaled_diff!, be, nc, f, n[2], o[2], 1/cfg.U_ref, Int32(0)); _launch!(_k_scaled_diff!, be, nc, f, n[3], o[3], 1/cfg.U_ref, Int32(nc))
    _launch!(_k_scaled_diff!, be, nc, f, n[4], o[4], 1/(cfg.rho_l*cfg.U_ref^2), Int32(2nc))
    if cfg.turbulence === :sst
        _launch!(_k_logratio!, be, nc, f, n[7], o[7], Int32(3nc)); _launch!(_k_logratio!, be, nc, f, n[8], o[8], Int32(4nc))
    end
    pb_sync(be)
    if (DIAG_N[] += 1) % 5 == 0
        h = _host(f); xc = _host(m.xc); yc = _host(m.yc); k = _host(n[7]); w = _host(n[8]); mt = _host(n[9])
        print("AA ", DIAG_N[]); for q in 0:4; v = @view h[q*nc+1:(q+1)*nc]; e = sum(abs2, v); i = argmax(abs.(v))
            @printf(" | %s %.1e top %.0f%% x %.2f y %.2f", ("u","v","p","k","w")[q+1], e, 100*v[i]^2/max(e, 1e-300), xc[i], yc[i]); q >= 3 && @printf(" k %.0e w %.0e mt %.0e", k[i], w[i], mt[i]); end
        println()
    end
    length(A.f) >= A.m && _anderson_clear!(A, A.m - 1)
    push!(A.g, s); push!(A.f, f); push!(A.G, G); q = length(A.f); D = zeros(q, q); D[1:q-1, 1:q-1] = A.D
    for j in 1:q; D[j, q] = D[q, j] = pb_dot(A.f[j], f; backend=be); end
    A.D = D
    sqrt(D[q, q])
end
