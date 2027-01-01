# ks_sa.jl <repo> <campaign folder> <state.jls>: derivatives of lift and drag with angle and Mach number by the exact matrix and by the differenced one, against flows settled again at a slightly different angle and Mach number
using Serialization, Printf
ENV["STAGE20_JAC"] = "fd"; include(joinpath(ARGS[1], "solvers", "transonic", "exact", "exact_lin.jl")); include(joinpath(ARGS[1], "solvers", "transonic", "exact", "exact_lin_dual.jl"))
st = deserialize(ARGS[3]); L = load_job(joinpath(ARGS[2], st.dir); level=st.level, vortex=isodd(length(st.x))); s = L.s; x = copy(st.x); setq!(L, x); m0, al0 = L.mach, L.alpha
println(st.dir, " level ", st.level, ", ", length(x), " unknowns, ", is_sa(L) ? "SA" : "SST")
hasproperty(st, :ref) && println("  balances of the stored flow over the cold start: ", round.(collect(residual_norms(L, residual(L, x))) ./ st.ref; sigdigits=2))
set!(x, m, a) = (L.mach = m; L.alpha = a; set_conditions!(s, L.cond, L.set, m, a); setq!(L, x))
let J = direct_lu(jacobian_dual(L, x; verbose=false)[1]); for k in 1:15; R = residual(L, x); norm(R) < 1e-11 && break; x .-= J \ R; end; end; setq!(L, x); println("  settled first: balances ", norm(residual(L, x)))
mats = Dict("differences" => (@elapsed(global Jf = jacobian(L, x; verbose=false)[1]); Jf), "exact" => jacobian_dual(L, x; verbose=false)[1])
r = 1 ./ max.(vec(maximum(abs, mats["exact"]; dims=2)), 1e-300); d = sparse(Diagonal(r)) * (mats["exact"] - mats["differences"]); I, K, V = findnz(d); o = partialsortperm(abs.(V), 1:6; rev=true)
for k in o; c = (I[k] - 1) ÷ NV + 1; i = (c - 1) % s.NI + 1; j = (c - 1) ÷ s.NI + 1; I[k] > NV * ncell(L) && (println("  the vortex row"); continue); @printf("  equation %d of cell %d,%d (x %.3f y %.3f) by unknown %d: %.2e of the row's largest\n", (I[k] - 1) % NV + 1, i, j, s.xc[i+s.g, j+s.g], s.yc[i+s.g, j+s.g], (K[k] - 1) % NV + 1, V[k]); end
println("  entries that differ by more than 1e-3 of their row's largest: ", count(v -> abs(v) > 1e-3, V), " of ", length(V))
FAC = Dict(k => direct_lu(J) for (k, J) in mats); gl, gd = load_gradient_dual(L, x)
function again(m, a)
    set!(x, m, a); y = copy(x); R = residual(L, y); n0 = norm(R)
    for k in 1:12; y .-= FAC["exact"] \ R; R = residual(L, y); norm(R) < 1e-11 * st_ref && break; end
    @printf("  Mach %.6f angle %.5f: residual %.1e to %.1e\n", m, a, n0, norm(R)); loads(L, y)
end
const st_ref = norm(residual(L, x)) + 1e-3
for (b, db) in ((:alpha, 1e-3), (:mach, 1e-6))
    p(sg) = b === :alpha ? (m0, al0 + sg * db) : (m0 + sg * db, al0)
    set!(x, p(1)...); Rp = residual(L, x); lp = loads(L, x); set!(x, p(-1)...); Rm = residual(L, x); lm = loads(L, x); set!(x, m0, al0); G = (Rp .- Rm) ./ 2db; e = (lp .- lm) ./ 2db
    a1 = again(p(1)...); a2 = again(p(-1)...); ref = (a1 .- a2) ./ 2db; set!(x, m0, al0)
    for k in ("differences", "exact"); v = e .- (dot(FAC[k]' \ gl, G), dot(FAC[k]' \ gd, G)); @printf("d/d%-5s %-12s lift %.8e (off by %.1e) drag %.8e (off by %.1e)\n", b, k, v[1], abs(v[1] / ref[1] - 1), v[2], abs(v[2] / ref[2] - 1)); end
end
