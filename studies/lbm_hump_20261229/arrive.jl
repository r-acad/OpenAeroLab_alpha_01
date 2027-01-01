# arrive.jl <run> [from] [to] : the layer that arrives at the edge (x 0.65) and the free layer at 0.8 beside the tunnel's: speed, uu, ww, -uw (x 1000 over U^2) by height
include("read_hump.jl"); r = load(ARGS[1]); S, _ = means(r, parse(Float64, ARGS[2]), parse(Float64, ARGS[3]))
for x in (.65, .8); println("x ", x, "      tunnel: speed uu ww -uw | ours"); i = round(Int, (x - r.x0)*r.M + .5); o = sort(EXP[x]; by=p -> p[2])
    for p in o[1:max(1, length(o)÷12):end]; f = p[2]*r.M + r.base + .5; k = floor(Int, f); w = f - k; q(g) = (1 - w)*g(k) + w*g(k + 1); u(k) = S[i, k, 1]; v(k) = S[i, k, 3]
        @printf("   z %.4f  %6.3f %6.1f %6.1f %6.1f | %6.3f %6.1f %6.1f %6.1f\n", p[2], p[3], 1e3p[5], 1e3p[6], -1e3p[7], q(u)/r.U, 1e3q(k -> S[i, k, 5] - u(k)^2)/r.U^2, 1e3q(k -> S[i, k, 7] - v(k)^2)/r.U^2, -1e3q(k -> S[i, k, 8] - u(k)*v(k))/r.U^2); end
end
