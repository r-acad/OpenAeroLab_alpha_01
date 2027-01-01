# thick2.jl <run> <from> <to> : the steep part of the arriving layer (0.65, 0.66) and of the free layer (0.8), measured alike in the tunnel and in ours: ours taken at the tunnel's heights, then the same steepest slope over the same neighbours
include("read_hump.jl")
at(r, S, x, z) = (i = round(Int, (x - r.x0)*r.M + .5); f = z*r.M + r.base + .5; k = floor(Int, f); w = f - k; r.vol[i, k] > 0 ? ((1 - w)*S[i, k, 1] + w*S[i, k+1, 1])/r.U : S[i, k+1, 1]/r.U)
steep(z, u) = maximum((u[j+1] - u[j-1])/(z[j+1] - z[j-1]) for j in 2:length(z)-1)
for n in (ARGS[1], ARGS[1]*"_2", ARGS[1]*"_3"); r = load(n); S, _ = means(r, parse(Float64, ARGS[2]), parse(Float64, ARGS[3])); println(n, ": cells of 1/", r.M, ", x ", round(r.x0, digits=2), " to ", round(r.x0 + r.nx/r.M, digits=2))
    for x in (.65, .66, .8, 1.); r.x0 < x < r.x0 + r.nx/r.M || continue; o = sort(EXP[x]; by=p -> p[2]); z = [p[2] for p in o]; u = [p[3] for p in o]; v = [at(r, S, x, q) for q in z]; g(u) = (maximum(u) - minimum(u))/steep(z, u); half(u) = (h = (maximum(u) + minimum(u))/2; j = findlast(<(h), u); z[j] + (h - u[j])/(u[j+1] - u[j])*(z[j+1] - z[j]))
        @printf("   x %.2f  steepest slope: tunnel %6.1f, ours %6.1f U a chord; thickness from it %.4f, %.4f; height of the mean speed %.4f, %.4f; speeds off by %.4f\n", x, steep(z, u), steep(z, v), g(u), g(v), half(u), half(v), sqrt(sum(abs2, v .- u)/length(u))); end; end
