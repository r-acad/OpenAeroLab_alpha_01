# tail_t.jl <run>...: the march of a run in blocks: residual, k, w, lift and drag every so many steps
using DelimitedFiles, Printf
for k in ARGS
    A, h = readdlm(joinpath(@__DIR__, "results", "runs", k*".toml.history.csv"), ',', header=true); n = size(A, 1); println(k, " rows ", n)
    st = max(1, n ÷ 44); for i in 1:st:n; println(@sprintf("  %5d  R %.2e  k %.2e  w %.2e  vortex %.1e  CL %.5f  CD %.6f", A[i, 1:7]...)); end
end
