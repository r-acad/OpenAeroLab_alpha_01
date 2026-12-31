# tail_h.jl <result file> ...: the march in blocks: residual, k, w, lift, drag
using DelimitedFiles, Printf
for f in ARGS
    A = readdlm(f*".history.csv", ',', header=true)[1]; n = size(A, 1); println(f, " rows ", n); st = max(1, n ÷ 24)
    for i in 1:st:n; println(@sprintf("  %5d  R %.2e  k %.2e  w %.2e  CL %.5f  CD %.6f", A[i, 1], A[i, 2], A[i, 3], A[i, 4], A[i, 6], A[i, 7])); end
end
