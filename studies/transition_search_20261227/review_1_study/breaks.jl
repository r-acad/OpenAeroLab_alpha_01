using DelimitedFiles, Printf
R(k) = readdlm(joinpath(@__DIR__, "results", "runs", k*".toml.history.csv"), ',', header=true)[1]
for (k, m, t) in (("T1_07_a1.762808_n9", 678, 734), ("T1_07_a1.762808_n9", 1905, 1961), ("T1_07_a1.762808_n9", 1963, 2022), ("T1_04_a1.813400_n9", 931, 992))
    A = R(k); i = findfirst(==(m), A[:, 1]); j = findfirst(==(t), A[:, 1]); c = A[i-1, 7]
    println(k, " move seen at step ", m, " taken back at ", t, "; drag before ", c)
    for q in unique(vcat(i:10:j, j)); @printf("   %5d R %.2e k %.2e w %.2e CL %.5f CD %.6f (%+.2f %%)\n", A[q,1], A[q,2], A[q,3], A[q,4], A[q,6], A[q,7], 100*(A[q,7]/c-1)); end
end
