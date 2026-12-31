# Shape of the difference between XFOIL's tolerance (gdes_xfoil_tol/, tol 1e-5) and the converged result (gdes/, tol 1e-12): the
# largest difference and the largest jump of the difference between neighbouring points (normal distance, by y at fixed index).
using Printf
rd(p) = (v = [parse.(Float64, split(l)) for l in readlines(p)[2:end]]; (first.(v), last.(v)))
for tag in ("n66_tset", "n66_tfac", "n66_high", "n66_lera", "c9_tset", "c9_high", "flap_tset")
    a = rd(joinpath(@__DIR__, "gdes_xfoil_tol", "j_$tag.dat")); b = rd(joinpath(@__DIR__, "gdes", "j_$tag.dat"))
    d = hypot.(a[1] .- b[1], a[2] .- b[2]); dy = a[2] .- b[2]
    jump = maximum(abs.(diff(dy))); i = argmax(abs.(diff(dy)))
    @printf("%-10s largest difference %.2e at x %.3f; largest jump between neighbours %.2e at x %.3f; points off by more than 1e-6: %d of %d\n",
            tag, maximum(d), b[1][argmax(d)], jump, b[1][i], count(>(1e-6), d), length(d))
end
