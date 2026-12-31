# Largest coordinate change between the opposite-point tolerance of XFOIL (1e-5; gdes/j_*.dat of `battery_gdes.jl 1e-5` copied to gdes_xfoil_tol/)
# and 1e-12 (gdes/j_*.dat after `battery_gdes.jl 1e-12`).
using Printf
rd(p) = (v = [parse.(Float64, split(l)) for l in readlines(p)[2:end]]; (first.(v), last.(v)))
worst = 0.0; wt = ""
for f in sort(readdir(joinpath(@__DIR__, "gdes_xfoil_tol")))
    a = rd(joinpath(@__DIR__, "gdes_xfoil_tol", f)); b = rd(joinpath(@__DIR__, "gdes", f))
    d = max(maximum(abs.(a[1] .- b[1])), maximum(abs.(a[2] .- b[2])))
    d > 1e-9 && @printf("%-18s %.2e\n", f, d)
    if d > worst; global worst = d; global wt = f; end
end
@printf("largest change of a coordinate between tol 1e-5 and 1e-12: %.2e (%s)\n", worst, wt)
