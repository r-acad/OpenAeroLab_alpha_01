# The package tests' cambered section, naca4_airfoil(4412), as a file for XFOIL (ten decimals).
using JXfoil, Printf
af = naca4_airfoil(4412)
open(joinpath(@__DIR__, "sections", "n4412jx.dat"), "w") do io
    println(io, "NACA4412JX"); for i in eachindex(af.x); @printf(io, "%.10f %.10f\n", af.x[i], af.y[i]); end
end
println(length(af.x), " points")
