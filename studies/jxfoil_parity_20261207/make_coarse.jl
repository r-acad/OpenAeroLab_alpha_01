# Coarse test sections for stage 5c (corner refinement needs a file with few points): the NACA 4412 of the package repanelled
# to 41 points, and the N66 section with every second point (80 points).
#   julia --startup-file=no --project=<worktree JXfoil> make_coarse.jl
using JXfoil, Printf
here = @__DIR__
wr(p, af) = open(p, "w") do io; println(io, af.name); for i in eachindex(af.x); @printf(io, "%12.7f %12.7f\n", af.x[i], af.y[i]); end; end
a = repanel_airfoil(naca4_airfoil(4412); npan = 41, name = "N4412 41 points"); wr(joinpath(here, "sections", "n4412c.dat"), a)
b = load_airfoil(joinpath(here, "sections", "n66.dat")); k = vcat(collect(1:2:length(b.x)-1), length(b.x))
wr(joinpath(here, "sections", "n66c.dat"), Airfoil("N66 every second point", b.x[k], b.y[k]))
println(length(a.x), " and ", length(k), " points")
