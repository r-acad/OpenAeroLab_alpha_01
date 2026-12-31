using JXfoil, Printf
af = load_airfoil(ARGS[1]); a = corner_angles(af).angles
r = refine_corners(af; atol = 4.0).airfoil; b = corner_angles(r).angles
for (nm, s, an) in (("file", af, a), ("after CADD 4", r, b))
    k = [i for i in eachindex(s.x) if 0.6 < s.x[i] < 0.9 && abs(an[i]) > 2.0]
    println(nm, ": ", join([@sprintf("i %d x %.4f y %.4f angle %.3f", i, s.x[i], s.y[i], an[i]) for i in k], " | "))
end
