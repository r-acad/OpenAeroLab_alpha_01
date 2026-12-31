# Mach number (stage 2): battery_mach_jx.txt against battery_mach_xf.txt, point by point.
#   julia --startup-file=no compare_mach.jl battery_mach_xf.txt battery_mach_jx.txt
using Printf
function rows(f)
    out = Tuple{String,Vector{Float64},Bool}[]; case = ""
    for l in eachline(f)
        startswith(l, "#") && (case = strip(l[2:end]); continue)
        startswith(l, "a ") || continue
        w = split(l); push!(out, (case, parse.(Float64, [w[2], w[4], w[6], w[8], w[10], w[11]]), !occursin("NOT CONVERGED", l)))
    end
    out
end
X = rows(ARGS[1]); J = rows(ARGS[2]); length(X) == length(J) || error("different point counts")
g = zeros(5); n = 0; nx = 0; nj = 0; odd = String[]
for (x, j) in zip(X, J)
    (x[1] == j[1] && x[2][1] == j[2][1]) || error("points out of step")
    x[3] || (global nx += 1; continue)
    j[3] || (global nj += 1; continue)
    d = abs.(x[2][2:6] .- j[2][2:6])
    if d[1] > 1e-3 || d[3] > 3e-5
        push!(odd, @sprintf("%s, alpha %.1f: XFOIL C_L %.4f C_D %.5f x_tr %.4f %.4f; JXfoil C_L %.4f C_D %.5f x_tr %.4f %.4f", x[1], x[2][1], x[2][2], x[2][4], x[2][5], x[2][6], j[2][2], j[2][4], j[2][5], j[2][6])); continue
    end
    global n += 1; g .= max.(g, d)
end
@printf("%d points; XFOIL itself not converged on %d (left out); JXfoil not converged on %d more\n", length(X), nx, nj)
@printf("%d points compared: largest gaps C_L %.4f, C_m %.4f, C_D %.5f, x_tr upper %.4f, lower %.4f\n", n, g...)
println(length(odd), " point(s) on another state:"); foreach(o -> println("  ", o), odd)
