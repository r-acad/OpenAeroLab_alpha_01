# no_transition.jl : does the plain solver itself return converged answers whose transition cannot be found (NaN)? Six sections, single solves and polars.   julia --project=<JXfoil> no_transition.jl
using JXfoil, Printf
function points(file)   # two columns, header lines skipped, turned and scaled to chord 1 on the nose-to-tail line, upper side first
    q = [parse.(Float64, split(l)[1:2]) for l in eachline(file) if length(split(l)) >= 2 && all(t -> tryparse(Float64, t) !== nothing, split(l)[1:2])]
    k = findfirst(i -> q[i][1] - q[i-1][1] < -.5, 2:length(q)); k !== nothing && (q = vcat(reverse(q[1:k]), q[k+1][1:1] == q[1][1:1] && q[k+1][2] == q[1][2] ? q[k+2:end] : q[k+1:end]))
    x = first.(q); y = last.(q); xe = (x[1] + x[end]) / 2; ye = (y[1] + y[end]) / 2; i = argmax(hypot.(x .- xe, y .- ye)); c = hypot(xe - x[i], ye - y[i]); ca = (xe - x[i]) / c; sa = (ye - y[i]) / c
    X = ((x .- x[i]) .* ca .+ (y .- y[i]) .* sa) ./ c; Y = (-(x .- x[i]) .* sa .+ (y .- y[i]) .* ca) ./ c
    sum(Y[1:i]) / i < sum(Y[i:end]) / (length(Y) - i + 1) && (reverse!(X); reverse!(Y))
    return Airfoil(splitext(basename(file))[1], X, Y)
end
n4(c) = xfoil_naca4_airfoil(c; npan = 400)
const S = [("0012", naca4_airfoil(12), 3e6), ("4415", naca4_airfoil(4415), 1e6), ("23015", xfoil_naca5_airfoil(23015), 9e6), ("2412", naca4_airfoil(2412), 2e5), ("0015", naca4_airfoil(15), 3e6), ("C97_1", points(joinpath(@__DIR__, "..", "..", "..", "01_PUBLIC_PROJECT_REPOSITORY", "designs", "hydrofoil_C97", "positions", "position_1_points.dat")), 8.2e6)]
const A = collect(-2.0:0.25:12.0); bad(r) = r.provenance.converged && !(isfinite(r.top_xtr) && isfinite(r.bot_xtr))
for (n, f, re) in S
    c = b = 0; for a in A; r = solve_coupled_case_viscal(f, a; check=:never, reynolds=re); c += r.provenance.converged; bad(r) && (b += 1; @printf("   %s single %.2f: lift %.5f transition %.4f %.4f\n", n, a, r.cl, r.top_xtr, r.bot_xtr)); end
    P = solve_coupled_polar_viscal(f, A; reynolds=re); R = hasproperty(P, :cases) ? P.cases : P; cp = count(r -> r.provenance.converged, R); for r in R; bad(r) && @printf("   %s polar: lift %.5f transition %.4f %.4f\n", n, r.cl, r.top_xtr, r.bot_xtr); end
    @printf("%-6s single: %d converged, %d without a transition; polar: %d converged, %d without\n", n, c, b, cp, count(bad, R)); flush(stdout)
end
