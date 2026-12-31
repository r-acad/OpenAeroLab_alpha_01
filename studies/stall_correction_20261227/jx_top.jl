# jx_top.jl CASE: the panel method's largest lift for one of the study's cases (JXfoil of the main checkout, processor), as a second method whose errors differ from the RANS model's.
# One process per case; every angle is printed as it is solved; stops when the lift is 3 % below its largest value or at 19 deg.
using JXfoil, Printf
const CASES = Dict("nlf_free" => ("nlf0416", 4e6, "free"), "nlf_turb" => ("nlf0416", 4e6, "turb"), "naca_free" => ("naca4412", 3e6, "free"), "naca_turb" => ("naca4412", 3e6, "turb"), "naca_nasa" => ("naca4412", 1.52e6, "turb"))
pts(f) = (P = [parse.(Float64, split(l)) for l in eachline(f) if length(split(l)) == 2 && all(x -> tryparse(Float64, x) !== nothing, split(l))]; ([p[1] for p in P], [p[2] for p in P]))
function main(c, from=0.)
    n, re, layer = CASES[c]; f = JXfoil.Airfoil(n, pts(joinpath(@__DIR__, "sections", n*".dat"))...); S = nothing; top = -Inf; at = NaN
    @printf("%s: %s Re %.2e %s, %d points\n", c, n, re, layer, length(f.x)); flush(stdout)
    for a in filter(>=(from), [4., 8., 10., 11., 12., 13., 14., 15., 16., 17., 18., 19.])
        t = time()
        r = try; JXfoil.solve_coupled_case_viscal(f, a; reynolds=re, ncrit=9., (layer == "turb" ? (; xtr_top=.01, xtr_bot=.01) : (;))..., (S === nothing ? (;) : (; continuation_seed=S))...); catch e; println("  ", a, " error ", first(sprint(showerror, e), 120)); nothing; end
        r === nothing && (flush(stdout); continue)
        ok = r.provenance.converged; @printf("  %5.1f cl %.4f %s %.1f s\n", a, r.cl, ok ? "converged" : "NOT converged", time() - t); flush(stdout)
        ok || continue; S = r; r.cl > top && ((top, at) = (r.cl, a)); r.cl < .97top && break
    end
    @printf("%s: largest %.4f at %.1f\n", c, top, at)
end
main(ARGS[1], length(ARGS) > 1 ? parse(Float64, ARGS[2]) : 0.)
