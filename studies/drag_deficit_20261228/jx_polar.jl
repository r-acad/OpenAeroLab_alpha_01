# jx_polar.jl CASE [ncrit]: the panel method's drag, transition and wall friction from 2 to 12 degrees, for comparison at the same lift with the flow solver and the tunnel. Writes results/jx_<case>_n<ncrit>.csv and, at 4, 6, 8 degrees (0012: 8, 10, 12), the layer along the surface
using JXfoil, Printf
const CASES = Dict("nlf0416" => ("../stall_correction_20261227/sections/nlf0416.dat", 4e6, "free"), "naca4412" => ("../stall_correction_20261227/sections/naca4412.dat", 3e6, "free"), "0012" => ("../stall_test_set_20261227/sections/naca0012.dat", 6e6, "turb"),
    "s814" => ("../stall_test_set_20261227/sections/s814.dat", 1.5e6, "free"), "s805" => ("../stall_test_set_20261227/sections/s805.dat", 1e6, "free"), "618" => ("../stall_test_set_20261227/sections/naca633618.dat", 1.5e6, "free"))
pts(f) = (P = [parse.(Float64, split(l)) for l in eachline(f) if length(split(l)) == 2 && all(x -> tryparse(Float64, x) !== nothing, split(l))]; ([p[1] for p in P], [p[2] for p in P]))
function main(c, n)
    file, re, layer = CASES[c]; f = JXfoil.Airfoil(c, pts(joinpath(@__DIR__, file))...); S = nothing; o = open(joinpath(@__DIR__, "results", @sprintf("jx_%s_n%g.csv", c, n)), "w"); println(o, "alpha,cl,cd,cdf,xtu,xtl")
    for a in 0.:1.:13.
        r = try; JXfoil.solve_coupled_case_viscal(f, a; reynolds=re, ncrit=n, (layer == "turb" ? (; xtr_top=.05, xtr_bot=.05) : (;))..., (S === nothing ? (;) : (; continuation_seed=S))...); catch e; println("  ", a, " error ", first(sprint(showerror, e), 160)); nothing; end
        r === nothing && continue; S === nothing && println(join(propertynames(r), ' '), "\n UPPER ", join(propertynames(r.upper), ' ')); r.provenance.converged || (println("  $a not converged"); continue); S = r
        cdf = hasproperty(r, :cd_friction) ? r.cd_friction : hasproperty(r, :cdf) ? r.cdf : NaN; println(o, join((a, r.cl, r.cd, cdf, r.top_xtr, r.bot_xtr), ',')); @printf("%s N %g %5.1f cl %.4f cd %.5f cdf %.5f xtr %.4f %.4f\n", c, n, a, r.cl, r.cd, cdf, r.top_xtr, r.bot_xtr); flush(stdout)
    end; close(o)
end
main(ARGS[1], length(ARGS) > 1 ? parse(Float64, ARGS[2]) : 9.)
