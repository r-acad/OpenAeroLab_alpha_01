# which_n.jl: at every measured lift, the panel method's drag for the transition numbers N = 3, 5, 7, 9 over the measured drag; and the N that would match it (straight line in N). julia --startup-file=no which_n.jl
using Printf, Statistics
const M = [split(l, ',') for l in eachline(joinpath(@__DIR__, "../stall_test_set_20261227/measured_drag.csv")) if !startswith(l, "#") && !startswith(l, "section")]
tab(c, n) = (f = joinpath(@__DIR__, "results", "jx_$(c)_n$n.csv"); isfile(f) ? [parse.(Float64, split(l, ',')) for l in Iterators.drop(eachline(f), 1)] : [])
function at(T, cl, k); i = findfirst(j -> T[j][2] <= cl <= T[j+1][2], 1:length(T)-1); i === nothing ? NaN : T[i][k] + (T[i+1][k] - T[i][k])*(cl - T[i][2])/(T[i+1][2] - T[i][2]); end
for (c, sec, top) in (("nlf0416", "nlf0416", 1.55), ("naca4412", "naca4412", 1.35), ("618", "naca633618", 1.30), ("s814", "s814", 1.2), ("s805", "s805", 1.0))
    T = Dict(n => tab(c, n) for n in (3, 5, 7, 9)); P = sort([(parse(Float64, r[5]), parse(Float64, r[6])) for r in M if r[1] == sec && r[2] == "free"]); println("\n$sec   lift, measured drag; panel drag over measured, less one, N = 3, 5, 7, 9; upper transition N = 3, 5, 7, 9; N that matches")
    Ns = Float64[]
    for (cl, cd) in P; cl <= top || continue; d = [at(T[n], cl, 3) for n in (3, 5, 7, 9)]; x = [at(T[n], cl, 5) for n in (3, 5, 7, 9)]; r = 100 .*(d ./cd .- 1); any(isnan, d) && continue
        k = findfirst(i -> (r[i] - 0)*(r[i+1] - 0) <= 0, 1:3); N = k === nothing ? (r[1] < 0 ? -Inf : Inf) : 2k + 1 + 2*r[k]/(r[k] - r[k+1]); push!(Ns, N)
        @printf("  %.3f %.5f  %s   %s   N %s\n", cl, cd, join([@sprintf("%+6.1f", v) for v in r], " "), join([@sprintf("%.3f", v) for v in x], " "), N == -Inf ? "below 3" : N == Inf ? "above 9" : @sprintf("%.1f", N)); end
    isempty(Ns) || println("  median N ", median(Ns))
end
