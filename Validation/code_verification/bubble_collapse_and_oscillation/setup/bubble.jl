# bubble.jl <folder> : a single bubble with the equations of src/cmesh/cmesh_rayleigh_plesset.jl, advanced by a fourth-order Runge-Kutta scheme.
#   julia --startup-file=no Validation/code_verification/bubble_collapse_and_oscillation/setup/bubble.jl my_results
# (1) an empty bubble collapses under a steady overpressure; (2) a gas bubble, one per cent too large, swings about its radius at rest. Writes collapse.csv, oscillation.csv, steps.csv and times.csv.
# Time is given in units of R0 sqrt(density / pressure), the radius in units of R0, so the values do not depend on the units used inside.
using Printf
const LBM_F = Float32; const F = Float32                              # the solver's own precision
include(joinpath(@__DIR__, "..", "..", "..", "..", "src", "cmesh", "cmesh_rayleigh_plesset.jl"))
const R0 = 1f-3; const RHO = 0.975f0; const DP = 1f-2; const KAPPA = 1.4f0; const UNIT = Float64(R0) * sqrt(Float64(RHO) / Float64(DP))

"The bubble from radius R at rest for n steps of dt; p outside, pg the gas pressure at radius R0. Returns time and radius; stops when the radius falls below `stop`."
function advance(R, p, pg, dt, n; stop=0.0)
    acc(r, v) = (a = rp_rhs(Float32(r), Float32(v), p, 0f0, RHO, 0f0, 0f0, pg, R0, KAPPA); Float64(a[1]) - Float64(a[2]) * v - Float64(a[3]))
    v = 0.0; t = [0.0]; r = [R]
    for k in 1:n
        a1 = acc(R, v); a2 = acc(R + dt/2 * v, v + dt/2 * a1); a3 = acc(R + dt/2 * (v + dt/2 * a1), v + dt/2 * a2); a4 = acc(R + dt * (v + dt/2 * a2), v + dt * a3)
        R += dt * v + dt^2/6 * (a1 + a2 + a3); v += dt/6 * (a1 + 2a2 + 2a3 + a4); push!(t, k*dt); push!(r, R); R <= stop && break
    end
    t, r
end
out = isempty(ARGS) ? "." : ARGS[1]; mkpath(out); write_table(f, head, rows) = open(io -> (println(io, head); foreach(r -> println(io, join(r, ',')), rows)), joinpath(out, f), "w")
at(t, r, x) = (k = searchsortedlast(t, x); k == length(t) ? r[end] : r[k] + (r[k+1] - r[k]) * (x - t[k]) / (t[k+1] - t[k]))

# (1) collapse: time at which the radius falls below one hundredth
t, r = advance(Float64(R0), DP, 0f0, UNIT / 200000, 400000; stop=0.01R0); tc = t[end] / UNIT
write_table("collapse.csv", "time,radius", [(x, round(at(t, r, x * UNIT) / R0; digits=6)) for x in vcat(0:0.05:0.85, 0.87, 0.89, 0.9, 0.91)])
# the same with fewer steps: radius at the time 0.9
write_table("steps.csv", "steps,radius", [(n, @sprintf("%.7f", advance(Float64(R0), DP, 0f0, 0.9UNIT / n, n)[2][end] / R0)) for n in (10, 20, 40, 80, 160, 320, 640)])
# (2) oscillation: period from the third maximum to the first
T = 2pi / sqrt(3 * Float64(KAPPA)); t, r = advance(1.01R0, DP, DP, T * UNIT / 2000, 8000); m = [k for k in 2:length(r)-1 if r[k] > r[k-1] && r[k] >= r[k+1]]
write_table("oscillation.csv", "time,radius", [(round(x; digits=4), round(at(t, r, x * UNIT) / R0; digits=6)) for x in range(0, 3T; length=73)])
# (3) a bubble without gas must have no natural frequency
write_table("times.csv", "point,quantity,value", [(1, "time of collapse", round(tc; digits=6)), (2, "period of the oscillation", round((t[m[3]] - t[m[1]]) / 2UNIT; digits=5))])
write_table("no_gas.csv", "bubble,natural_frequency", [("without gas", rp_minnaert_omega2(R0, RHO, 0f0, 1f-6, KAPPA) <= 0 ? "none" : "wrong")])
println("collapse at ", tc, "; period ", (t[m[3]] - t[m[1]]) / 2UNIT, ", small swings ", T)
