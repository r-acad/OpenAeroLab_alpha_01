# profiles.jl [surface tags]: NACA 4412 at 13.87 degrees, Re 1.52e6, tripped (Coles and Wadcock's flying hot wire): displacement and momentum thickness of the measured layer at six stations near the tail against NASA's CFL3D with the same turbulence model
# (reference/tmr_naca4412). The files give u, v along lines nearly normal to the wall, over a reference speed; the edge speed is the largest speed on the measured line, the same end for both.
using Printf
const D = joinpath(@__DIR__, "../stall_correction_20261227/reference/tmr_naca4412")
function zones(f); Z = Pair{Float64,Vector{Vector{Float64}}}[]; for l in eachline(f); m = match(r"ZONE.*x=\s*(\.\d+)", l); m === nothing || (push!(Z, parse(Float64, m[1]) => Vector{Float64}[]); continue); v = tryparse.(Float64, split(l)); isempty(Z) || isempty(v) || any(isnothing, v) || push!(Z[end][2], Float64.(v)); end; Z; end
function layer(P, hmax)
    x0, y0 = P[1][1], P[1][2]; h = [hypot(p[1] - x0, p[2] - y0) for p in P]; I = findall(<=(hmax), h); h = h[I]; ex, ey = (P[I[end]][1] - x0)/h[end], (P[I[end]][2] - y0)/h[end]; q = [p[3]*ey - p[4]*ex for p in P[I]]   # speed along the wall: square to the line
    ue = maximum(q); k = argmax(q); d = t = 0.; for j in 1:k-1; dh = h[j+1] - h[j]; r, s = q[j]/ue, q[j+1]/ue; d += dh*(2 - r - s)/2; t += dh*(r*(1 - r) + s*(1 - s))/2; end; (; d, t, ue, edge=h[k], rev=minimum(q)/ue); end
E = zones(joinpath(D, "exp.profiles.new.dat")); C = zones(joinpath(D, "n4412_cfl3d_vel_sst.dat"))
println("station: measured displacement, momentum thickness (x1e3), H, slowest speed; NASA's code with SST: the same, and its loss over the measured")
for ((x, P), (_, Q)) in zip(E, C); hm = hypot(P[end][1] - P[1][1], P[end][2] - P[1][2]); a, b = layer(P, hm), layer(Q, hm); @printf("  %.4f  %7.2f %6.2f %5.2f %+.3f   |  %7.2f %6.2f %5.2f %+.3f  | displacement %+.1f %%  momentum %+.1f %%  edge %.4f %.4f line %.4f ue %.3f %.3f\n", x, 1e3a.d, 1e3a.t, a.d/a.t, a.rev, 1e3b.d, 1e3b.t, b.d/b.t, b.rev, 100*(b.d/a.d - 1), 100*(b.t/a.t - 1), a.edge, b.edge, hm, a.ue, b.ue); end
