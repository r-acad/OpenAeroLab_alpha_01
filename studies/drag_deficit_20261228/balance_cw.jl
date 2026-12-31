# balance_cw.jl: the momentum balance of the layer between the hot-wire stations (Coles and Wadcock, NACA 4412, 13.87 degrees), measured and by NASA's code with SST. Growth of theta against friction (NASA's, small here) plus the pressure rise, -(H + 2) theta dUe/Ue.
# What the calculation closes and the measurement does not is loss that the simple balance leaves out: normal stresses of the turbulence, pressure change across the layer, flow that is not two-dimensional.
using Printf
let s = read(joinpath(@__DIR__, "profiles.jl"), String); a = first(findfirst("const D =", s)); b = first(findfirst("E = zones", s)); include_string(Main, s[a:b-1]); end
E = zones(joinpath(D, "exp.profiles.new.dat")); C = zones(joinpath(D, "n4412_cfl3d_vel_sst.dat")); hm = [hypot(P[end][1] - P[1][1], P[end][2] - P[1][2]) for (_, P) in E]
cf = [parse.(Float64, split(l)) for l in eachline(joinpath(D, "n4412_cfl3d_cfupper_sst.dat")) if all(t -> tryparse(Float64, t) !== nothing, split(l)) && !isempty(split(l))]; cfa(x) = cf[argmin([abs(c[1] - x) for c in cf])][2]
# edge speed: the largest speed on the line, and, against its scatter, the speed at one fixed height above the layer
for (nm, Z) in (("measured", E), ("NASA, SST", C)); L = [layer(P, h) for ((_, P), h) in zip(Z, hm)]; println(nm); G = R = F_ = 0.
    for i in 1:length(L)-1; a, b = L[i], L[i+1]; (x1, P), (x2, Q) = Z[i], Z[i+1]; ds = hypot(Q[1][1] - P[1][1], Q[1][2] - P[1][2]); H = (a.d/a.t + b.d/b.t)/2; t = (a.t + b.t)/2; g = b.t - a.t; p = -(H + 2)*t*(b.ue - a.ue)/((a.ue + b.ue)/2); f = cfa((x1 + x2)/2)/2*ds/(a.ue^2 + b.ue^2)*2
        @printf("   %.3f to %.3f: theta x1e3 grows %6.2f, pressure rise asks %6.2f, friction %5.2f, left over %+6.2f\n", x1, x2, 1e3g, 1e3p, 1e3f, 1e3(g - p - f)); G += g; R += p; F_ += f; end
    @printf("   all: grows %.2f, asked %.2f, left over %+.2f\n", 1e3G, 1e3(R + F_), 1e3(G - R - F_)); end
