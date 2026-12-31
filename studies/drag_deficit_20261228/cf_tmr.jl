# cf_tmr.jl: wall friction of the upper side, fully turbulent NACA 4412 at 13.87 degrees, Re 1.52e6: our solver (stall_correction_20261227, tmr4412_plain) against NASA's CFL3D with the same model
using Printf
const D = joinpath(@__DIR__, "../stall_correction_20261227"); rd(f) = [v for v in (tryparse.(Float64, split(l)) for l in eachline(f)) if length(v) >= 2 && !any(isnothing, v)]
N = sort([(Float64(v[1]), Float64(v[2])) for v in rd(joinpath(D, "reference/tmr_naca4412/n4412_cfl3d_cfupper_sst.dat"))]); W = [parse.(Float64, split(l, ',')) for l in Iterators.drop(eachline(joinpath(D, "results/runs/tmr4412_plain_turb_13.87.toml.surface.csv")), 1)]; i0 = argmin([w[3] for w in W]); U = sort([(w[3], w[7]) for w in W[i0:end]])
at(T, x) = (i = findfirst(t -> t[1] >= x, T); a = T[i-1]; b = T[i]; a[2] + (b[2] - a[2])*(x - a[1])/(b[1] - a[1])); s = sign(at(U, .3))
r = Float64[]; for x in (.05, .1, .15, .2, .3, .4, .5, .6, .7, .8); a, b = 1e3*s*at(U, x), 1e3*at(N, x); x <= .6 && push!(r, a/b); @printf("  x %.2f  ours %.3f  NASA %.3f  %+.1f %%\n", x, a, b, 100*(a/b - 1)); end; @printf("mean 0.05 to 0.60: %+.1f %%\n", 100*(sum(r)/length(r) - 1))
