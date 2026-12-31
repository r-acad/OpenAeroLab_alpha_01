# flips2.jl <solver folder> <section> <Re> <cap s> <separation> <angle> : one processor run on the design mesh (TRIP = its transition points); in which cells does a1 switch from step to step over the last 60 steps, and how much do the loads move?
include("flips.jl"); foil = joinpath(SEC, ARGS[2]*".dat"); c = setup(foil, ARGS[3], 0, ARGS[5], parse(Float64, ARGS[6])); m = c.m; H = Vector{Float32}[]; t0 = time()
on = (s, r, l) -> (length(H) >= 60 && popfirst!(H); push!(H, Float32.(Array(c.w.turb.a1))); r.step % 25 == 0 && (@printf("%5d %6.0f s  CL %.6f CD %.6f R %.2e k %.2e w %.2e  switched %d\n", r.step, time() - t0, r.CL, r.CD, r.steady, r.steady_k, r.steady_w, length(H) > 1 ? count(H[end] .!= H[end-1]) : 0); flush(stdout)))
r = P.freeair_steady!(c.st, c.m, c.bc, c.cfg, c.fs; wall_cap=parse(Float64, ARGS[4]), vortex=c.pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=c.w, on_step=on)
println(r.outcome, " ", r.nstep, " steps CL ", r.loads.CL, " CD ", r.loads.CD); n = zeros(Int, m.nc); for i in 2:length(H); n .+= H[i] .!= H[i-1]; end
P.turb_update!(c.w, c.m, c.st, c.bc, c.cfg); w = c.w; T = w.turb; x(i) = Array(m.xc)[i]; y(i) = Array(m.yc)[i]
println("cells that switched in the last ", length(H) - 1, " steps: ", count(>(0), n)); for i in sort(findall(>(0), n); by=i -> -n[i])[1:min(end, 40)]
    S = sqrt(2*(w.gux[i]^2 + w.gvy[i]^2) + (w.guy[i] + w.gvx[i])^2); @printf("  cell %d x %.4f y %.5f switched %d times, S F2/w %.4f a1 now %.3f\n", i, x(i), y(i), n[i], S*T.F2[i]/T.w[i], Array(T.a1)[i]); end
