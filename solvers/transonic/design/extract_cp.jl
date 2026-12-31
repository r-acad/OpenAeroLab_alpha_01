# Stage 21: surface pressure and skin friction of the saved designs of an optimisation run, for the comparison of the start and the
# result. Reads opt/<tag>/iter_NN.jls (state and mesh nodes) and the run's job (for the free stream); writes
# opt/<tag>/<tag>_cp.csv with columns iteration, side (upper/lower), x, y, cp (first wall cells; x, y the wall face centres).
#   <flux env> julia --startup-file=no --project=src extract_cp.jl <results/job> <tag> [iterations, default first and last]
include(joinpath(@__DIR__, "..", "exact", "exact_lin.jl"))
jobdir = joinpath(CAMPAIGN, ARGS[1]); tag = ARGS[2]; dir = joinpath(get(ENV, "TRANSONIC_DESIGNS", joinpath(@__DIR__, "runs")), tag)
its = sort([parse(Int, m.captures[1]) for m in filter(!isnothing, match.(r"^iter_(\d+)\.jls$", readdir(dir)))])
want = length(ARGS) > 2 ? parse.(Int, ARGS[3:end]) : [its[1], its[end]]
L0 = load_job(jobdir; level=2, vortex=true); s = L0.s
cs2 = Float64(M._gas_cs2(eltype(s.rho))); pinf = Float64(s.rho_inf) * cs2 * Float64(s.T_inf); q = 0.5 * Float64(s.rho_inf) * (Float64(s.uxi)^2 + Float64(s.uyi)^2)
open(joinpath(dir, tag * "_cp.csv"), "w") do io
    println(io, "iteration,side,x,y,cp")
    for it in want
        r = deserialize(joinpath(dir, @sprintf("iter_%02d.jls", it))); nd = r.nodes; NI = nd.NI; NJ = nd.NJ
        Q = reshape(view(r.x, 1:NV*NI*NJ), NV, NI, NJ)
        faces = nd.NIW+1:nd.NIW+nd.NIF; xf = [0.5 * (nd.X[i, 1] + nd.X[i+1, 1]) for i in faces]; yf = [0.5 * (nd.Y[i, 1] + nd.Y[i+1, 1]) for i in faces]
        knose = argmin(xf)
        for (k, i) in enumerate(faces)
            cp = (Q[1, i, 1] * cs2 * Q[4, i, 1] - pinf) / q
            @printf(io, "%d,%s,%.8f,%.8f,%.6f\n", it, k >= knose ? "upper" : "lower", xf[k], yf[k], cp)
        end
        println("iteration ", it, ": C_D ", r.cd, ", lowest C_p ", minimum((Q[1, i, 1] * cs2 * Q[4, i, 1] - pinf) / q for i in faces))
    end
end
println("wrote ", joinpath(dir, tag * "_cp.csv"))
