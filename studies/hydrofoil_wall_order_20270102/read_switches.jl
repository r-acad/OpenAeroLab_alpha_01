# read_switches.jl : C97 with the seven second-order switches on (r2w...) against the stored flows (r2k...), rules S1 to S4 of PLAN.md, second part. Functions of hydrofoil_family_20270102/read_family.jl.
#   julia --startup-file=no --project=<public repository>/src read_switches.jl
const FAMILY = joinpath(@__DIR__, "..", "hydrofoil_family_20270102")
let t = read(joinpath(FAMILY, "read_family.jl"), String)
    t = t[1:findfirst("const COND", t).start-1]
    t = replace(t, "@__DIR__" => repr(FAMILY), "mesh == \"m\" ? [\"r2k" => "mesh == \"w\" ? [\"r2w\$(k)_\$s\" for s in (\"m\", \"0\", \"p\")] : mesh == \"m\" ? [\"r2k",
        "out(tag) = startswith(tag, \"r2k\")" => "out(tag) = startswith(tag, \"r2w\") ? joinpath($(repr(@__DIR__)), \"out\", tag * \".out\") : (startswith(tag, \"r2k\") && isfile(joinpath(V, \"cross_20261230\", tag * \".out\")))")
    include_string(Main, t, "read_family.jl")
end
word(b) = b ? "met" : "MISSED"; U = Dict{Int,Vector{Float64}}(); R = Dict{Int,Any}()
for (k, cl0, sig) in ((1, .50, .52), (2, .26, .38), (3, .19, .33), (4, .37, .44), (5, .18, .33), (6, .13, .32))      # lifts and boiling limits of the six conditions
    off, on = condition("m", k, cl0, sig), condition("w", k, cl0, sig); (off === nothing || on === nothing) && (println("condition $k: not complete"); continue); R[k] = (off, on, sig)
    c, f = condition("c", k, cl0, sig), condition("f", k, cl0, sig); c === nothing || f === nothing || (U[k] = [uncertainty(c.room[i], off.room[i], f.room[i])[2] for i in 1:3])
    for (n, r) in (("off", off), ("on", on)); @printf("condition %d %-3s angle %.4f  room %+.5f (%s) %+.5f (%s) %+.5f (%s)  drag %.6f  worst residual %.1e\n", k, n, r.a0, r.room[1], r.place[1], r.room[2], r.place[2], r.room[3], r.place[3], r.drag, r.res); end
end
isempty(R) && exit()
println("\nS1 settled: ", word(length(R) == 6 && all(r -> r[2].res < 2e-9, values(R)))); big = isempty(U) ? NaN : maximum(maximum, values(U))
for k in sort(collect(keys(R))); off, on, _ = R[k]; u = get(U, k, fill(big, 3)); d = on.room .- off.room
    @printf("condition %d: room moves by %+.5f %+.5f %+.5f, allowed %.5f %.5f %.5f: S2 %s;  drag %+.2f %%: S3 %s;  S4 %s\n", k, d..., u..., any(isnan, u) ? "no uncertainty yet" : word(all(abs.(d) .<= u)), 100(on.drag/off.drag - 1), word(abs(on.drag/off.drag - 1) <= .01), word(all(sign.(on.room) .== sign.(off.room)))); end
