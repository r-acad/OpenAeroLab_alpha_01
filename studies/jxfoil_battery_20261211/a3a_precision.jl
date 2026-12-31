# W1.10 battery, descriptive diagnostic of A3a (after the reading, not a registered check): the inviscid dual derivative of
# test_inviscid.jl (directions 1 and 2) against central differences of six steps, with and without repanelling, in the default
# precision (Float32 regions) and in the verification precision (Float64 regions, by overloading JXfoil._ptype).
#   julia --startup-file=no --project=<public>/third_party/JXfoil a3a_precision.jl > out/A3a_precision.txt
using JXfoil, ForwardDiff, Printf
const Tg = JXfoilTag
af = naca4_airfoil(12); x0 = copy(af.x); y0 = copy(af.y); a0 = 5.0
dyv(k) = k == 1 ? y0 : 0.01 .* sin.(pi .* clamp.(x0, 0, 1))
function run(label)
    for rep in (true, false), k in (1, 2)
        D = ForwardDiff.Dual{Tg,Float64,1}
        yd = [D(y0[i], ForwardDiff.Partials((dyv(k)[i],))) for i in eachindex(y0)]; xd = [D(x0[i], ForwardDiff.Partials((0.0,))) for i in eachindex(x0)]
        g = ForwardDiff.partials(solve_inviscid_case(Airfoil(af.name, xd, yd), a0; repanel = rep).cl)[1]
        cl(h) = solve_inviscid_case(Airfoil(af.name, x0, y0 .+ h .* dyv(k)), a0; repanel = rep).cl
        fds = [(h, (cl(h) - cl(-h)) / (2h)) for h in (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5)]
        @printf("%s repanel %-5s direction %d: dual %.7f | FD %s\n", label, rep, k, g, join([@sprintf("h %.0e %.7f", h, f) for (h, f) in fds], ", "))
    end
end
run("default     ")
JXfoil._ptype(::Type{Float32}, ::Type{<:Real}) = Float64
JXfoil._ptype(::Type{Float32}, ::Type{ForwardDiff.Dual{T,V,N}}) where {T,V,N} = ForwardDiff.Dual{T,Float64,N}
run("verification")
