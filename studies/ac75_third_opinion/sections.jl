# sections.jl: the six flapped sections of iteration 42 (A1's exact outlines) as files for the app: chord, incidence reference, trailing edge gap, curvature check
using Printf
const A1 = normpath(joinpath(@__DIR__, "..", "cav_newton_20261122", "ac75f", "after", "a1", "it42")); mkpath(joinpath(@__DIR__, "sections"))
for k in 1:6
    P = [parse.(Float64, split(l)) for l in readlines(joinpath(A1, "it42_p$(k)_section_points.dat"))[2:end]]
    x, y = first.(P), last.(P); i = argmin(x); te = ((x[1]+x[end])/2, (y[1]+y[end])/2)
    c = hypot(te[1]-x[i], te[2]-y[i]); rot = -atand(te[2]-y[i], te[1]-x[i])
    # the app's reader needs a unit chord on the axis: rotate by rot, scale by 1/c about the leading edge; incidence(app) = incidence(section frame) + rot, lift on the unit nominal chord = lift(app) * c
    X = @. ((x-x[i])*cosd(rot) - (y-y[i])*sind(rot))/c; Y = @. ((x-x[i])*sind(rot) + (y-y[i])*cosd(rot))/c
    open(joinpath(@__DIR__, "sections", "p$k.dat"), "w") do io
        println(io, "AC75F IT42 P$k"); foreach(j -> @printf(io, "%.12f %.12f\n", X[j], Y[j]), eachindex(X))
    end
    @printf("p%d points %d chord %.9f incidence(app) - incidence(section) %+.6f deg, gap %.2e, leading edge x min after %.2e, t/c %.5f\n", k, length(x), c, rot, hypot(x[1]-x[end], y[1]-y[end]), minimum(X), maximum(Y)-minimum(Y))
end
