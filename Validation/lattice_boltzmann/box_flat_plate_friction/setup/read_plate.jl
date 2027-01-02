# read_plate.jl <result file .bin of hump.jl> <first chord of travel to read> <output name> : friction along the plate against the flat-plate law at the layer's own momentum thickness, and the layer's profiles one chord behind the inflow
#   writes <output name>_friction.csv and <output name>_profile.csv
using Printf
const FILE, FROM, OUT = ARGS[1], parse(Float64, ARGS[2]), ARGS[3]; lin(X, Y, x) = (k = searchsortedlast(X, x); k < 1 ? Y[1] : k >= length(X) ? Y[end] : Y[k] + (Y[k+1] - Y[k])*(x - X[k])/(X[k+1] - X[k]))
function load(path); open(path) do io; nx, nz, nb, ny = read!(io, zeros(Int64, 4)); M, U, x0, nu, blk, base = read!(io, zeros(6)); skip(io, 16*(nx + 1)); vol = read!(io, zeros(Float32, nx, nz)); skip(io, 12*nx*nz); S = read!(io, zeros(Float32, nx, nz, 8, nb)); W = read!(io, zeros(Float32, 2nx, nb)); (; nx, nz, nb, M, U, nu, blk, base, vol, S, W); end; end
const r = load(FILE); const I0 = [k for k in 1:r.nb if (k - 1)*r.blk >= FROM - 1e-6]; const S = sum(Float64.(r.S[:, :, :, k]) for k in I0) ./ length(I0); const W = sum(Float64.(r.W[:, k]) for k in I0) ./ length(I0)
"The layer at x chords behind the inflow, mean over 0.04 chord: heights in cells, speed, shear stress of the resolved eddies, and the numbers that belong to it."
function station(x)
    I = [i for i in 1:r.nx if abs((i - .5)/r.M - x) < .02]; K = [k for k in 3:r.nz if r.vol[I[1], k] > .999]; d = [k - .5 - r.base for k in K]; q(m) = [sum(S[I, k, m])/length(I) for k in K]; u = q(1); w = q(3); uw = -(q(8) .- u .* w)
    Ue = maximum(u[d .< .2r.M]); n = findfirst(>=(.99Ue), u); del = d[n-1] + (d[n] - d[n-1])*(.99Ue - u[n-1])/(u[n] - u[n-1]); g(k) = u[k]/Ue*(1 - u[k]/Ue); th = .5*d[1]*g(1) + sum(.5*(g(k) + g(k+1))*(d[k+1] - d[k]) for k in 1:n)
    cf = 2sum(W[I])/length(I)/Ue^2; Re = Ue*th/r.nu; (; d, u=u ./ Ue, uw=uw ./ (cf/2*Ue^2), cf, law=2/(log(Re)/.384 + 4.127)^2, Re, del)
end
open(OUT*"_friction.csv", "w") do o; println(o, "x,friction,law,ratio,re_theta,layer,shear"); for x in .05:.05:(r.nx/r.M - .1); a = station(x); @printf(o, "%.2f,%.4f,%.4f,%.4f,%.0f,%.4f,%.4f\n", x, 1000a.cf, 1000a.law, a.cf/a.law, a.Re, a.del/r.M, lin(a.d, a.uw, .3a.del)); end; end
open(OUT*"_profile.csv", "w") do o; println(o, "height,speed,shear"); a = station(1.); for k in eachindex(a.d); a.d[k] < 1.6a.del && @printf(o, "%.4f,%.5f,%.5f\n", a.d[k]/a.del, a.u[k], a.uw[k]); end; end
print(read(OUT*"_friction.csv", String))
