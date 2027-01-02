# body_plate.jl : a plate in a uniform stream that it begins to hold at the first step (Stokes' first problem), with the wall given as a body; three-dimensional card solver
#   julia body_plate.jl make <folder>      writes <folder>/CASES/<name>/config.yaml (config.yaml beside this program) and plate.stl
#   then, from the repository's folder, for each name:   julia --project=src -t 4 --check-bounds=no -O3 src/main.jl --case <folder>/CASES/<name>
#   julia body_plate.jl read <folder> <output folder>      wall.csv, friction.csv, profiles.csv
# names: wall form (grad, linear), thickness 8.5, 9.5 or 9.25 cells (the first cell's middle outside the plate then stands 1/4, 3/4 or 7/8 of a cell from the wall), way the friction is added up (_s: from the stress tensor)
using Printf
const V3 = NTuple{3,Float64}; const DX = 1/64; const NU = .005; const U = .08; const LENGTH = 768      # cells, steps
const CASES = ["grad_quarter" => ("grad", 8.5, "prandtl"), "grad_three_quarters" => ("grad", 9.5, "prandtl"), "linear_quarter" => ("bouzidi_linear", 8.5, "prandtl"), "linear_three_quarters" => ("bouzidi_linear", 9.5, "prandtl"), "grad_seven_eighths" => ("grad", 9.25, "prandtl"), "linear_seven_eighths" => ("bouzidi_linear", 9.25, "prandtl"),
    "app_grad_seven_eighths" => ("grad", 9.25, "prandtl"), "grad_seven_eighths_s" => ("grad", 9.25, "stress_tensor"),
    "grad_quarter_s" => ("grad", 8.5, "stress_tensor"), "grad_three_quarters_s" => ("grad", 9.5, "stress_tensor")]
"The plate as a closed surface: squares of 4 cells on its two large faces, cut where the box begins and ends sideways (the program counts a triangle's friction only if its middle lies in the box)."
function box(path, hi::V3); X = 0.:4DX:hi[1]; Y = [0., 4DX, 8DX, 12DX, hi[2]]; Z = [0., hi[3]]; T = NTuple{3,V3}[]
    quad(a, b, c, d) = push!(T, (a, b, c), (a, c, d)); for i in 1:length(X)-1, j in 1:4; x, x2, y, y2 = X[i], X[i+1], Y[j], Y[j+1]; quad((x, y, hi[3]), (x2, y, hi[3]), (x2, y2, hi[3]), (x, y2, hi[3])); quad((x, y, 0.), (x, y2, 0.), (x2, y2, 0.), (x2, y, 0.)); end
    for i in 1:length(X)-1; x, x2 = X[i], X[i+1]; quad((x, 0., 0.), (x2, 0., 0.), (x2, 0., hi[3]), (x, 0., hi[3])); quad((x, hi[2], 0.), (x, hi[2], hi[3]), (x2, hi[2], hi[3]), (x2, hi[2], 0.)); end
    for j in 1:4; y, y2 = Y[j], Y[j+1]; quad((0., y, 0.), (0., y, hi[3]), (0., y2, hi[3]), (0., y2, 0.)); quad((hi[1], y, 0.), (hi[1], y2, 0.), (hi[1], y2, hi[3]), (hi[1], y, hi[3])); end
    open(path, "w") do o; write(o, zeros(UInt8, 80), UInt32(length(T))); for (a, b, c) in T; u = b .- a; w = c .- a; n = (u[2]*w[3] - u[3]*w[2], u[3]*w[1] - u[1]*w[3], u[1]*w[2] - u[2]*w[1]); n = n ./ sqrt(sum(abs2, n)); for v in (n, a, b, c), q in v; write(o, Float32(q)); end; write(o, UInt16(0)); end; end; end
"Speed along the channel by place in the whole box."
function speed(path); open(path) do o
    read(o, Int32) == Int32(0x4C424D31) || error("not a field file: ", path); l, n, b, gx, gy, gz = (Int(read(o, Int32)) for _ in 1:6); read(o, Float64); c = Matrix{Int32}(undef, 3, n); read!(o, c); skip(o, 4*b^3*n); v = Array{Float32}(undef, b, b, b, n, 3); read!(o, v)
    F = fill(NaN32, gx*b, gy*b, gz*b); for q in 1:n; i, j, k = (c[:, q] .- 1) .* b; F[i+1:i+b, j+1:j+b, k+1:k+b] .= v[:, :, :, q, 1]; end; F; end; end
mean(v) = sum(v)/length(v)
function erf(x); x < 0 && return -erf(-x); n = 400; h = x/n; 2/sqrt(pi)*h/3*(1 + exp(-x^2) + 4sum(exp(-((2i - 1)*h)^2) for i in 1:n÷2) + 2sum(exp(-(2i*h)^2) for i in 1:n÷2-1)); end
"Friction of one side of the plate for each cell of its width: the exact layer of a plate without end, and ahead of x1 the steady layer behind the front edge where that is the thinner one. u: speed of the stream beside the plate, which is 7 to 12 % more than the speed given at the inflow, because plate and layers narrow the box."
function exact(t, u); x1 = (.332*sqrt(pi))^2*u*t; .664*sqrt(NU*u^3*x1) + u*sqrt(NU/(pi*t))*(LENGTH - x1); end
if ARGS[1] == "make"
    for (name, (scheme, thick, method)) in CASES; d = joinpath(ARGS[2], "CASES", name); mkpath(d); box(joinpath(d, "plate.stl"), (LENGTH*DX, 16DX, thick*DX)); write(joinpath(d, "config.yaml"), replace(read(joinpath(@__DIR__, "config.yaml"), String), "SCHEME" => scheme, "METHOD" => method)); println(d); end
else
    folder, out = ARGS[2], ARGS[3]; mkpath(out); W = open(joinpath(out, "wall.csv"), "w"); P = open(joinpath(out, "profiles.csv"), "w"); R = open(joinpath(out, "friction.csv"), "w")
    println(W, "case,step,side,x,gap,first_cell,first_cell_exact,inside_fluid"); println(P, "case,step,side,distance,speed,exact"); println(R, "case,step,friction,stream,exact,exact_at_given_speed,pressure"); stream = Dict{Tuple{String,Int},Vector{Float64}}()
    for (name, (scheme, thick, _)) in CASES; res = joinpath(folder, "CASES", name, "RESULTS"); isdir(joinpath(res, "raw_state", "step_002400")) || (println("not there: ", name); continue)
        for step in (1200, 2400); d = joinpath(res, "raw_state", @sprintf("step_%06d", step)); F = speed(joinpath(d, first(filter(endswith(".bin"), readdir(d))))); nz = size(F, 3); S = 2sqrt(NU*step)
            for (side, face, dir) in (("below", nz/2 - thick/2, -1), ("above", nz/2 + thick/2, 1)), i in (300, 400, 500, 600)      # the plate stands in the middle of the box's height
                k0 = dir < 0 ? ceil(Int, face - .5) : floor(Int, face + .5) + 1; dist(k) = dir*(k - .5 - face); dist(k0) <= 0 && (k0 += dir); K = [k0 + dir*q for q in 0:45]; u = [mean(view(F, i, :, k)) for k in K]; dk = dist.(K); c = mean(u[30 .< dk .< 40]); push!(get!(stream, (name, step), Float64[]), c); u = u ./ c; m = (dk .< 1.5S) .& (u .!= 0)      # cells that the program took as solid have no speed and are left out
                f(s) = sum(abs2, u[m] .- [erf((x - s)/S) for x in dk[m]]); a, b = -4., 4.; for _ in 1:60; p = b - (b - a)*.618034; q = a + (b - a)*.618034; f(p) < f(q) ? (b = q) : (a = p); end
                @printf(W, "%s,%d,%s,%d,%.3f,%.5f,%.5f,%.4f\n", name, step, side, i, dk[1], u[1], erf(dk[1]/S), (a + b)/2); i == 500 && for (x, v) in zip(dk, u); x < 1.6S && @printf(P, "%s,%d,%s,%.2f,%.5f,%.5f\n", name, step, side, x, v, erf(x/S)); end; end; end
        p = [joinpath(a, q) for (a, _, b) in walkdir(res) for q in b if q == "forces.csv"]; isempty(p) && continue; L = [split(l, ',') for l in eachline(p[1]) if !isempty(l)]; col(n) = findfirst(==(n), L[1]); width = .125/DX
        for l in L[2:end]; t = parse(Int, l[col("Step")]); t in (1200, 2400) || continue; v(n) = parse(Float64, l[col(n)])*.5*U^2/DX^2; c = mean(stream[(name, t)]); @printf(R, "%s,%d,%.5f,%.4f,%.5f,%.5f,%.5f\n", name, t, v("Cdv")/(2width), c/U, exact(t, c), exact(t, U), v("Cdp")/(2width)); end
    end
    foreach(close, (W, P, R)); foreach(f -> println(f, "\n", read(joinpath(out, f), String)), ("wall.csv", "friction.csv"))
end
