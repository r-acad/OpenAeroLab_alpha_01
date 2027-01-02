# run_laminar_layer.jl <output folder> : repeats this case on the processor, in about a minute
#   julia --startup-file=no --threads=2 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/laminar_layer_exact/setup/run_laminar_layer.jl my_results
# program.csv: where the solver's own laminar layer (laminar_end in transition.jl) separates or turns turbulent. exact.csv: the same places from the boundary-layer equations themselves, solved here on a fine grid
# relations.csv: friction and dissipation of layers that keep their shape, from the equations and from the program's relations. growth.csv: growth of the waves along a flat plate
using LinearAlgebra, Printf
const SOLVER = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "solvers", "pbcav_s1030")); include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); const P = PBCav
length(ARGS) == 1 || (println("run_laminar_layer.jl <output folder>"); exit(2)); const OUT = mkpath(abspath(ARGS[1]))

# ---- the boundary-layer equations ------------------------------------------------------------------------------------------
# With eta = y sqrt(u_e/(nu s)) and U = u/u_e = f': U'' + (m + 1)/2 f U' + m (1 - U^2) = s (U dU/ds - U' df/ds), m = (s/u_e) du_e/ds; f is the integral of U from the wall
"One station by Newton's method. old: the two stations before it with their weights in d/ds; nothing for a layer that keeps its shape. Gives U and its slope at the wall, or nothing."
function station(U0, m, s, h, old)
    n = length(U0); U = copy(U0); K = [i == 1 || j > i ? 0.0 : (j == 1 || j == i ? h/2 : h) for i in 1:n, j in 1:n]                     # f = K U
    for it in 1:30
        f = K*U; Us = zeros(n); fs = zeros(n); w = 0.0
        if old !== nothing; w = old.w; Us = w .* U .+ old.a .* old.U1 .+ old.b .* old.U2; fs = w .* f .+ old.a .* (K*old.U1) .+ old.b .* (K*old.U2); end
        r = zeros(n); J = zeros(n, n); r[1] = U[1]; J[1, 1] = 1; r[n] = U[n] - 1; J[n, n] = 1
        for j in 2:n-1
            d = (U[j+1] - U[j-1])/2h; c = (m + 1)/2*f[j] + s*fs[j]
            r[j] = (U[j+1] - 2U[j] + U[j-1])/h^2 + c*d + m*(1 - U[j]^2) - s*U[j]*Us[j]
            for k in 1:j; J[j, k] += ((m + 1)/2 + s*w)*K[j, k]*d; end
            J[j, j] += -2/h^2 - 2m*U[j] - s*(Us[j] + U[j]*w); J[j, j+1] += 1/h^2 + c/2h; J[j, j-1] += 1/h^2 - c/2h
        end
        d = J \ r; U .-= d; maximum(abs, d) < 1e-11 && return (U, (-3U[1] + 4U[2] - U[3])/2h); all(isfinite, U) || return nothing
    end
    nothing
end
"Where the layer under the speed ue(s) separates: the square of the wall friction falls to zero along a straight line there. S: the stations; the layer begins at a stagnation point (m0 = 1) or at a sharp edge (m0 = 0)."
function separates(ue, due, S; n=201, top=14.0, m0=1.0)
    h = top/(n - 1); e = h .* (0:n-1); U, _ = station(min.(1.0, e ./ (m0 == 1 ? 2.5 : 5.0)), m0, 0.0, h, nothing); V = U; x = Float64[]; t = Float64[]; s1 = s2 = 0.0
    for (k, s) in enumerate(S)
        o = k == 1 ? (w=0.0, a=0.0, b=0.0, U1=U, U2=V) : k == 2 ? (w=1/(s - s1), a=-1/(s - s1), b=0.0, U1=U, U2=V) : (p = s - s1; q = s - s2; (w=1/p + 1/q, a=-q/(p*(q - p)), b=p/(q*(q - p)), U1=U, U2=V))
        z = station(U, s*due(s)/ue(s), s, h, o); (z === nothing || z[2] <= 0) && break; V = U; U = z[1]; s2 = s1; s1 = s; push!(x, s); push!(t, z[2]^2)
    end
    a, b = length(x) - 12, length(x) - 2; x[b] + t[b]*(x[b] - x[a])/(t[a] - t[b])
end
"The layer that keeps its shape under ue = s^m: friction at the wall, shape factor and momentum thickness times sqrt(Re_s)/s."
function similar(m; n=401, top=16.0, U0=nothing)
    h = top/(n - 1); z = station(U0 === nothing ? min.(1.0, h .* (0:n-1) ./ 4) : U0, m, 0.0, h, nothing); z === nothing && return nothing
    U = z[1]; I(g) = h*(sum(g) - (g[1] + g[end])/2); th = I(U .* (1 .- U)); D = sum(abs2, diff(U))/h                               # D: integral of the square of dU/d eta
    (; U, wall=z[2], H=I(1 .- U)/th, theta=th, friction=th*z[2], dissipation=2th^2*D/I(U .* (1 .- U.^2)))
end
"The steepest fall of the speed, as ue = s^m, that a layer bears without separating."
function verge(n)
    q = similar(0.0; n); m = 0.0; step = -0.01; while abs(step) > 1e-7; z = similar(m + step; n, U0=q.U); z === nothing || z.wall <= 0 ? (step /= 2) : (q = z; m += step); end; m
end

# ---- the flows ---------------------------------------------------------------------------------------------------------------
const RISE = 0.002; fall(q) = q < RISE ? q/RISE : 1 + RISE - q; even(n, top=1.0) = collect(range(0, top; length=n + 1))[2:end]
program(s, u; re=1e6, nc=1e9) = P.laminar_end(s, u, re, nc)
plate(re, nc; n=300) = (g = [1e-5*1e5^(k/n) for k in 0:n]; re*program(g, min.(1.0, g ./ 1e-3); re, nc)[1])
function main()
    A = NamedTuple[]; B = NamedTuple[]; put(v, flow, what, stations, value) = (push!(v, (; flow, what, stations, value)); @printf("%-32s %-44s %-28s %.6g\n", flow, what, stations, value); flush(stdout))
    # the speed falls in a straight line; the speed of a round body, sin s
    grid(a, b, n) = [a*(b/a)^(k/n) for k in 0:n]; S1 = vcat(even(60, RISE), RISE .+ grid(2e-5, 0.11, 400), 0.112 .+ even(600, 0.02)); S2 = vcat(even(400, 1.7), 1.7 .+ even(1200, 0.2))
    for n in (101, 201, 401); put(B, "speed falls in a line", "separation", "$n points across the layer", separates(fall, q -> q < RISE ? 1/RISE : -1.0, S1; n)); end
    for n in (101, 201, 401); put(B, "speed sin s", "separation", "$n points across the layer", separates(sin, cos, S2; n)); end
    for n in (101, 201, 401); put(B, "speed falls in a line from a sharp edge on", "separation", "$n points across the layer", separates(q -> 1 - q, q -> -1.0, vcat(grid(2e-5, 0.11, 400), 0.11 .+ even(600, 0.02)); n, m0=0.0)); end
    s = even(4000); put(A, "speed falls in a line", "separation", "4000 even", program(s, fall.(s))[4])
    R = [program(g, fall.(g))[4] for f in range(0, 1; length=61) for g in (vcat(collect(range(0.0002, 0.004; length=20)), [0.004 + 0.012*(k + f) for k in 0:40]),)]
    put(A, "speed falls in a line", "separation", "faces of 0.012 first place", minimum(R)); put(A, "speed falls in a line", "separation", "faces of 0.012 last place", maximum(R))
    for n in (100, 4000); g = even(n, 3.0); put(A, "speed sin s", "separation", "$n even", program(g, sin.(g))[4]); end
    # the speed s^m: the program's layer behind a short rise, the exact one from the start
    for n in (201, 401, 801); put(B, "speed s^m", "m on the verge of separation", "$n points across the layer", verge(n)); end
    g = vcat(even(200, RISE), [RISE*(1e5/RISE)^(k/4000) for k in 1:4000]); stays(m) = program(g, [q < RISE ? q/RISE : (q/RISE)^m for q in g])[2] !== :separation
    a, b = -0.06, -0.12; for _ in 1:20; c = (a + b)/2; stays(c) ? (a = c) : (b = c); end; put(A, "speed s^m", "m on the verge of separation", "4200 growing", (a + b)/2)
    # the flat plate: the exact layer, with the program's own law for the growth of the waves
    q = similar(0.0; n=801); put(B, "flat plate", "shape factor", "801 points across the layer", q.H); put(B, "flat plate", "momentum thickness times sqrt(Re)/s", "801 points across the layer", q.theta)
    a, b = 2.3, 2.8; for _ in 1:60; c = (a + b)/2; P._lam_di(c) > P._lam_cf(c) ? (b = c) : (a = c); end; own = (H=(a + b)/2, theta=sqrt(2P._lam_cf((a + b)/2)))       # the same layer by the program's own relations: no change of shape where both are equal
    put(B, "flat plate by the program's relations", "shape factor", "formula", own.H); put(B, "flat plate by the program's relations", "momentum thickness times sqrt(Re)/s", "formula", own.theta)
    G = NamedTuple[]; for (flow, l) in (("flat plate", q), ("flat plate by the program's relations", own)), nc in 1:12
        N = 0.0; x = 1e3; d = 50.0; while N < nc; rt = l.theta*sqrt(x + d/2); N += P._amplification(l.H, rt, rt)*d; x += d; end                                 # lengths in nu/U: theta = Re_theta
        push!(G, (; flow, nc, x)); nc in (5, 9) && put(B, flow, "Reynolds number of transition; waves grown by e^$nc", "steps of 50", x)
    end
    for nc in 1:12; push!(G, (flow="program", nc, x=plate(1e7, nc))); end
    for nc in (5, 9), n in (60, 300, 3000); put(A, "flat plate", "Reynolds number of transition; waves grown by e^$nc", "$n growing", plate(1e7, nc; n)); end
    open(joinpath(OUT, "growth.csv"), "w") do io; println(io, "layer,growth,reynolds"); foreach(r -> println(io, r.flow, ',', r.nc, ',', round(Int, r.x)), G); end
    open(joinpath(OUT, "relations.csv"), "w") do io; println(io, "m,shape_factor,friction_exact,friction_program,dissipation_exact,dissipation_program"); z = similar(1.0)
        for m in vcat(1.0:-0.1:0.1, 0.05:-0.01:-0.08, -0.084, -0.087, -0.089, -0.09, -0.0904); z = similar(m; U0=z.U); println(io, join((@sprintf("%.6g", v) for v in (m, z.H, z.friction, P._lam_cf(z.H), z.dissipation, P._lam_di(z.H))), ',')); end; end
    for (f, v) in (("program.csv", A), ("exact.csv", B)); open(joinpath(OUT, f), "w") do io; println(io, "flow,quantity,stations,value"); foreach(r -> println(io, join((r.flow, r.what, r.stations, @sprintf("%.7g", r.value)), ',')), v); end; end
end
main()
