# bl_march.jl RUN ... : does the innermost fluid gain total head in the hollow in front of the hump by itself? An ordinary turbulent boundary layer (thin-layer equations, mixing length with Van Driest's damping, wall resolved) is
# marched along the lower wall under the wall pressure of each run, from the run's own profile at x/c -0.8 (below 4 cells: Spalding's law with the run's friction). RUN = nasa: NASA's SST wall pressure, with the profile of hump_a2: test of this tool against NASA's friction.
# Lengths in chords, speeds in U. Total head = Cp + (speed/U)^2 at the stream function psi/(U c), as in total_head.jl.
cd(@__DIR__); include(joinpath(pwd(), "read_hump.jl")); const NU = 1/936000; const KA = .41
lo = [parse.(Float64, split(l)) for l in eachline("reference/hump_lower.dat") if !startswith(l, "#")]; const LX = [a[1] for a in lo]; const LY = [a[2] for a in lo]; const LS = [0.; cumsum(hypot.(diff(LX), diff(LY)))]
arc(x) = lin(LX, LS, x); nasa(f) = (C = [parse.(Float64, split(l)) for l in eachline("reference/nasahump_cfl3d_$(f)_noplenum_sst.dat") if occursin(r"^\s*-?\d", l)]; ([c[1] for c in C], [c[2] for c in C]))
spald(y, ut) = (yp = y*ut/NU; a = 0.; b = 60.; for _ in 1:60; u = (a + b)/2; g = u + exp(-KA*5.)*(exp(KA*u) - 1 - KA*u - (KA*u)^2/2 - (KA*u)^3/6); g > yp ? (b = u) : (a = u); end; ut*(a + b)/2)
"Marches from x0 to x1; prof(y) = speed at x0; cp(x) = wall pressure. Returns x, friction and total head at the stream functions PS."
function march(prof, cp; x0=-.8, x1=1., ds=.001, n=220, y1=1.2e-5, top=.3, PS=(.001, .002, .004, .008, .015), mix=.085, each=nothing)
    r = 1.02; for _ in 1:200; r = (1 + top*(r - 1)/y1)^(1/n); end; y = [y1*(r^i - 1)/(r - 1) for i in 0:n]; u = prof.(y); u[1] = 0.; ut2 = u[end]^2; N = n + 1; s = arc(x0); send = arc(x1); X = Float64[]; F = Float64[]; H = Vector{Float64}[]
    xs(s) = lin(LS, LX, s); p0 = cp(x0); psi(u) = (P = zeros(N); for j in 2:N; P[j] = P[j-1] + (u[j] + u[j-1])/2*(y[j] - y[j-1]); end; P); po = psi(u); keep = 0
    while s < send
        sn = s + ds; pn = cp(xs(sn)); po1 = cp(xs(s)); dp = (pn - po1)/2/ds; ue = sqrt(max(1e-6, ut2 - (pn - p0))); uo = copy(u); w = copy(u); w[N] = ue
        for it in 1:12
            P = psi(w); v = -(P .- po) ./ ds; tw = NU*w[2]/y[2]; ut = sqrt(abs(tw)); d = y[something(findfirst(j -> w[j] >= .99ue, 1:N), N)]
            nut = [(ym = (y[j] + y[j+1])/2; l = min(KA*ym*(1 - exp(-ym*ut/(26NU))), mix*d); NU + l^2*abs(w[j+1] - w[j])/(y[j+1] - y[j])) for j in 1:N-1]
            a = zeros(N); b = ones(N); c = zeros(N); q = zeros(N); q[N] = ue
            for j in 2:N-1; hm = y[j] - y[j-1]; hp = y[j+1] - y[j]; h = (hm + hp)/2; A = nut[j-1]/hm/h; C = nut[j]/hp/h; a[j] = -A; c[j] = -C; b[j] = A + C + max(w[j], 0.)/ds; q[j] = max(w[j], 0.)*uo[j]/ds - dp; v[j] > 0 ? (b[j] += v[j]/hm; a[j] -= v[j]/hm) : (b[j] -= v[j]/hp; c[j] += v[j]/hp); end
            for j in 2:N; m = a[j]/b[j-1]; b[j] -= m*c[j-1]; q[j] -= m*q[j-1]; end; z = similar(q); z[N] = q[N]/b[N]; for j in N-1:-1:1; z[j] = (q[j] - c[j]*z[j+1])/b[j]; end
            e = maximum(abs, z - w); w = it < 3 ? z : .5 .* (z .+ w); e < 1e-7 && break; end
        u = w; po = psi(u); s = sn; push!(X, xs(s)); push!(F, 2NU*u[2]/y[2]); push!(H, [pn + lin(po, u, ps)^2 for ps in PS]); u[2] <= 0 && break; any(!isfinite, u) && break; each === nothing || each(X[end], y, u, dp, F[end])
    end; X, F, H, y, u; end
if abspath(PROGRAM_FILE) == @__FILE__
    ST0 = (-.4, -.2, -.1, -.05, 0., .05, .1, .15, .2, .3, .4, .5, .6, .65)
    for n in ARGS; r = load(n == "nasa" ? "hump_a2" : n); S, W = means(r, 15., 40.); cfr = smooth(2 .* W[1:r.nx] ./ r.U^2, max(1, round(Int, .005r.M))); xr = [r.x0 + (i - .5)/r.M for i in 1:r.nx]
        (Y, V) = column(r, S, -.8, (S, i, k) -> S[i, k, 1]); Y = Y .- 0.; cf0 = lin(xr, cfr, -.8); ut = sqrt(cf0/2); j4 = 4/r.M; prof(y) = y < j4 ? spald(y, ut)*lin(Y, V, j4)/spald(j4, ut) : lin(Y, V, y)
        xp, p = pressure(r, S); if n == "nasa"; xp, p = nasa("cp"); end; g(x) = (q = 0.; for m in -5:5; q += lin(xp, p, x + m*.002)/11; end; q); X, F, H, _ = march(prof, g)
        (CX, CF) = nasa("cf"); println(n, ": start at -0.8 with friction ", round(1000cf0, digits=2), "; the march ends at x/c ", round(X[end], digits=3), F[end] <= 0 ? " (the flow turns back)" : ""); println("    x/c  total head at psi 0.001 0.002 0.004 0.008 0.015 | friction x 1000 march, ", n == "nasa" ? "NASA SST" : "run")
        for x in ST0; x > X[end] && continue; h = [lin(X, [h[m] for h in H], x) for m in 1:5]; @printf("  %5.2f  %s | %6.2f %6.2f   Cp %.3f\n", x, join([@sprintf("%6.3f", v) for v in h], " "), 1000lin(X, F, x), 1000(n == "nasa" ? lin(CX, CF, x) : lin(xr, cfr, x)), g(x)); end; end
end
