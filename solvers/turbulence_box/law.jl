# law.jl: the friction of a layer that is NOT in balance (README.md, 30 December). Between the wall and the sampling height h the mean flow obeys  d/dy[(nu + nut) du/dy] = P + I (u/uh)^2,  P = dp/ds, nut the mixing length with Van Driest's damping.
# The inertia at h is taken as I = -P (as if the shear did not change there), not from the box's own speed: that one feeds back (more friction, slower flow, more friction) and ran wild in w100. Same idea as the pressure-based form of Hickel, Touber, Bodart and Larsson (arXiv 1511.09356).
# extra() gives for each facet of the lower wall the friction of this balance minus that with P = I = 0, from the slow mean of the flow; hbox.jl adds it to the friction of its law. In U and chords; NU = 1/Re.
"Wall friction (kinematic, with sign) so that the speed at h is uh; found by halving. Backward flow: mirrored."
function thin(uh, h, P, I, NU; n=60, r=1.12, KA=.41)
    uh < 0 && return -thin(-uh, h, -P, -I, NU; n, r, KA); uh = max(uh, 1e-4); q = (r^n - 1)
    f(tw) = (u = 0.; g = 0.; ya = 0.; ts = sqrt(max(abs(tw), abs(P)*h/20, 1e-9)); for i in 1:n; yb = h*(r^i - 1)/q; m = (ya + yb)/2; dy = yb - ya; ya = yb; g += I*min(abs(u)/uh, 1.)^2*dy; tau = tw + P*m + g; l = KA*m*(1 - exp(-m*ts/(26NU))); u = clamp(u + 2tau/(NU + sqrt(NU^2 + 4l^2*abs(tau)))*dy, -3uh, 3uh); end; u)
    a = -.004; b = .03; for _ in 1:45; m = (a + b)/2; f(m) < uh ? (a = m) : (b = m); end; (a + b)/2; end
held(t, u) = u >= 0 ? max(t, 0.) : min(t, 0.)      # friction may vanish, but never push the way the fluid already goes (w100b: at the hump's edge it did, and held the flow on the wall)
mutable struct Law; ws::Matrix{Int}; wk::Matrix{Int}; z::Matrix{Float64}; bx::Vector{Float64}; bz::Vector{Float64}; kp::Vector{Int}; ds::Vector{Float64}; h::Float64; M::Float64; U::Float64; NU::Float64; half::Int; fade::Vector{Float64}; tau::Float64; t::Float64; uh::Vector{Float64}; p::Vector{Float64}; last::Array{Float32,3}; n::Int; ex::Vector{Float64}; end
function Law(s, M, U, NU; width=.02, tau=5., fade=x -> 1.)
    nx = Int(s.p.nx); ny = Int(s.p.ny); c = permutedims(Array(s.tab.ws))[:, 1:nx]; w = Float64.(permutedims(Array(s.tab.wsw))[:, 1:nx]); sn = Float64.(permutedims(Array(s.tab.sn))[:, 1:nx])
    Law([(c[m, i] - 1) % nx + 1 for m in 1:4, i in 1:nx], [(c[m, i] - 1) ÷ (nx*ny) + 1 for m in 1:4, i in 1:nx], w, sn[4, :], sn[6, :], [findfirst(>(.5), s.vol[i, :]) for i in 1:nx], sn[13, :] ./ M, Float64(s.sample)/M, M, U, NU, max(1, round(Int, width*M)), [fade((i - .5)/M) for i in 1:nx], tau, 0., zeros(nx), zeros(nx), zeros(Float32, nx, Int(s.p.nz), 8), 0, zeros(nx)); end
blur(v, m) = (n = length(v); [sum(@view v[max(1, i-m):min(n, i+m)])/(min(n, i+m) - max(1, i-m) + 1) for i in 1:n])
slope(v, ds, m) = (n = length(v); a = [0.; cumsum((ds[1:n-1] .+ ds[2:n]) ./ 2)]; [(v[min(n, i+m)] - v[max(1, i-m)])/(a[min(n, i+m)] - a[max(1, i-m)]) for i in 1:n])
"Takes in what was summed since the last call (s.st, s.nst; reset by clear!), dt chords of travel, and renews the extra friction s.ex (box units; on = false: only the means)."
function renew!(L::Law, s, dt, on)
    A = Array(s.st); m = s.nst; m < L.n && (L.last .= 0; L.n = 0); m > L.n || return L; D = (A .- L.last) ./ Float32(m - L.n); L.last = A; L.n = m; nx = length(L.bx)
    u = [sum(L.z[k, i]*(D[L.ws[k, i], L.wk[k, i], 1]*L.bx[i] + D[L.ws[k, i], L.wk[k, i], 3]*L.bz[i]) for k in 1:4)/L.U for i in 1:nx]; p = [D[i, L.kp[i], 4]/3/L.U^2 for i in 1:nx]
    L.t += dt; a = dt/min(L.t, L.tau); L.uh .+= a .* (u .- L.uh); L.p .+= a .* (p .- L.p); v = blur(L.uh, L.half); P = slope(blur(L.p, L.half), L.ds, L.half); I = -P
    Threads.@threads for i in 1:nx; L.ex[i] = L.fade[i] == 0 ? 0. : L.fade[i]*(held(thin(v[i], L.h, P[i], I[i], L.NU), v[i]) - thin(v[i], L.h, 0., 0., L.NU)); end
    e = zeros(eltype(s.ex), length(s.ex)); e[1:nx] .= L.ex .* L.U^2; on && copyto!(s.ex, e); L; end
