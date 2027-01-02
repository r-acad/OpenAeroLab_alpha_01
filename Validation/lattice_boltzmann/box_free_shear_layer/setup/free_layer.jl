# free_layer.jl <name> [key=value ...]: a mixing layer alone, without walls: two layers in a box that repeats on all sides, growing in time, with the collision of the turbulence box.
# Lengths in cells, d0 the layer's first thickness (difference of speed over the greatest slope); the box is lx x ly x lz of them. The disturbance at the start is the same for every d0: 150 waves, free of divergence, of strength amp (share of the speed difference).
#   from the repository's folder:  julia --project=solvers/pbcav_s1030/src/pbcav Validation/lattice_boltzmann/box_free_shear_layer/setup/free_layer.jl f8b d0=8 amp=0.02      (device=cpu for the processor)
using KernelAbstractions, Printf, Random, LinearAlgebra
include(joinpath(@__DIR__, "..", "..", "..", "..", "solvers", "turbulence_box", "box.jl")); using .LBMBox
const K = Dict("d0" => "4", "lx" => "56", "ly" => "18", "lz" => "40", "du" => "0.105", "um" => "0.0405", "nu" => "1.7e-5", "amp" => "0.1", "sgs" => "wale", "csgs" => "0.5", "sigma" => "1", "time" => "100", "samples" => "40", "seed" => "1", "device" => "cuda")
const NAME = ARGS[1]; for a in ARGS[2:end]; k, v = split(a, "="; limit=2); haskey(K, k) || error("unknown key $k"); K[k] = v; end
num(k) = parse(Float64, K[k]); const T = Float32; const be = K["device"] == "cpu" ? CPU() : (@eval using CUDA; Base.invokelatest(() -> (CUDA.allowscalar(false); CUDABackend())))
"The start: mean speed and disturbance at the cells' centres."
function start(nx, ny, nz, d0, dU, um, amp, rng)
    z1 = nz/4; z2 = 3nz/4; nm = 150; X = zeros(T, nx, nm, 2); C = [zeros(T, nm, ny*nz, 2) for _ in 1:3]; env = [exp(-((k - .5 - z1)/d0)^2) + exp(-((k - .5 - z2)/d0)^2) for k in 1:nz]; L = (nx, ny, nz) ./ d0
    for m in 1:nm
        k = (0, 0, 0); while true; k = Tuple(rand(rng, -round(Int, l):round(Int, l)) for l in L); w = sqrt(sum((k ./ L) .^ 2)); .12 < w < .6 && break; end                 # wave lengths of 1.7 to 8 first thicknesses
        ph = 2pi .* rand(rng, 3); g = randn(rng, 3) ./ sqrt(sum((k ./ L) .^ 2)); for i in 1:nx; X[i, m, 1], X[i, m, 2] = cos(2pi*k[1]*(i - .5)/nx), sin(2pi*k[1]*(i - .5)/nx); end
        for q in 1:3, kk in 1:nz, j in 1:ny; a = 2pi*(k[2]*(j - .5)/ny + k[3]*(kk - .5)/nz) + ph[q]; C[q][m, j+ny*(kk-1), 1] = g[q]*env[kk]*cos(a); C[q][m, j+ny*(kk-1), 2] = g[q]*env[kk]*sin(a); end; end
    A = [reshape(X[:, :, 1]*C[q][:, :, 1] .- X[:, :, 2]*C[q][:, :, 2], nx, ny, nz) for q in 1:3]; d(a, e) = (circshift(a, ntuple(i -> i == e ? -1 : 0, 3)) .- circshift(a, ntuple(i -> i == e ? 1 : 0, 3))) ./ 2
    u = d(A[3], 2) .- d(A[2], 3); v = d(A[1], 3) .- d(A[3], 1); w = d(A[2], 1) .- d(A[1], 2); c = round(Int, z1); r = sqrt((sum(abs2, view(u, :, :, c)) + sum(abs2, view(v, :, :, c)) + sum(abs2, view(w, :, :, c)))/(3nx*ny)); s = T(amp*dU/r)
    U(z) = um + dU/2*(tanh(2(z - z1)/d0) - tanh(2(z - z2)/d0) - 1); (i, j, k) -> (T(U(k - .5)) + s*u[i, j, k], s*v[i, j, k], s*w[i, j, k])
end
function main()
    d0 = num("d0"); nx, ny = (round(Int, num(k)*d0/2)*2 for k in ("lx", "ly")); nz = 4round(Int, num("lz")*d0/4); dU = num("du"); um = num("um"); f = start(nx, ny, nz, d0, dU, um, num("amp"), MersenneTwister(Int(num("seed"))))
    s = LBMBox.setup((x, y, z) -> 1e6; nx, ny, nz, nu=num("nu")*d0/4, sgs=Symbol(K["sgs"]), csgs=num("csgs"), sigma=num("sigma"), mix=0., u0=(x, y, z) -> f(ceil(Int, x), ceil(Int, y), ceil(Int, z)), backend=be, T)
    every = round(Int, num("time")*d0/dU/num("samples")); A = nx*ny; mn(a) = vec(Array(sum(a; dims=1))) ./ A; h = nz ÷ 2; fold(p, sg) = (p[1:h] .+ sg .* p[nz:-1:h+1]) ./ 2                                 # both layers, the upper one mirrored
    @printf("%s: %d x %d x %d = %.1f million cells, first thickness %g cells, speeds %.4f and %.4f, disturbance %g, a sample every %d steps\n time   thickness (cells)  over momentum th.  growth   uu     vv     ww    -uw  (x 1000, over DU2)  total stress  alike across (cells)\n", NAME, nx, ny, nz, nx*ny*nz/1e6, d0, um + dU/2, um - dU/2, num("amp"), every); flush(stdout)
    last_ = nothing; io = open("$NAME.free", "w"); t0 = time()
    for q in 0:Int(num("samples"))
        q > 0 && LBMBox.step!(s, every); g(d) = reshape(view(s.ua, d*s.N+1:(d+1)*s.N), A, nz); u, v, w = g(0), g(1), g(2); mu, mv, mw = mn(u), mn(v), mn(w); P = (fold(mu, 1.), fold(mn(u .* u) .- mu .^ 2, 1.), fold(mn(v .* v) .- mv .^ 2, 1.), fold(mn(w .* w) .- mw .^ 2, 1.), fold(mn(u .* w) .- mu .* mw, -1.))
        lo, hi = sum(P[1][1:3])/3, sum(P[1][h-2:h])/3; D = hi - lo; phi = (P[1] .- (lo + hi)/2) ./ D; th = sum(.25 .- phi .^ 2); sl = maximum((P[1][k+1] - P[1][k-1])/2 for k in 2:h-1); W = D/sl
        gr, tot = last_ === nothing ? (NaN, NaN) : ((th - last_[1])/(every*D), maximum(abs, cumsum((P[1] .- last_[2]) ./ every))/D^2)                              # total stress: from the change of the mean speed, whatever carries it
        pl = reshape(Array(view(u, :, nz ÷ 4)), nx, ny); pl .-= sum(pl)/length(pl); R(l) = sum(pl .* circshift(pl, (0, l)))/sum(abs2, pl); al = findfirst(l -> R(l) < .5, 0:ny÷2); al = al === nothing ? ny/2 : al - 1
        @printf("%5.1f   %7.2f          %5.2f          %7.4f  %5.1f  %5.1f  %5.1f  %5.1f                   %5.1f         %g\n", q*every*dU/d0, W, W/th, gr, (1000 .* maximum.(P[2:4]) ./ D^2)..., 1000maximum(.-P[5])/D^2, 1000tot, al); flush(stdout)
        write(io, Float64[q*every, th, W, D]); for p in P; write(io, Float64.(p)); end; last_ = (th, P[1]); isfinite(W) || (println("BLEW UP"); break)
    end
    close(io); @printf("ended, %.0f s, %.0f MLUPS\n", time() - t0, s.step*s.N/(time() - t0)/1e6)
end
main()
