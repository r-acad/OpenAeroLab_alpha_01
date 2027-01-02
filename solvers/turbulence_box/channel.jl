# channel.jl: the box between two walls, with the conservative wall of vbox.jl (bins by the distance of the fluid part's centroid, means weighted by the fluid volume). <name> [key=value ...]: turbulent channel at friction Reynolds number 1991 with box.jl; reading by README.md. Keys and defaults below. Writes results/channel/<name>.toml (reading) and .csv (profile), and prints a line every unit of time (half-width over friction velocity).
using KernelAbstractions, Printf, Random, DelimitedFiles, TOML, Dates
# The reference profile is needed from the start (README.md says where to get it). A run that gives no numbers any more ends with exit code 1. Input that the program would not understand is refused.
include("vbox.jl"); using .VBox; const B = VBox; include("inputs.jl")
const K = Dict{String,String}("geo" => "flat", "slope" => "0.25", "H" => "20", "lx" => "3.2", "ly" => "2", "sample" => "3.5", "tf" => "0", "sgs" => "wale", "csgs" => "", "sigma" => "1", "mix" => "2", "sw" => "1", "off" => "0", "along" => "0", "ut" => "0.004", "units" => "24", "skip" => "12", "every" => "50", "device" => "cpu", "seed" => "1", "retau" => "1990.6", "save" => "", "noise" => "0.9")
const NAME = runname(ARGS); inputs!(K, ARGS[2:end]; words=Dict("geo" => ("flat", "tilted"), "sgs" => ("wale", "vreman", "none", "given"), "device" => ("cpu", "cuda")), switches=("along",), whole=("every", "seed"), texts=("save",), positive=("H", "lx", "ly", "ut", "retau", "units", "every"), own=K -> K["csgs"] == "" && (K["csgs"] = CSGS[K["sgs"]]))
K["along"] == "1" && K["geo"] == "flat" && error("along=1 turns the stream along the stairs of a tilted wall: it needs geo=tilted")
const REFFILE = joinpath(@__DIR__, "data", "LM_Channel_2000_mean_prof.dat"); isfile(REFFILE) || error("the reference profile $REFFILE is not part of this repository: README.md says where to get it")
num(k) = parse(Float64, K[k]); const ut = num("ut"); const be = K["device"] == "cpu" ? CPU() : (@eval using CUDA; Base.invokelatest(() -> (CUDA.allowscalar(false); CUDABackend())))
if K["geo"] == "flat"
    H = num("H"); h = Int(H); nx = round(Int, num("lx")*H); nz = 2h + 3; sh = 0; dir = (1., 0., 0.); nrm = (0., 0., 1.); sd = (x, y, z) -> min(z - 1 - num("off"), 2H + 1 + num("off") - z); area(nx, ny) = 2.0nx*ny
else                                                                                      # walls rise `slope` cells in one: 0.25 (14 degrees), 0.5, 1
    S = num("slope"); c = 1/sqrt(1 + S^2); nz = round(Int, 2num("H")/c) + 4; H = (nz - 4)*c/2; nx = 4round(Int, num("lx")*num("H")*c/4); sh = mod(round(Int, nx*S), nz); dir = (c, 0., c*S); nrm = (-c*S, 0., c); OF = num("off"); sd = (x, y, z) -> (d = mod(z - S*x - 2 - OF, nz)*c; d <= 2H ? min(d, 2H - d) : -min(d - 2H, nz*c - d)); area(nx, ny) = 2.0nx*ny/c; end
const AL = K["along"] == "1"; AL && (nx = 4round(Int, num("ly")*num("H")*c/4); sh = mod(round(Int, nx*S), nz); dir = (0., 1., 0.))      # along=1: the stream runs along the stairs (y) instead of climbing them
ny = round(Int, num(AL ? "lx" : "ly")*H); nu = ut*H/num("retau"); F = ut^2/H .* dir; Random.seed!(Int(num("seed"))); const TU = H/ut                       # steps in one unit of time
ph = 2pi .* rand(3, 12); m = [(rand(1:3), rand(1:3), rand(1:3)) for _ in 1:12]; Lx = AL ? ny : nx/dir[1]; Ly = AL ? nx/c : ny
function u0(x, y, z); d = sd(x, y, z); d <= 0 && return (0., 0., 0.); s = AL ? y : x*dir[1] + z*dir[3]; yy = AL ? x*c + z*S*c : y; g = sin(pi*min(d, H)/2H)*(1 - exp(-d/2)); v = zeros(3)
    for a in 1:12, q in 1:3; v[q] += num("noise")*ut*g*sin(2pi*m[a][1]*s/Lx + ph[1, a] + q)*cos(2pi*m[a][2]*yy/Ly + ph[2, a]*q)*cos(pi*m[a][3]*d/H + ph[3, a]); end; Tuple(ut*Float64(B.uplus(d*ut/nu)) .* dir .+ v); end
const PL = K["geo"] == "flat" ? ((1. + num("off"), 0., 1), (2H + 1 + num("off"), 0., -1)) : ((2. + OF, S, 1), (nz - 2. + OF, S, -1)); s = B.setup(PL; nx, ny, nz, sh, nu, F, sample=num("sample"), tf=num("tf") == 0 ? 1. : 1/(num("tf")*TU), sgs=Symbol(K["sgs"] == "given" ? "none" : K["sgs"]), csgs=num("csgs"), sigma=num("sigma"), mix=num("mix"), sw=num("sw"), given=K["sgs"] == "given" ? (d -> .4ut*d*(1 - d/2H)) : nothing, u0, backend=be)
fl = Array(s.flag) .!= 0; ctr = [(i - .5, j - .5, k - .5) for i in 1:nx, j in 1:ny, k in 1:nz]; dist = reshape(copy(s.dist), nx, ny, nz); const VO = s.vol
side = [fl[i+nx*(j-1+ny*(k-1))] && sd((ctr[i, j, k] .+ .01 .* nrm)...) < sd(ctr[i, j, k]...) ? -1 : 1 for i in 1:nx, j in 1:ny, k in 1:nz]             # -1: nearer the upper wall
bin = [d > 0 ? clamp(ceil(Int, d), 1, ceil(Int, H)) : 0 for d in dist]; nb = ceil(Int, H); nf = count(>(0), bin); dm = [sum(dist[bin .== b])/count(==(b), bin) for b in 1:nb]
acc = zeros(8, nb); two = zeros(2, 2, nb); cnt = 0;                                      # two: speed along the stream, and count, for the lower and the upper wall apart
 hist = Tuple{Float64,Float64,Float64}[]; N = nx*ny*nz; const EV = Int(num("every")); M0 = B.mass(s)
const scratch = zeros(8, nb)
sample!(acc) = tally!(acc, two, Array(s.ua), bin, side, VO, dir, nrm, N, AL, acc !== scratch)
function tally!(acc, two, u, bin, side, VO, dir, nrm, N, AL, keep)      # everything passed in: with globals this loop took 85 % of a run
    ub = 0.
    @inbounds for c in 1:N; b = bin[c]; b == 0 && continue; a = u[c]*dir[1] + u[c+N]*dir[2] + u[c+2N]*dir[3]; w = (u[c]*nrm[1] + u[c+2N]*nrm[3])*side[c]; v = AL ? u[c]*nrm[3] - u[c+2N]*nrm[1] : u[c+N]; V = VO[c]; ub += V*a; acc[1, b] += V*a; acc[2, b] += V*w; acc[3, b] += V*v; acc[4, b] += V*a*a; acc[5, b] += V*w*w; acc[6, b] += V*v*v; acc[7, b] += V*a*w; acc[8, b] += V; keep && (q = side[c] == 1 ? 1 : 2; two[1, q, b] += V*a; two[2, q, b] += V); end; ub/sum(VO); end
fric() = (w = Array(s.wm); sum(sum(w[d, :])*dir[d] for d in 1:3)/area(nx, ny)/ut^2)
@printf("%s: %s %d x %d x %d, half-width %.2f, %d wall cells, %s; unit of time %d steps\n", NAME, K["geo"], nx, ny, nz, H, s.nw, K["device"], TU); flush(stdout)
B.step!(s, 2); t0 = time(); tstep = 0.; n = 0; tot = round(Int, num("units")*TU); dead = false; 
while n < tot
    global n += EV; global tstep += @elapsed B.step!(s, EV); av = n > num("skip")*TU; ub = sample!(av ? acc : scratch); av && (global cnt += 1); push!(hist, (n/TU, ub/ut, fric()))
    if !isfinite(ub) || abs(ub/ut) > 60; println("BLEW UP at $(round(n/TU, digits=2)) units"); global dead = true; break; end
    if floor(n/TU) > floor((n - EV)/TU); w = [h for h in hist if h[1] > n/TU - 1]; @printf("  %5.1f  bulk %.3f  friction %.3f  mass %.1e  %.1f MLUPS\n", n/TU, sum(x[2] for x in w)/length(w), sum(x[3] for x in w)/length(w), B.mass(s)/M0 - 1, n*nf/tstep/1e6); flush(stdout); end
end
isdir("results/channel") || mkpath("results/channel"); R = Dict{String,Any}("name" => NAME, "keys" => K, "half_width" => H, "cells" => N, "fluid_cells" => nf, "steps" => n, "mlups" => n*nf/tstep/1e6, "blew_up" => dead, "date" => Dates.format(now(), "yyyy-mm-dd HH:MM"))
const REF = [parse.(Float64, split(l)) for l in eachline(REFFILE) if !startswith(strip(l), "%") && !isempty(strip(l))]
ref(y) = (k = findfirst(r -> r[1] >= y, REF); k === nothing ? REF[end][3] : k == 1 ? REF[1][3] : (a = REF[k-1]; b = REF[k]; a[3] + (b[3] - a[3])*(y - a[1])/(b[1] - a[1])))
if !dead
    a = [h for h in hist if h[1] > num("skip")]; q = length(a) ÷ 4; mb(i) = sum(x[2] for x in a[(i-1)*q+1:i*q])/q; ubm = sum(x[2] for x in a)/length(a); fr = sum(x[3] for x in a)/length(a); R["bulk"] = ubm; R["quarters"] = mb.(1:4); R["friction"] = fr
    R["bulk_error_pct"] = 100(ubm/21.79 - 1); R["steady"] = abs(mb(4)/mb(3) - 1) < .01; tw = two[1, :, :] ./ two[2, :, :] ./ ut; ga = [tw[1, b] - tw[2, b] for b in 1:nb if .1H <= dm[b] <= .5H]; R["walls_apart"] = maximum(abs, ga); R["lower"] = tw[1, :]; R["upper"] = tw[2, :]; R["pass"] = abs(ubm/21.79 - 1) < .05 && abs(fr - 1) < .02 && R["steady"] && R["walls_apart"] < 1
    p = acc[1:7, :] ./ acc[8:8, :]; U = p[1, :] ./ ut; W = p[2, :] ./ ut; uu = sqrt.(max.(p[4, :] ./ ut^2 .- U .^ 2, 0)); ww = sqrt.(max.(p[5, :] ./ ut^2 .- W .^ 2, 0)); vv = sqrt.(max.(p[6, :] ./ ut^2 .- (p[3, :] ./ ut) .^ 2, 0)); uw = -(p[7, :] ./ ut^2 .- U .* W)
    writedlm("results/channel/$NAME.csv", vcat(["y_H" "yplus" "Uplus" "Uref" "urms" "vrms" "wrms" "uw"], hcat(dm ./ H, dm .* ut ./ nu, U, ref.(dm ./ H), uu, vv, ww, uw)), ',')
    lin(y) = (k = findfirst(>=(y*H), dm); k === nothing ? U[end] : k == 1 ? U[1] : U[k-1] + (U[k] - U[k-1])*(y*H - dm[k-1])/(dm[k] - dm[k-1])); R["profile_minus_reference"] = Dict(string(y) => lin(y) - ref(y) for y in (.1, .2, .3, .5, .75))
    @printf("WALLS %s: lower minus upper, friction speeds, between .1 and .5 of the half-width: largest %.2f; by cell: %s\n", NAME, R["walls_apart"], join([@sprintf("%+.1f", tw[1, b] - tw[2, b]) for b in 1:min(nb, 12)], " "))
    @printf("READ %s: bulk %.2f (reference 21.79, %+.1f %%), quarters %s, friction %.3f, %s; profile minus reference at .1 .2 .3 .5 .75: %s; %.1f MLUPS\n", NAME, ubm, R["bulk_error_pct"], join([@sprintf("%.2f", mb(i)) for i in 1:4], " "), fr, R["pass"] ? "PASS" : "no pass", join([@sprintf("%+.2f", lin(y) - ref(y)) for y in (.1, .2, .3, .5, .75)], " "), R["mlups"])
else; R["pass"] = false; end
if !isempty(K["save"]); open(io -> (write(io, Int64[nx, ny, nz]); write(io, Float64[H, ut, dir..., nrm...]); write(io, Float32.(dist)); write(io, Float32.(Array(s.ua)[1:3N]))), K["save"], "w"); end     # last velocity field, for picture.jl
open(io -> TOML.print(io, R; sorted=true), "results/channel/$NAME.toml", "w"); dead && exit(1)
