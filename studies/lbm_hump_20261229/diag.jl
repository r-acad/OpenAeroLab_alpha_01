# diag.jl <name> [key=value ...] : the set-up of hump.jl (copied from it) with a watch for the first bad values: every `watch` steps the largest speed and the range of the density, with their places. Processor by default.
using KernelAbstractions, Printf, Random, TOML, Dates
include("hbox.jl"); using .HBox; include("inflow.jl")
const K = Dict{String,String}("watch" => "50", "from" => "0", "show" => "", "stop" => "5000", "geo" => "hump", "m" => "300", "x0" => "-1.1", "x1" => "1.9", "span" => "0.2", "height" => "0.909", "soak" => "0.15", "U" => "0.08", "re" => "936000", "delta" => "0.1", "units" => "40", "block" => "2.5", "every" => "20", "sample" => "3.5", "mix" => "2", "sgs" => "wale", "csgs" => "0.5", "sigma" => "1", "sw" => "1", "sp" => "1", "eddies" => "1", "device" => "cpu", "top" => "0", "thin" => "0.05", "slim" => "0", "soft" => "0", "slow" => "5", "seed" => "1", "off" => "0")
const NAME = ARGS[1]; for a in ARGS[2:end]; k, v = split(a, "="; limit=2); haskey(K, k) || error("unknown key $k"); K[k] = v; end
num(k) = parse(Float64, K[k]); const M = num("m"); const U = num("U"); const T = Float32; const be = K["device"] == "cpu" ? CPU() : (@eval using CUDA; Base.invokelatest(() -> (CUDA.allowscalar(false); CUDABackend())))
function main()
    Random.seed!(Int(num("seed"))); K["device"] == "cpu" || CUDA.seed!(Int(num("seed"))); x0 = num("x0"); nx = round(Int, (num("x1") - x0)*M); ny = round(Int, num("span")*M); nu = U*M/num("re"); base = 2 + num("off")
    line(n) = [parse.(Float64, split(l)) for l in eachline("reference/hump_$n.dat") if !startswith(l, "#")]; at(L, x) = (k = clamp(searchsortedlast([a[1] for a in L], x), 1, length(L) - 1); a = L[k]; b = L[k+1]; a[2] + (b[2] - a[2])*(x - a[1])/(b[1] - a[1]))
    if K["geo"] == "hump"; lo = line("lower"); hi = line("upper"); zl = [base + M*at(lo, x0 + i/M) for i in 0:nx]; zu = [base + M*at(hi, x0 + i/M) for i in 0:nx]; else; zl = fill(base, nx + 1); zu = fill(base + M*num("height"), nx + 1); end
    nz = ceil(Int, maximum(zu)) + 2; del = num("delta")*M; ut, f, th = layer(U, nu, del); H0 = zu[1] - zl[1]; ns = num("soak")*M; soak(x) = (r = clamp((x - (nx - ns))/ns, 0, 1); (.05r^2, .02r^2))
    ht(x, z) = (i = clamp(ceil(Int, x), 1, nx); t = x - i + 1; (z - zl[i]*(1 - t) - zl[i+1]*t, (zu[i] - zl[i])*(1 - t) + (zu[i+1] - zl[i+1])*t)); u2(x, z) = ((d, H) = ht(x, z); (f(max(d, .01))*H0/H, 0., 0., .1ut*exp(-d/del))); nup = ceil(Int, 1.1del) + 2; dk = [k - .5 - base for k in 1:nz]; um = [d > 0 ? f(d) : 0. for d in dk]
    t = @elapsed s = HBox.setup(; nx, ny, nz, zl, zu, nu, friction=(true, false), sample=num("sample"), sgs=Symbol(K["sgs"]), csgs=num("csgs"), sigma=num("sigma"), mix=num("mix"), sw=num("sw"), sp=num("sp"), top=num("top"), thin=num("thin"), slim=num("slim"), soft=num("soft"), rin=U/M/num("slow"), u2, ends=true, um, nup, sponge=soak, backend=be, T)
    E = K["eddies"] == "1" ? Eddies(be, T, ny, nup, dk[1:nup], del, ut, U) : nothing; before = E === nothing ? nothing : s -> put!(s.up, refresh!(E))
    HBox.step!(s, 1; before); W = Int(num("watch")); fl = Array(s.flag); @printf("%s: %d x %d x %d, one chord of travel %.0f steps\n", NAME, nx, ny, nz, M/U)
    if K["show"] != ""; a = parse.(Int, split(K["show"], ",")); for k in a[4]:-1:a[3]; println("layer $k fluid share: ", join([@sprintf("%.4f", s.vol[i, k]) for i in a[1]:a[2]], " ")); end; println("upper wall: ", join([@sprintf("%.3f", zu[i]) for i in a[1]:a[2]+1], " ")); end
    HBox.step!(s, max(0, Int(num("from")) - s.step); before)
    while s.step < num("stop")
        HBox.step!(s, W; before); u = reshape(Array(s.ua), nx, ny, nz, 4); best = [(-Inf, 0, 0, 0) for _ in 1:3]; bad = nothing; best .= Ref((-Inf, 1, 1, 3))
        for k in 1:nz, j in 1:ny, i in 1:nx; fl[i, k] == 0x00 && continue; v = sqrt(u[i, j, k, 1]^2 + u[i, j, k, 2]^2 + u[i, j, k, 3]^2); r = u[i, j, k, 4]; isfinite(v + r) || (bad === nothing && (bad = (i, j, k)); continue)
            v > best[1][1] && (best[1] = (v, i, j, k)); r > best[2][1] && (best[2] = (r, i, j, k)); -r > best[3][1] && (best[3] = (-r, i, j, k)); end
        w((v, i, j, k)) = @sprintf("%+.4f at x/c %.3f, %4.1f cells off a wall (column %d, layer %d, kind %d, share %.4f)", v, x0 + (i - .5)/M, s.dist[i, k], i, k, fl[i, k], s.vol[i, k])
        @printf("%6d (%.2f c)  speed/U %s; density up %s, down %s%s\n", s.step, s.step*U/M, w((best[1][1]/U, best[1][2:4]...)), w(best[2]), w(best[3]), bad === nothing ? "" : "  FIRST BAD CELL $bad"); flush(stdout)
        (bad !== nothing || best[1][1] > .35) && break
    end
end
main()
