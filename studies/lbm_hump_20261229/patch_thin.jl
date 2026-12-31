# patch_thin.jl <code folder> <case> [nu] [steps] [T]: a patch in a stream of almost no viscosity, for long, on the processor: does the pressure stay the same across the patch's front and back? Cases: noise (uniform stream with small noise), shear (speed differs with height), bump (stream over a low smooth bump, slip walls)
const DIR = abspath(ARGS[1]); include(joinpath(DIR, "hbox.jl")); using .HBox; include(joinpath(DIR, "patch.jl")); using .Patches, Printf; const PT = Patches
case = ARGS[2]; nu = parse(Float64, get(ARGS, 3, "2.6e-5")); n = parse(Int, get(ARGS, 4, "16000")); T = get(ARGS, 5, "64") == "32" ? Float32 : Float64
nx, ny, nz, i1, i2, k2 = 48, 4, 24, 13, 36, 13; U = .104; wall(x) = case == "bump" ? 2.3 + 1.5*(1 - cos(2pi*x/nx)) : 2.; lam = nx
u2(x, z) = (U + (case == "shear" ? .02cos(pi*(z - 2)/(nz - 4)) : 0.), 0., 0., case == "noise" ? .004 : .001)
kw = (; friction=(false, false), sgs=:wale, csgs=.5, mix=0.); L = PT.first_level(HBox.setup(; nx, ny, nz, zl=[wall(x) for x in 0:nx], zu=fill(nz - 2., nx + 1), nu, u2, T, kw...))
get(ENV, "NOPATCH", "0") == "1" || PT.add!(L, i1, i2, k2, wall; u2, kw...); PT.start!(L); m0 = HBox.mass(L[1].s); blk = n ÷ 8
for b in 1:8
    acc = zeros(nx, nz, 4); m = 0; for q in 1:blk÷10; PT.steps!(L, 10); a = reshape(Array(L[1].s.ua), nx, ny, nz, 4); acc .+= dropdims(sum(a; dims=2); dims=2)/ny; m += 1; end; acc ./= m
    cp(i, k) = acc[i, k, 4]*2/3/U^2; s = L[1].s; @printf("%s step %6d mass %+.1e | layer: Cp jump at the front, at the back; speed inside minus outside; steepest change from cell to cell of speed ", case, b*blk, HBox.mass(s)/m0 - 1)
    for k in (8, 11, 17); @printf("| %d: %+.4f %+.4f %+.4f %.4f ", k, cp(i1, k) - cp(i1-1, k), cp(i2+1, k) - cp(i2, k), (sum(acc[i1:i2, k, 1])/(i2-i1+1) - sum(acc[[1:i1-1; i2+1:nx], k, 1])/(nx-i2+i1-1))/U, maximum(abs(acc[i+1, k, 1] - 2acc[i, k, 1] + acc[i-1, k, 1]) for i in 2:nx-1)/U); end; println(); flush(stdout); end
