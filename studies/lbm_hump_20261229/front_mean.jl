# front_time.jl <run> : the pressure jump across a patch's front (last cell of the box minus first cell under the patch) in each stored block of time, at four heights.
include("read_hump.jl"); n = ARGS[1]; xe = parse(Float64, get(ARGS, 2, "0.35")); r = load(n); ie = round(Int, (xe - r.x0)*r.M)
for a in (7.5,); S, _ = means(r, a, 20.0); println("$n, 7.5 to 20: ", join([(k = round(Int, z*r.M + r.base + .5); d(m, w) = (S[ie+1, k, m] - S[ie, k, m])*w; @sprintf("z %.3f dcp %+.4f du %+.4f dw %+.4f |", z, d(4, 2/3/r.U^2), d(1, 1/r.U), d(3, 1/r.U))) for z in (.135, .16, .185, .195)], " ")); end
