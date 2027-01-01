# outer.jl <run> [from] [to] : is there anything made by the patches in the outer flow? uu, ww and -uw (x 1000 over U^2) and the mean speed along x at fixed heights above the floor; a patch's front, top or end would show as a jump
include("read_hump.jl"); r = load(ARGS[1]); A = parse(Float64, get(ARGS, 2, "15")); B = parse(Float64, get(ARGS, 3, "40")); S, _ = means(r, A, B)
for z in (.14, .155, .165, .18, .195, .21, .23, .26)
    k = clamp(round(Int, z*r.M + r.base + .5), 1, r.nz); println("height ", z)
    for x in (.0, .1, .2, .3, .34, .36, .4, .5, .54, .56, .6, .65, .7, .8, .88, .92, 1., 1.2, 1.24, 1.26, 1.4)
        i = round(Int, (x - r.x0)*r.M + .5); r.vol[i, k] > 0 || continue; u, w = S[i, k, 1], S[i, k, 3]
        @printf("   %.2f  speed %.3f  uu %6.2f  ww %6.2f  -uw %6.2f\n", x, hypot(u, w)/r.U, 1e3*(S[i, k, 5] - u^2)/r.U^2, 1e3*(S[i, k, 7] - w^2)/r.U^2, -1e3*(S[i, k, 8] - u*w)/r.U^2)
    end
end
