# front_picture.jl <out.png> [from] [to]: the mean flow of p300a (patch from x 0.35, up to 0.2) minus that of k300 (no patch), on their common cells: speed along x, speed upwards, pressure.
include("read_hump.jl"); using CairoMakie
a, b = parse(Float64, get(ARGS, 2, "7.5")), parse(Float64, get(ARGS, 3, "20")); r = load("k300"); S, _ = means(r, a, b); q = load("p300a"); T, _ = means(q, a, b); @assert (r.nx, r.nz, r.x0) == (q.nx, q.nz, q.x0)
x = [r.x0 + (i - .5)/r.M for i in 1:r.nx]; z = [(k - .5 - r.base)/r.M for k in 1:r.nz]; ok = r.vol .> 0; f = Figure(size=(1500, 1500), fontsize=20)
for (n, (m, w, name, c)) in enumerate(((1, 1/r.U, "Speed along x", .05), (3, 1/r.U, "Speed upwards", .03), (4, 2/3/r.U^2, "Pressure coefficient", .06)))
    D = [ok[i, k] ? (T[i, k, m] - S[i, k, m])*w : NaN for i in 1:r.nx, k in 1:r.nz]; ax = Axis(f[n, 1]; title=name * ": with the patch minus without", titlealign=:left, aspect=DataAspect(), limits=(.0, 1.45, 0, .4)); h = heatmap!(ax, x, z, D; colormap=:balance, colorrange=(-c, c), nan_color=:grey80); lines!(ax, [.35, .35, 1.25, 1.25], [0, .2, .2, 0]; color=:black, linestyle=:dash); Colorbar(f[n, 2], h)
end
save(ARGS[1], f)
for zz in (.13, .15, .18, .22, .3), (m, w, t) in ((1, 1/r.U, "u"), (3, 1/r.U, "w"), (4, 2/3/r.U^2, "cp")); k = argmin(abs.(z .- zz)); println(rpad("z $zz d$t", 12), join([@sprintf("%+.3f", (T[i, k, m] - S[i, k, m])*w) for i in (argmin(abs.(x .- X)) for X in (.0, .2, .3, .33, .345, .352, .36, .38, .42, .5, .6))], " ")); end
