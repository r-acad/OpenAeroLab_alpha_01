# Are the gaps to XFOIL its single precision? The same tools on Float32 points (one command each). Argument: this folder (julia --project=<worktree JXfoil> gdes_check_g2.jl .). The tools run at XFOIL's tolerance (tol = 1e-5).
using JXfoil, Printf
d = ARGS[1]
function readxy(p)
    x = Float64[]; y = Float64[]
    for l in readlines(p)[2:end]; t = split(l); length(t) == 2 || continue; push!(x, parse(Float64, t[1])); push!(y, parse(Float64, t[2])); end
    x, y
end
f32(af) = JXfoil.Airfoil{Float32}(af.name, Float32.(af.x), Float32.(af.y))
gap(tag, a) = (xy = readxy(joinpath(d, "gdes", "x_$tag.dat")); (maximum(abs.(xy[1] .- a.x)), maximum(abs.(xy[2] .- a.y))))
c9 = JXfoil.load_airfoil(joinpath(d, "sections/c9.dat")); n66 = JXfoil.load_airfoil(joinpath(d, "sections/n66.dat")); n12 = JXfoil.load_airfoil(joinpath(d, "sections/n12jx.dat"))
@printf("c9 gap of the loaded file: %.3e\n", hypot(c9.x[1] - c9.x[end], c9.y[1] - c9.y[end]))
for (tag, af, op) in (("c9_tgap", c9, a -> set_te_gap(a, 0.008; blend = 0.6)), ("n66_high", n66, a -> set_highpoints(a; xthickness = 0.35, xcamber = 0.45, tol = 1.0e-5)),
                      ("c9_high", c9, a -> set_highpoints(a; xthickness = 0.30, xcamber = 0.60, tol = 1.0e-5)), ("n66_tset", n66, a -> set_thickness_camber(a; thickness = 0.10, camber = 0.03, tol = 1.0e-5)))
    a64 = op(af); a32 = op(f32(af))
    @printf("%-9s Float64: x %.1e y %.1e | Float32: x %.1e y %.1e | thickness %.6f / %.6f\n", tag, gap(tag, a64)..., gap(tag, a32)..., geometry_parameters(a64).thickness, geometry_parameters(f32(a32)).thickness)
end
for (tag, af) in (("n12", n12), ("n66", n66), ("c9", c9))
    b = bending_properties(af); c = bending_properties(f32(af))
    @printf("%s BEND Float64 iyy %.6e ixx %.6e j %.6e | Float32 iyy %.6e ixx %.6e j %.6e\n", tag, b.iyy, b.ixx, b.j, c.iyy, c.ixx, c.j)
end
