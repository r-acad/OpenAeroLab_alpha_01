# Derivatives of the geometry tools through dual numbers against central differences; and reference numbers for the tests.
using JXfoil, Printf, ForwardDiff
af = naca4_airfoil(4412)
fd(f, v; h = 1e-6) = (f(v + h) - f(v - h)) / (2h)
ad(f, v) = ForwardDiff.derivative(f, v)
i = 40; j = 120
for (name, f) in (
    ("TFAC  y[40] by tfac", t -> scale_thickness_camber(af; tfac = t, cfac = 1.0).y[i]),
    ("TFAC  y[120] by cfac", c -> scale_thickness_camber(af; tfac = 1.0, cfac = c).y[j]),
    ("TSET  y[40] by thickness", t -> set_thickness_camber(af; thickness = t).y[i]),
    ("TSET  y[120] by camber", c -> set_thickness_camber(af; camber = c).y[j]),
    ("HIGH  y[40] by xthickness", t -> set_highpoints(af; xthickness = t).y[i]),
    ("HIGH  y[120] by xcamber", c -> set_highpoints(af; xcamber = c).y[j]),
    ("LERA  y[70] by rfac", r -> scale_le_radius(af, r; blend = 0.2).y[70]),
    ("TGAP  y[5] by gap", g -> set_te_gap(af, g; blend = 0.5).y[5]),
    ("ADEG  y[40] by angle", a -> rotate_airfoil(af, a).y[i]),
    ("INTE  y[40] by frac", fr -> interpolate_airfoils(af, naca4_airfoil(12), fr).y[i]),
    ("area by thickness", t -> geometry_parameters(set_thickness_camber(af; thickness = t)).area),
    ("LE radius by rfac", r -> geometry_parameters(scale_le_radius(af, r; blend = 0.2)).le_radius),
    ("ixx by thickness", t -> bending_properties(set_thickness_camber(af; thickness = t)).ixx),
    ("camber by camber set", c -> thickness_camber(set_thickness_camber(af; camber = c)).camber))
    v0 = occursin("thickness", name) && !occursin("xthick", name) ? 0.14 : occursin("xthick", name) ? 0.35 : occursin("xcamber", name) ? 0.45 :
         occursin("camber", name) || occursin("cfac", name) ? (occursin("cfac", name) ? 1.2 : 0.03) : occursin("gap", name) ? 0.004 : occursin("angle", name) ? 2.0 :
         occursin("frac", name) ? 0.3 : 1.3
    a = ad(f, v0); d = fd(f, v0)
    @printf("%-28s at %-5g dual %+.8e  difference %+.8e  rel %.1e\n", name, v0, a, d, abs(a - d) / max(abs(d), 1e-12))
end
g = geometry_parameters(af); tc = thickness_camber(af); b = bending_properties(af)
@printf("NACA 4412: chord %.8f area %.8f radius %.8f te_angle %.8f thick %.8f at %.6f camber %.8f at %.6f | getmax t %.8f at %.6f c %.8f at %.6f | ixx %.8e iyy %.8e j %.8e\n",
        g.chord, g.area, g.le_radius, g.te_angle, g.thickness, g.xthickness, g.camber, g.xcamber, tc.thickness, tc.xthickness, tc.camber, tc.xcamber, b.ixx, b.iyy, b.j)
