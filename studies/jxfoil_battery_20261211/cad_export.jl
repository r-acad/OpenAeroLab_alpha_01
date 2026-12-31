# W1.10 battery, group C (REGISTRATION section 3): the definitions S1 and S2 made by Airfoil Lab's own server functions
# (AirfoilNurbs.fit_outline, set_trailing_edge) and exported as the app's export route does it (normalised, then
# AirfoilNurbsExport.step_text / iges_text at chord 1000 mm, span 0 and 500 mm). S3 is exported by the hand-off tool
# nurbs_definition.jl (run_battery.jl calls it). Writes <out>/cad/<s>.nurbs.json and <s>_span<0|500>.<stp|igs>; prints the
# descriptive fit deviation.
#   julia --startup-file=no --project=<public>/third_party/JXfoil cad_export.jl <sections dir> <out dir>
using JXfoil, Printf, JSON3
const PUBLIC = get(ENV, "LUDWIG_PUBLIC_ROOT", normpath(joinpath(@__DIR__, "..", "..", "..", "01_PUBLIC_PROJECT_REPOSITORY")))
include(joinpath(PUBLIC, "apps", "airfoil_web", "src", "geometry", "nurbs_airfoil.jl"))
include(joinpath(PUBLIC, "apps", "airfoil_web", "src", "geometry", "nurbs_export.jl"))
const N = AirfoilNurbs
sdir = ARGS[1]; odir = joinpath(ARGS[2], "cad"); mkpath(odir)
af1 = naca4_airfoil(4412)
S1, d1 = N.fit_outline(af1.x, af1.y; degree = 4, ncp = 15, name = "NACA 4412")
S1 = N.set_trailing_edge(S1, 0.0)
af2 = load_airfoil(joinpath(sdir, "n652415.dat"))
S2, d2 = N.fit_outline(af2.x, af2.y; degree = 5, ncp = 19, name = "NACA 65(2)-415")
S2 = N.set_trailing_edge(S2, 0.004)
for (tag, S, d, src) in (("s1", S1, d1, "naca4_airfoil(4412), $(length(af1.x)) points"), ("s2", S2, d2, "sections/n652415.dat, $(length(af2.x)) points"))
    Sn, scale = N.normalised(S)                                              # as the app's export route (_nurbs_export)
    write(joinpath(odir, tag * ".nurbs.json"), JSON3.write(N.definition_dict(Sn)))
    for span in (0.0, 500.0)
        write(joinpath(odir, @sprintf("%s_span%d.stp", tag, span)), AirfoilNurbsExport.step_text(Sn; chord_mm = 1000.0, span_mm = span))
        write(joinpath(odir, @sprintf("%s_span%d.igs", tag, span)), AirfoilNurbsExport.iges_text(Sn; chord_mm = 1000.0, span_mm = span))
    end
    @printf("%s: %s, degree %d, %d control points, trailing edge %s; fitted to %s: largest distance of the (densely resampled) points from the fitted curve %.2e chord; normalisation scale %.9f\n",
            tag, Sn.name, Sn.p, N.ncp(Sn), N.te_gap(Sn) > 1e-9 ? @sprintf("open %.6f", N.te_gap(Sn)) : "closed", src, d, scale)
end
