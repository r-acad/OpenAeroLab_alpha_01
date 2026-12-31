# Stage 5: the geometry tools (XFOIL's GDES): the new file geometry_tools.jl and its exports. Re-run to refresh the file.
root = ARGS[1]
function rep!(file, a, b)
    p = joinpath(root, file); s = read(p, String); CRLF = string(Char(13), Char(10)); LF = string(Char(10))
    if occursin(CRLF, s); a = replace(replace(a, CRLF => LF), LF => CRLF); b = replace(replace(b, CRLF => LF), LF => CRLF); end
    count(a, s) == 1 || error("expected one match in ", file, ": ", first(a, 70), " (", count(a, s), ")")
    write(p, replace(s, a => b)); println("ok ", file, ": ", first(replace(a, '\n' => ' '), 60))
end
CRLF = string(Char(13), Char(10))
write(joinpath(root, "geometry_tools.jl"), replace(replace(read(joinpath(@__DIR__, "geometry_tools.jl"), String), CRLF => "\n"), "\n" => CRLF))
if !occursin("geometry_tools", read(joinpath(root, "JXfoil.jl"), String))
    rep!("JXfoil.jl", "    hinge_moment, flap_hinge,\n",
        "    hinge_moment, flap_hinge,\n    geometry_parameters, thickness_camber, scale_thickness_camber, set_thickness_camber, set_highpoints, scale_le_radius, le_radius,\n    set_te_gap, normalize_airfoil, rotate_airfoil, derotate_airfoil, chord_angle, translate_airfoil, scale_airfoil, corner_angles,\n    bending_properties, interpolate_airfoils,\n")
    rep!("JXfoil.jl", "include(\"hinge_moment.jl\")\n", "include(\"hinge_moment.jl\")\ninclude(\"geometry_tools.jl\")\n")
end
println("installed")
