# Stage 5c installer: copies point_tools.jl into <worktree JXfoil>/src, adds its include after panel_tools.jl and the exports.
#   julia --startup-file=no patch5c.jl <worktree JXfoil>/src
src = ARGS[1]; here = @__DIR__
crlf(s) = replace(replace(s, "\r\n" => "\n"), "\n" => "\r\n")
write(joinpath(src, "point_tools.jl"), crlf(read(joinpath(here, "point_tools.jl"), String)))
p = joinpath(src, "JXfoil.jl"); s = replace(read(p, String), "\r\n" => "\n")
if !occursin("point_tools.jl", s)
    a = "include(\"panel_tools.jl\")\n"; occursin(a, s) || error("include anchor"); s = replace(s, a => a * "include(\"point_tools.jl\")\n")
    b = "    repanel_airfoil,\n"; occursin(b, s) || error("export anchor")
    s = replace(s, b => b * "    refine_corners,\n    halve_points,\n    scale_y_linear,\n    remove_short_segments,\n    add_point,\n    move_point,\n    delete_point,\n")
    write(p, crlf(s)); println("JXfoil.jl: include and exports added")
else
    println("JXfoil.jl: already patched")
end
