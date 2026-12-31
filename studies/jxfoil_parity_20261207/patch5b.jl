# Stage 5b installer: copies panel_tools.jl into <worktree JXfoil>/src, adds its include after geometry_tools.jl and the exports.
#   julia --startup-file=no patch5b.jl <worktree JXfoil>/src
src = ARGS[1]; here = @__DIR__
crlf(s) = replace(replace(s, "\r\n" => "\n"), "\n" => "\r\n")
write(joinpath(src, "panel_tools.jl"), crlf(read(joinpath(here, "panel_tools.jl"), String)))
p = joinpath(src, "JXfoil.jl"); s = replace(read(p, String), "\r\n" => "\n")
if !occursin("panel_tools.jl", s)
    a = "include(\"geometry_tools.jl\")\n"; occursin(a, s) || error("include anchor"); s = replace(s, a => a * "include(\"panel_tools.jl\")\n")
    b = "    xfoil_naca4_airfoil,\n"; occursin(b, s) || error("export anchor"); s = replace(s, b => b * "    xfoil_naca5_airfoil,\n    repanel_airfoil,\n")
    write(p, crlf(s)); println("JXfoil.jl: include and exports added")
else
    println("JXfoil.jl: already patched")
end
