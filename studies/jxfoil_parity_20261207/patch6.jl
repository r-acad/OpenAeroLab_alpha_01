# Stage 6 installer: copies full_inverse.jl into <worktree JXfoil>/src, adds its include after point_tools.jl and the exports.
#   julia --startup-file=no patch6.jl <worktree JXfoil>/src
src = ARGS[1]; here = @__DIR__
crlf(s) = replace(replace(s, "\r\n" => "\n"), "\n" => "\r\n")
write(joinpath(src, "full_inverse.jl"), crlf(read(joinpath(here, "full_inverse.jl"), String)))
p = joinpath(src, "JXfoil.jl"); s = replace(read(p, String), "\r\n" => "\n")
if !occursin("full_inverse.jl", s)
    a = "include(\"point_tools.jl\")\n"; occursin(a, s) || error("include anchor"); s = replace(s, a => a * "include(\"full_inverse.jl\")\n")
    b = "    delete_point,\n"; occursin(b, s) || error("export anchor")
    s = replace(s, b => b * "    FullInverse,\n    full_inverse,\n    inverse_speed,\n    set_inverse_alpha!,\n    set_inverse_speed!,\n    filter_inverse_speed!,\n    symmetric_inverse_speed!,\n    set_inverse_te!,\n    perturb_inverse_coefficient!,\n    inverse_airfoil!,\n")
    write(p, crlf(s)); println("JXfoil.jl: include and exports added")
else
    println("JXfoil.jl: already patched")
end
