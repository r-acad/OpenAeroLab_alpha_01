# Stage 7 installer: copies mixed_inverse.jl into <worktree JXfoil>/src, adds its include after full_inverse.jl and the exports.
#   julia --startup-file=no patch7.jl <worktree JXfoil>/src
src = ARGS[1]; here = @__DIR__
crlf(s) = replace(replace(s, "\r\n" => "\n"), "\n" => "\r\n")
write(joinpath(src, "mixed_inverse.jl"), crlf(read(joinpath(here, "mixed_inverse.jl"), String)))
p = joinpath(src, "JXfoil.jl"); s = replace(read(p, String), "\r\n" => "\n")
if !occursin("mixed_inverse.jl", s)
    a = "include(\"full_inverse.jl\")\n"; occursin(a, s) || error("include anchor"); s = replace(s, a => a * "include(\"mixed_inverse.jl\")\n")
    b = "    inverse_airfoil!,\n"; occursin(b, s) || error("export anchor")
    s = replace(s, b => b * "    MixedInverse,\n    mixed_inverse,\n    mixed_speed,\n    set_mixed_segment!,\n    set_mixed_speed!,\n    smooth_mixed_speed!,\n    reset_mixed_speed!,\n    mixed_airfoil!,\n    restore_mixed_airfoil!,\n")
    write(p, crlf(s)); println("JXfoil.jl: include and exports added")
else
    println("JXfoil.jl: already patched")
end
