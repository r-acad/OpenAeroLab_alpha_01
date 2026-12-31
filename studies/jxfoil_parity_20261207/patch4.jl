# Stage 4: the flap hinge moment (XFOIL's FMOM, FNEW): the new file hinge_moment.jl and its exports.
root = ARGS[1]
function rep!(file, a, b)
    p = joinpath(root, file); s = read(p, String); CRLF = string(Char(13), Char(10)); LF = string(Char(10))
    if occursin(CRLF, s); a = replace(replace(a, CRLF => LF), LF => CRLF); b = replace(replace(b, CRLF => LF), LF => CRLF); end
    count(a, s) == 1 || error("expected one match in ", file, ": ", first(a, 70), " (", count(a, s), ")")
    write(p, replace(s, a => b)); println("ok ", file, ": ", first(replace(a, '\n' => ' '), 60))
end
CRLF = string(Char(13), Char(10))
write(joinpath(root, "hinge_moment.jl"), replace(replace(read(joinpath(@__DIR__, "hinge_moment.jl"), String), CRLF => "\n"), "\n" => CRLF))
if !occursin("hinge_moment", read(joinpath(root, "JXfoil.jl"), String))
    rep!("JXfoil.jl", "    xfoil_type_conditions, solve_inviscid_case_cl, solve_coupled_case_viscal_cl, solve_coupled_polar_viscal_cl,\n",
        "    xfoil_type_conditions, solve_inviscid_case_cl, solve_coupled_case_viscal_cl, solve_coupled_polar_viscal_cl,\n    hinge_moment, flap_hinge,\n")
    rep!("JXfoil.jl", "include(\"operating_modes.jl\")\n", "include(\"operating_modes.jl\")\ninclude(\"hinge_moment.jl\")\n")
end
