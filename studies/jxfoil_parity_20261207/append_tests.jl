# Stages 3 and 4: the testsets of fixed lift / types and of the hinge moment into test/runtests.jl (CRLF kept). The hinge-moment
# parity testset goes ahead of the first verification-precision testset, the others at the end.
t = joinpath(ARGS[1], "test", "runtests.jl"); s = read(t, String); CRLF = string(Char(13), Char(10)); crlf = occursin(CRLF, s)
s = replace(s, CRLF => "\n")
occursin("flap hinge moment", s) && error("already appended")
rd(n) = replace(read(joinpath(@__DIR__, n), String), CRLF => "\n")
mark = "@testset \"inviscid derivatives against central differences (verification precision)\" begin\n"
count(mark, s) == 1 || error("mark")
s = replace(s, mark => lstrip(rd("tests_hinge_a.jl")) * "\n" * mark)
s = rstrip(s) * "\n" * rd("tests_oper.jl") * rd("tests_hinge_b.jl")
a = "# of forced transition (XFOIL's XTR: the keywords xtr_top, xtr_bot of the viscous solves) and of the Mach number (XFOIL's MACH: the\n# keyword mach), against the XFOIL executable.\n"
b = "# of forced transition (XFOIL's XTR: the keywords xtr_top, xtr_bot of the viscous solves), of the Mach number (XFOIL's MACH: the\n# keyword mach), of fixed lift and the Reynolds/Mach types (XFOIL's CL and TYPE) and of the flap hinge moment (XFOIL's FMOM),\n# against the XFOIL executable.\n"
count(a, s) == 1 || error("header"); s = replace(s, a => b)
write(t, crlf ? replace(s, "\n" => CRLF) : s); println("ok")
