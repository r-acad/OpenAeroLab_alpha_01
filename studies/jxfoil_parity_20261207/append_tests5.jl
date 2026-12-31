# Stage 5: the testset of the geometry tools at the end of test/runtests.jl (CRLF kept), and the header comment.
t = joinpath(ARGS[1], "test", "runtests.jl"); s = read(t, String); CRLF = string(Char(13), Char(10)); crlf = occursin(CRLF, s)
s = replace(s, CRLF => "\n")
occursin("geometry tools (XFOIL's TSET", s) && error("already appended")
s = rstrip(s) * "\n" * replace(read(joinpath(@__DIR__, "tests_gdes.jl"), String), CRLF => "\n")
a = "of fixed lift and the Reynolds/Mach types (XFOIL's CL and TYPE) and of the flap hinge moment (XFOIL's FMOM),\n# against the XFOIL executable.\n"
b = "of fixed lift and the Reynolds/Mach types (XFOIL's CL and TYPE), of the flap hinge moment (XFOIL's FMOM) and of\n# the geometry tools (XFOIL's GDES commands and INTE), against the XFOIL executable.\n"
count(a, s) == 1 || error("header"); s = replace(s, a => b)
write(t, crlf ? replace(s, "\n" => CRLF) : s); println("ok")
