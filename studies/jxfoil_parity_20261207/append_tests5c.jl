# Stage 5c: the testset of the point commands at the end of test/runtests.jl (CRLF kept).
#   julia --startup-file=no append_tests5c.jl <worktree JXfoil>
t = joinpath(ARGS[1], "test", "runtests.jl"); s = read(t, String); CRLF = string(Char(13), Char(10)); crlf = occursin(CRLF, s)
s = replace(s, CRLF => "\n")
occursin("Point commands (XFOIL's CADD", s) && error("already appended")
s = rstrip(s) * "\n" * replace(read(joinpath(@__DIR__, "tests_point.jl"), String), CRLF => "\n")
write(t, crlf ? replace(s, "\n" => CRLF) : s); println("ok")
