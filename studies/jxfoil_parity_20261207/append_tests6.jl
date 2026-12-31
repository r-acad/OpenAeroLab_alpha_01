# Stage 6: the testset of the full-inverse design at the end of test/runtests.jl (CRLF kept).
#   julia --startup-file=no append_tests6.jl <worktree JXfoil>
t = joinpath(ARGS[1], "test", "runtests.jl"); s = read(t, String); CRLF = string(Char(13), Char(10)); crlf = occursin(CRLF, s)
s = replace(s, CRLF => "\n")
occursin("Full-inverse design (XFOIL's MDES)", s) && error("already appended")
s = rstrip(s) * "\n" * replace(read(joinpath(@__DIR__, "tests_inverse.jl"), String), CRLF => "\n")
write(t, crlf ? replace(s, "\n" => CRLF) : s); println("ok")
