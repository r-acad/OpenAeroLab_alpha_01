# Stage 7: the testset of the mixed-inverse design at the end of test/runtests.jl (CRLF kept).
#   julia --startup-file=no append_tests7.jl <worktree JXfoil>
t = joinpath(ARGS[1], "test", "runtests.jl"); s = read(t, String); CRLF = string(Char(13), Char(10)); crlf = occursin(CRLF, s)
s = replace(s, CRLF => "\n")
occursin("Mixed-inverse design (XFOIL's QDES)", s) && error("already appended")
s = rstrip(s) * "\n" * replace(read(joinpath(@__DIR__, "tests_mixed.jl"), String), CRLF => "\n")
write(t, crlf ? replace(s, "\n" => CRLF) : s); println("ok")
