# Stage 5b: the testset of the NACA 5-digit sections and repanelling at the end of test/runtests.jl (CRLF kept).
#   julia --startup-file=no append_tests5b.jl <worktree JXfoil>
t = joinpath(ARGS[1], "test", "runtests.jl"); s = read(t, String); CRLF = string(Char(13), Char(10)); crlf = occursin(CRLF, s)
s = replace(s, CRLF => "\n")
occursin("NACA 5-digit sections and repanelling", s) && error("already appended")
s = rstrip(s) * "\n" * replace(read(joinpath(@__DIR__, "tests_pane.jl"), String), CRLF => "\n")
write(t, crlf ? replace(s, "\n" => CRLF) : s); println("ok")
