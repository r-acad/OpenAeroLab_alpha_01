# Stage 5b: the README subsection on NACA 5-digit sections and repanelling, before "## Front end" (CRLF kept).
#   julia --startup-file=no readme5b_pane.jl <worktree JXfoil>
p = joinpath(ARGS[1], "README.md"); s = read(p, String); CRLF = string(Char(13), Char(10)); crlf = occursin(CRLF, s); s = replace(s, CRLF => "\n")
occursin("### NACA 5-digit sections and repanelling", s) && error("already inserted")
a = "## Front end"; count(a, s) == 1 || error("anchor")
s = replace(s, a => replace(read(joinpath(@__DIR__, "readme_stage5b.md"), String), CRLF => "\n") * a)
write(p, crlf ? replace(s, "\n" => CRLF) : s); println("ok")
