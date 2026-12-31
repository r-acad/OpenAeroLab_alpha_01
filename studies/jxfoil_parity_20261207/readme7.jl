# Stage 7: the README subsection on the mixed-inverse design, before "## Front end" (replaced when already there); the stage-6
# line that said it was missing is changed (CRLF kept).
#   julia --startup-file=no readme7.jl <worktree JXfoil>
p = joinpath(ARGS[1], "README.md"); s = read(p, String); CRLF = string(Char(13), Char(10)); crlf = occursin(CRLF, s); s = replace(s, CRLF => "\n")
a = "## Front end"; count(a, s) == 1 || error("anchor")
h = "### Mixed-inverse design"
if occursin(h, s)
    i = first(findfirst(h, s)); j = first(findfirst(a, s)); s = s[1:prevind(s, i)] * s[j:end]
end
b = "- XFOIL's mixed-inverse design (`QDES`), which changes only a part of the outline, is not here yet.\n"
occursin(b, s) && (s = replace(s, b => "- To change only a part of the outline, see the mixed-inverse design below.\n"))
s = replace(s, a => replace(read(joinpath(@__DIR__, "readme_stage7.md"), String), CRLF => "\n") * a)
count(h, s) == 1 || error("subsection count")
write(p, crlf ? replace(s, "\n" => CRLF) : s); println("ok")
