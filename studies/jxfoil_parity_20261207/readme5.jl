# Stage 5: the README section "Geometry tools", ahead of "## Front end" (CRLF kept).
p = joinpath(ARGS[1], "README.md"); s = read(p, String); CRLF = string(Char(13), Char(10)); crlf = occursin(CRLF, s); s = replace(s, CRLF => "\n")
occursin("## Geometry tools", s) && error("already there")
mark = "## Front end\n"; count(mark, s) == 1 || error("mark")
s = replace(s, mark => replace(read(joinpath(@__DIR__, "readme_stage5.md"), String), CRLF => "\n") * mark)
write(p, crlf ? replace(s, "\n" => CRLF) : s); println("ok")
