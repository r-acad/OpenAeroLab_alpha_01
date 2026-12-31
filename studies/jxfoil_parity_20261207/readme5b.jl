p = joinpath(ARGS[1], "README.md"); s = read(p, String)
for (a, b) in (("run on single-precision points the same functions give its saved coordinates to 8e-8.", "run on single-precision points, the same functions give its saved y coordinates to 8e-8 (four cases checked)."),
               ("agree with central differences to 1e-9 at the default tolerance.", "agree with central differences to 1e-7 at the default tolerance."))
    count(a, s) == 1 || error("match: ", a); global s = replace(s, a => b)
end
write(p, s); println("ok")
