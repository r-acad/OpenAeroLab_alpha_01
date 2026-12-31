# Stage 3, second correction: a failed first solve of the viscous fixed-lift search (a lift far above the maximum puts the
# inviscid first guess deep in the stall) halves the incidence until a solve converges, instead of giving up.
src = joinpath(@__DIR__, "operating_modes.jl"); s = read(src, String)
a = "            isfinite(a_good) || break                                      # the first solve failed: nothing to step back to\n            a = 0.5 * (a + a_good)                                         # half way back to the last converged incidence\n"
b = "            a = isfinite(a_good) ? 0.5 * (a + a_good) : 0.5 * a            # half way back to the last converged incidence (none yet: half the incidence)\n"
count(a, s) == 1 || error("no match"); write(src, replace(s, a => b))
CRLF = string(Char(13), Char(10))
write(joinpath(ARGS[1], "operating_modes.jl"), replace(replace(read(src, String), CRLF => "\n"), "\n" => CRLF)); println("ok")
