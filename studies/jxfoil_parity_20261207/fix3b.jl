# Stage 3, correction: the inviscid fixed-lift secant stops at the best incidence once its steps no longer change the lift
# (single-precision panel solution: a lift of 3 is resolved to 2.4e-7, so the 1e-7 tolerance could not be met there).
src = joinpath(@__DIR__, "operating_modes.jl"); s = read(src, String)
a = """    a0 = isnothing(alpha_guess) ? 0.0 : float(alpha_guess)
    res = solve(a0); r0 = res.cl - cl
    abs(r0) <= 1.0e-7 && return res
    a1 = a0 - r0 / slope
    for _ in 1:30
        res = solve(a1); r1 = res.cl - cl
        abs(r1) <= 1.0e-7 && return res
        a2 = (r1 == r0) ? a1 - r1 / slope : a1 - r1 * (a1 - a0) / (r1 - r0)
        a0, r0, a1 = a1, r1, a2
    end
    throw(ErrorException("the inviscid incidence for C_L = \$(cl) was not found"))
"""
b = """    a0 = isnothing(alpha_guess) ? 0.0 : float(alpha_guess)
    res = solve(a0); r0 = res.cl - cl
    abs(r0) <= 1.0e-7 && return res
    best = res; a1 = a0 - r0 / slope
    for _ in 1:30
        res = solve(a1); r1 = res.cl - cl
        abs(r1) < abs(best.cl - cl) && (best = res)
        abs(r1) <= 1.0e-7 && return res
        a2 = (r1 == r0) ? a1 - r1 / slope : a1 - r1 * (a1 - a0) / (r1 - r0)
        # the panel solution is in single precision: once the steps no longer move the lift, the best incidence is the answer
        abs(a2 - a1) < 1.0e-6 && abs(best.cl - cl) <= 4 * eps(Float32) * max(1.0, abs(cl)) && return best
        a0, r0, a1 = a1, r1, a2
    end
    abs(best.cl - cl) <= 1.0e-5 && return best
    throw(ErrorException("the inviscid incidence for C_L = \$(cl) was not found (closest: C_L \$(best.cl) at \$(best.alpha_deg) deg)"))
"""
count(a, s) == 1 || error("no match"); write(src, replace(s, a => b))
CRLF = string(Char(13), Char(10))
write(joinpath(ARGS[1], "operating_modes.jl"), replace(replace(read(src, String), CRLF => "\n"), "\n" => CRLF)); println("ok")
