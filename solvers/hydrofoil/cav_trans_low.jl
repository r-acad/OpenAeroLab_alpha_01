# cav_trans_low.jl (30 Dec 2026, cross-transfer item R3): include after cav_trans.jl and every e^N reading of this solver uses the LOW-SPEED SOLVER'S laminar march
# (../shared/transition/en_low.jl, which reads the rule from the public file): the layer goes on a short way behind a separation while its waves grow. cav_trans.jl stays as it is
# (its md5 is in the records of the AC75 designs). ANALYSIS ONLY: where a separation first appears the reading still jumps (development notes 159.9), so the coupled adjoint is refused.
include_low() = Base.include(EnTransition, joinpath(@__DIR__, "..", "shared", "transition", "en_low.jl"))
include_low()
@eval EnTransition function en_transition(x, y, cp; mach, re, ncrit=9.0, tinf=300.0)
    isdefined(Main, :en_dtdq) && error("the low-speed transition rule is for analysis: the coupled adjoint (cav_adjoint_en.jl) needs the older reader")
    en_transition_low(x, y, cp; mach, re, ncrit, tinf)
end
