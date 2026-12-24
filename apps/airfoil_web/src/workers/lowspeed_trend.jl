# lowspeed_trend.jl -- the start of a sweep's angle in the steady mode: the straight line through the solutions of the two angles before it.
#
# Measured on 23 Dec 2026 (NACA 0012, Re 3e6, 73,728 cells, GPU, steps of 2 degrees, 4 to 14 degrees): the line needs about two thirds of the time of a
# fresh start and gives the same loads. The previous angle's state alone is slower than a fresh start: its error is of first order in
# the step, and the march has to carry that change of circulation through the whole field. Three angles save another tenth, mostly near the stall;
# two are kept because their line amplifies less. At steps of 4 degrees the line saves a tenth.
module LowspeedTrend
using Serialization
"The longest step in incidence, degrees, and the largest ratio of it to the step before."
const STEP_MAX = 4.0
const RATIO_MAX = 1.5

"""
    trend_state!(st, files, alpha, fields, check) -> (; gamma, from)

Write into `st` the state at `alpha` on the line through the two saved states `files` (the latest first). Fields that are positive in both
(density, k, omega, eddy viscosity) are continued in their logarithm, so they stay positive. `check(saved)` throws if a state belongs to another case.
"""
function trend_state!(st, files, alpha::Real, fields, check)
    length(files) == 2 || error("two earlier angles are needed")
    a, b = (open(deserialize, f) for f in files); check(a); check(b)
    d = a["alpha_deg"] - b["alpha_deg"]; r = d == 0 ? Inf : (alpha - a["alpha_deg"])/d
    0 < r <= RATIO_MAX && abs(alpha - a["alpha_deg"]) <= STEP_MAX + 1e-9 ||
        error("incidences ", b["alpha_deg"], ", ", a["alpha_deg"], " and ", alpha, " degrees: steps too uneven or longer than ", STEP_MAX)
    new = map(fields) do f
        x, y = a[string(f)], b[string(f)]; size(x) == size(y) == size(getfield(st, f)) || error("state size differs for $f")
        z = !isempty(x) && all(>(0), x) && all(>(0), y) ? x .* (x ./ y) .^ r : x .+ r .* (x .- y)
        all(isfinite, z) || error("nonfinite state in $f"); z
    end
    gamma = a["gamma"] + r*(a["gamma"] - b["gamma"]); isfinite(gamma) || error("nonfinite circulation")
    foreach((f, z) -> copyto!(getfield(st, f), z), fields, new)
    st.t = 0.0; st.nstep = 0
    (; gamma, from=[b["alpha_deg"], a["alpha_deg"]])
end
end
