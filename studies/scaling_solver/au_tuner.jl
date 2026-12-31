# =====================================================================================================================
# The SIMPLEC factor found as the march goes (24 Dec 2026). The best 1 - cpl_au falls with the cell size and changes during a run: 0.1 to 0.2 on 5,000
# cells, 0.03 on 175,104, 0.01 on 700,416 late in the run. The factor is in the preconditioner only, so any value gives the same solution.
# One accepted step out of a few is a trial with 1 - cpl_au larger or smaller by STEP; it is kept when its solve needed fewer iterations for
# each factor e of reduction, and the next step then tries further the same way. After a miss the other way is tried; when both miss, the trials get rarer.
# =====================================================================================================================
mutable struct FactorTuner
    e::Float64; dir::Int; trial::Bool; base::Float64; cost::Float64; count::Int; wait::Int; misses::Int; lo::Float64; hi::Float64
end
FactorTuner(au; lo=0.002, hi=0.3) = FactorTuner(clamp(1 - au, lo, hi), -1, false, NaN, NaN, 0, 2, 0, lo, hi)
const TUNE_STEP = 1.5; const TUNE_GAIN = 0.97; const TUNE_WAIT = (2, 16)
tuned_factor(t::FactorTuner) = 1 - t.e
"The next step's factor, from this accepted step's solve: its iterations and the reduction of the residual."
function tune!(t::FactorTuner, iters::Integer, r0::Real, rest::Real)
    (iters > 0 && isfinite(r0) && isfinite(rest) && 0 < rest < r0) || return tune_failed!(t)
    c = iters/log(r0/rest)
    if t.trial
        if c < TUNE_GAIN*t.cost; t.base = t.e; t.cost = c; t.misses = 0; t.wait = TUNE_WAIT[1]; return _trial!(t); end
        return tune_failed!(t)
    end
    t.base = t.e; t.cost = c; t.count += 1
    t.count >= t.wait ? _trial!(t) : t
end
function _trial!(t::FactorTuner)
    e = clamp(t.base*TUNE_STEP^t.dir, t.lo, t.hi); t.count = 0
    e == t.base && (t.dir = -t.dir; e = clamp(t.base*TUNE_STEP^t.dir, t.lo, t.hi))
    t.e = e; t.trial = true; t
end
"A trial that was no better, or a step that was refused: back to the last factor that was."
function tune_failed!(t::FactorTuner)
    t.trial || return t
    t.e = t.base; t.trial = false; t.count = 0; t.dir = -t.dir; t.misses += 1
    iseven(t.misses) && (t.wait = min(2t.wait, TUNE_WAIT[2])); t
end
