# run_case_low.jl : run_case.jl (unchanged, its md5 is on record) with the low-speed solver's transition rule; same keys, trans=en
#   julia --startup-file=no --threads=4 --project=src run_case_low.jl <tag> trans=en ...
# The trips move by that solver's search too (../shared/transition/en_settle.jl): the reading first, then the line through two tries or the middle of a trip too far forward and one too far
# back. A reading that jumps while its trip moves by less than 0.005 chord ends the search there; the half steps of run_case.jl go round for ever then (h66E2, 30 Dec 2026). en_half=1: the half steps.
any(startswith("trans=en"), ARGS) || error("run_case_low.jl changes the e^N reading only: give trans=en")
include(joinpath(@__DIR__, "..", "shared", "transition", "en_settle.jl"))
const LOW_HALF = "en_half=1" in ARGS; filter!(a -> !startswith(a, "en_half="), ARGS); const LOW_SIDES = Ref{Any}(nothing)
"The next trips after a settled flow whose trips are o and readings r; o itself: the search has ended."
function low_settle(o, r, tmax)
    LOW_SIDES[] === nothing && (LOW_SIDES[] = (EnStation(o[1], 0.1), EnStation(o[2], 0.1))); u, l = LOW_SIDES[]; u.r, l.r = r
    way = max(en_settle!(u, o[2]), en_settle!(l, o[1])); way == 0 ? o : (clamp(u.s, 0.005, tmax), clamp(l.s, 0.005, tmax))
end
const LOADED = Ref(0); const MOVED = Ref(0)
is_trans(e) = e isa Expr && (occursin("cav_trans.jl", string(e)) && !(e.head in (:block, :toplevel)))
move(e) = e
function move(e::Expr)                                                                       # the two lines of the loop that move the trips and end it
    e.head === :(=) && e.args[1] === :t && occursin("rc(r.upper) - o[1]", string(e)) && (MOVED[] += 1; return :(t = low_settle(o, (rc(r.upper), rc(r.lower)), tmax)))
    e.head === :(=) && e.args[1] === :ok && occursin("en_tol", string(e)) && (MOVED[] += 1; return :(ok = t == o))
    Expr(e.head, map(move, e.args)...)
end
function low(e)
    is_trans(e) && (LOADED[] += 1; return Expr(:block, e, :(include(joinpath($(@__DIR__), "cav_trans_low.jl"))), :(println("transition: the low-speed solver's rule (cav_trans_low.jl)"))))
    LOW_HALF || !(e isa Expr) || !occursin("e^N pass", string(e)) ? e : (n = move(e); MOVED[] == 2 || error("run_case.jl's loop has changed: $(MOVED[]) of 2 lines found"); println("trips: the low-speed solver's search (en_settle.jl)"); n)
end
include(low, joinpath(@__DIR__, "run_case.jl"))
