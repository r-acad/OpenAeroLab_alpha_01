using Printf
s = replace(read(joinpath(ARGS[1], "tools/tests/pbcav_transition.jl"), String), "\r\n" => "\n"); ENV["SOLVER"] = joinpath(ARGS[1], "solvers", "pbcav_s1030")
include_string(Main, s[1:first(findfirst("@testset \"the predicted transition\" begin\n", s))-1], "head")
a = case(; kw=Dict("PB_SST_NCRIT" => "5")); ra = steady(a); const u, l = P.transition_stations(a.w.turb.tr); println("REFERENCE ", ra.outcome, " ", ra.nstep, " CD ", ra.loads.CD, " stations ", (u, l))
function run(name, su, sl; block=true, hook=(y, st, r, x) -> nothing, opt=P.SteadyOptions())
    v = case(; kw=Dict("PB_SST_NCRIT" => "5")); y = v.w.turb.tr; P.restart_transition!(y, P.station_of(y, su, 1), P.station_of(y, sl, -1); handed=true); x = Dict{Symbol,Any}(:n => 0, :last => (NaN, NaN)); way = String[]
    println("---- ", name)
    r = steady(v; opt, on_step=function (st, r, _)
        block && !y.exact && (y.moves = P.TRANSITION_MOVES); q = P.transition_stations(y); new = q != x[:last]; x[:last] = q; new && push!(way, @sprintf("%d:%.4f/%.4f", r.step, q...)); x[:new] = new; hook(y, st, r, x)
    end)
    q = P.transition_record(y); println("  way ", join(way, " ")); @printf("  %s %s after %d steps, CD %.7f (%+.2f %% of the reference); upper %.4f reads %.4f refused %s tries %d, lower %.4f reads %.4f refused %s tries %d; spoiled %d times\n",
        r.outcome, r.reason, r.nstep, r.loads.CD, 100*(r.loads.CD/ra.loads.CD - 1), q["upper"], q["upper_reading"], q["upper_refused"], y.up.tries, q["lower"], q["lower_reading"], q["lower_refused"], y.lo.tries, x[:n])
    println("  ", P.transition_line(y)); println("  rejections ", r.tally)
end
spoil!(st, f) = foreach(L -> P.lev(st.ux, L) .*= f, 1:P.NTIME)
want(x) = isempty(ARGS[2:end]) || x in ARGS[2:end]
# A: both sides 0.03 from readings that stand still; the flow breaks up whenever the LOWER station lies beyond l - 0.03 + 0.001, whatever the upper one does
want("A") && run("A both sides move, only the lower one breaks the flow", u + 0.03, l - 0.03; hook=(y, st, r, x) -> (y.exact && x[:new] && P.transition_stations(y)[2] > l - 0.029 && (x[:n] += 1; spoil!(st, 1.5))))
# B: the upper station far from a reading that stands still: its whole way changes the drag by more than a tenth; nothing is spoiled
want("B") && run("B upper station 0.25 too far back, no moves while the flow forms", u + 0.25, l)
want("B2") && run("B2 the same with the moves while the flow forms", u + 0.25, l; block=false)
# C: steps refused after a move
want("C") && run("C refused steps after a move", u + 0.03, l; hook=(y, st, r, x) -> (x[:n] == 0 && y.exact && y.up.s != y.up.from && (x[:n] = 1; spoil!(st, 1e6))))

for k in (1, 3); run("D the pressure solver refuses $k time(s) after the first move", u + 0.03, l; hook=(y, st, r, x) -> (x[:n] == 0 && y.exact && y.up.s != y.up.from && (x[:n] = 1; P.MGHIT[] = k))); P.MGHIT[] = 0; end
