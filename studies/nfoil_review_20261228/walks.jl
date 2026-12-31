# walks.jl <case or NACA number> <equations>: at every whole degree four answers: from rest, one step from the solution a degree below, and a walk from there in steps of 0.25 and of 0.125 degrees. Only lines where they are not all the same (0.001 in lift, 1 % in drag) are printed, with the neighbours from rest.
using JXfoil, Printf; include("cases.jl"); const c, e = ARGS[1], Symbol(ARGS[2]); const M = BLModelParams(equations = e)
const J = haskey(CASES, c) ? [(CASES[c][2], min(CASES[c][3], 1.), min(CASES[c][4], 1.))] : [(parse(Float64, split(l, ",")[2]), 1., 1.) for l in eachline("measured/held_out.csv") if startswith(l, c*",")]
const f = haskey(CASES, c) ? JXfoil.Airfoil(c, pts(CASES[c][1])...) : (length(c) == 5 ? xfoil_naca5_airfoil(parse(Int, c)) : xfoil_naca4_airfoil(parse(Int, c)))
function main(); for (re, xu, xl) in J
    fl = JXfoil._viscal_trip_flow(nothing, re, M, xu, xl, 0.); kw = (reynolds = re, ncrit = 9., repanel = true, model = M, flow = fl, viscal_tol = 1e-4, xfoil_load_normalize_digits = nothing); T = zeros(3)
    D = [(T[1] += @elapsed(r = solve_coupled_case_viscal(f, a; reynolds = re, ncrit = 9., xtr_top = xu, xtr_bot = xl, model = M, check = :never)); r) for a in 0.:22.]; g(r) = r !== nothing && r.provenance.converged; s(p, q) = g(p) && g(q) && abs(p.cl - q.cl) <= 1e-3 && abs(p.cd - q.cd) <= .01p.cd; t(r) = r === nothing ? "   lost        " : @sprintf("%.4f %.5f%s", r.cl, r.cd, g(r) ? " " : "*")
    n = 0; for i in 2:length(D); g(D[i-1]) || (println("$c $e $re $(i-1): the neighbour from rest has not converged; from rest ", t(D[i])); continue); a = i - 1.
        T[2] += @elapsed(q = try; JXfoil._solve_viscal_from_neighbour(D[i-1], f, a; kw...); catch; nothing; end); s(D[i], q) && continue; T[3] += @elapsed(w = JXfoil._solve_viscal_walk(D[i-1], f, a; kw...)); v = JXfoil._solve_viscal_walk(D[i-1], f, a; step = .125, kw...); n += 1
        up = i < length(D) ? D[i+1] : nothing; println("$c $e $re $a: below ", t(D[i-1]), " | rest ", t(D[i]), " | one step ", t(q), " | walk ", t(w), " | finer ", t(v), " | above ", t(up)); flush(stdout); end
    @printf("%s %s %.1e: %d points, %d not the same; seconds: from rest %.1f, one step %.1f, walks %.1f\n", c, e, re, length(D) - 1, n, T...); end; end
main()
