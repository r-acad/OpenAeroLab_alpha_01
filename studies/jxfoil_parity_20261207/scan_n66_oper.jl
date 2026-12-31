using JXfoil, Printf
af = load_airfoil(ARGS[1])
function scan(re, m, as)
    seed = nothing
    for a in as
        r = solve_coupled_case_viscal(af, a; reynolds = re, ncrit = 9.0, mach = m, continuation_seed = seed)
        @printf("a %7.4f CL %8.5f CD %8.5f xtr %7.4f %7.4f %s %s\n", a, r.cl, r.cd, r.top_xtr, r.bot_xtr, r.provenance.converged ? "" : "NOT CONVERGED", r.provenance.status)
        r.provenance.converged && (seed = r)
    end
end
println("# Re 5.4772e6 M 0.7303"); scan(3e6 / sqrt(0.3), 0.4 / sqrt(0.3), 0.50:0.01:0.66)
println("# Re 4.2426e6 M 0.5657"); scan(3e6 / sqrt(0.5), 0.4 / sqrt(0.5), 3.04:0.01:3.16)
