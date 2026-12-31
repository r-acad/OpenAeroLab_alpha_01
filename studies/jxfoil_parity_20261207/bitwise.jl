# Free-transition results printed to the last bit: run in the public tree and in the worktree, then compare the two outputs.
using JXfoil, Printf
for (file, re, as) in ((ARGS[1], 3e6, [-2.0, 0.0, 2.0, 4.0, 6.0, 8.0]), (ARGS[2], 6e6, [0.0, 4.0, 8.0, 12.0]), (ARGS[2], 5e5, [0.0, 3.0, 6.0]), (ARGS[3], 1e6, [0.0, 2.0, 4.0]))
    af = load_airfoil(file)
    for q in solve_coupled_polar_viscal(af, as; reynolds=re, ncrit=9.0, sweep_anchor=0.0)
        println(basename(file), " ", re, " ", q.alpha_deg, " ", repr(q.cl), " ", repr(q.cd), " ", repr(q.cm_c4), " ", repr(q.top_xtr), " ", repr(q.bot_xtr), " ", q.provenance.iterations, " ", bitstring(hash(q.upper.ue)), " ", hash([p.t for p in q.lower.primary]))
    end
    q = solve_coupled_case_viscal(af, 3.0; reynolds=re, ncrit=9.0)
    println(basename(file), " single ", repr(q.cl), " ", repr(q.cd), " ", repr(q.top_xtr), " ", hash([p.d for p in q.upper.primary]))
end
