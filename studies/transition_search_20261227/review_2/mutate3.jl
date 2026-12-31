const D = @__DIR__; tr(d) = joinpath(D, d, "solvers/pbcav_s1030/src/pbcav/transition.jl"); st(d) = joinpath(D, d, "solvers/pbcav_s1030/src/pbcav/steady_march.jl")
rep(f, p...) = (s = read(f, String); for (a, b) in p; count(a, s) == 1 || error("not once: ", a); s = replace(s, a => b); end; write(f, s))
mk(d) = (rm(joinpath(D, d); recursive=true, force=true); mkpath(joinpath(D, d)); cp(joinpath(D, "v3", "solvers"), joinpath(D, d, "solvers")); cp(joinpath(D, "v3", "tools"), joinpath(D, d, "tools")))
foreach(mk, ("s1", "s2", "s3", "s4", "s5", "r1", "r2"))
rep(tr("s1"), "if t.up.s != t.up.from && t.lo.s != t.lo.from" => "if false")                                  # both sides blamed again
rep(tr("s2"), " || q.same > 2 ? 2*q.longest" => " ? 2*q.longest")                                          # no doubling after three moves
rep(tr("s3"), "w > 0 ? w : sides[3-k]()" => "w")                                                           # in single mode the other side never gets its turn
rep(tr("s4"), "q.longest = TRANSITION_JUMP; q.same = 0), (t.up, t.lo)))\r\n    fu" => "q.longest = TRANSITION_JUMP), (t.up, t.lo)))\r\n    fu")   # the forming phase's count carried over
rep(tr("s5"), "q.longest = TRANSITION_JUMP; q.leaps = true; q.same = 0" => "q.longest = TRANSITION_JUMP; q.leaps = true")   # the count kept over a take-back
# r1: the OLD, too tight step limit and no take-back after a multigrid refusal (are the fixes of findings 1 and 5 held by a test?)
rep(st("r1"), "nway > (judged ? 2 : 1)*max(opt.tr_way, 3nlong)" => "nway > (judged ? 4 : 1)*max(min(opt.tr_way, 150), 2nlong)", "late && (takeback!(st.nstep); refusal = \"\"; nrej = 0; continue)" => "")
# r2: no step limit at all and no take-back after refused steps
rep(st("r2"), " || nway > (judged ? 2 : 1)*max(opt.tr_way, 3nlong))" => ")", "late && (takeback!(st.nstep); nrej = 0; continue)" => "")
