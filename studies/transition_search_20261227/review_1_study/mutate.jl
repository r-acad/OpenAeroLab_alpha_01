rep(f, p...) = (s = read(f, String); for (a, b) in p; count(a, s) == 1 || error("not once: ", a); s = replace(s, a => b); end; write(f, s))
f(d) = joinpath(@__DIR__, d, "solvers/pbcav_s1030/src/pbcav/steady_march.jl")
# 1: a take-back that brings back the stations but NOT the flow
rep(f("mut1"), "astall = 0; back!(kept[1], kept[2]); set_laminar!(w.turb, m, be)" => "astall = 0; set_laminar!(w.turb, m, be)")
# 2: no take-back after refused steps, and no limit on the steps after a move
rep(f("mut2"), "late && (takeback!(st.nstep); nrej = 0; continue)" => "", " || nway > (judged ? 4 : 1)*max(TRANSITION_WAY, 2nlong))" => ")")
