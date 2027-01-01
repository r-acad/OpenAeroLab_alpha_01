# edit_lid.jl: code_v15 -> code_v16: in a patch the facets of the lid and the cells under it are not computed: the ring replaces those two layers after every step
s = read("code_v15/hbox.jl", String); p = read("code_v15/patch.jl", String)
one!(t, o, n) = (c = count(o, t); c == 1 || error("$c times: $o"); replace(t, o => n))
s = one!(s, "ends::Bool; ex; end", "ends::Bool; ex; sl::Int; wl::Int; end      # sl, wl: how many facets and wall cells of a row a step computes (all, but not the lid of a patch: patch.jl)")
s = one!(s, "collect(float.(zu)), ends, zer(ns))", "collect(float.(zu)), ends, zer(ns), ns, nw)")
s = one!(s, "t.wi, t.wk, t.lw, p, Int32(N); ndrange=(nw, ny))", "t.wi, t.wk, t.lw, p, Int32(N); ndrange=(nw, ny))      # the lid's cells too: a facet's entries may lie in them")
s = one!(s, "s.ex, p, s.sample, Int32(N); ndrange=(ns, ny))", "s.ex, p, s.sample, Int32(N); ndrange=(s.sl, ny))"); s = one!(s, "t.wg, t.wr, s.so, p, Int32(N); ndrange=(nw, ny))", "t.wg, t.wr, s.so, p, Int32(N); ndrange=(s.wl, ny))")
p = one!(p, "    nxc = Int(P.p.nx); nyc = Int(P.p.ny);", "    wk = Array(s.tab.wk); issorted(wk) || error(\"wall cells out of order\"); s.sl = nx; s.wl = count(<=(lid - 2), wk)      # the lid is the ring's\n    nxc = Int(P.p.nx); nyc = Int(P.p.ny);")
write("code_v16/hbox.jl", s); write("code_v16/patch.jl", p); println("written")
