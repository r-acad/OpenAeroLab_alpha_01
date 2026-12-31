# card_check.jl FOLDER: before a launch on the card: are all calls in the two patch kernels of FOLDER (full path of a code_vN) resolved? The card's compiler refuses what the processor tolerates. Checked on code_v10, which the card refused: 59 unresolved
D = ARGS[1]; TAG = basename(D); include(joinpath(D, "hbox.jl")); using .HBox; include(joinpath(D, "patch.jl")); using .Patches, KernelAbstractions; const PT = Patches; const KA = KernelAbstractions
flat(nx, ny, nz; kw...) = HBox.setup(; nx, ny, nz, zl=fill(2., nx + 1), zu=fill(nz - 2., nx + 1), nu=.01, friction=(false, false), sgs=:none, mix=0., T=Float32, kw...)
u2(x, z) = (.05 + .01sin(x), .01, 0., 0.); L = PT.first_level(flat(32, 6, 20; u2)); PT.add!(L, 9, 22, 11, x -> 2.; u2, friction=(false, false), sgs=:none, mix=0.); PT.start!(L); a = L[2]; f = a.s; c = L[1].s; g = a.tin; h = a.tout; T = Float32
function scan(name, k, args, nd)
    it, dyn = KA.partition(k, nd, (16, 1)); ctx = KA.mkcontext(k, first(KA.blocks(it)), nd, it, dyn); ci = Base.code_typed(k.f, Tuple{typeof(ctx), map(typeof, args)...}; optimize=true); bad = String[]
    for (code, _) in ci, (i, x) in enumerate(code.code); x isa Expr && x.head === :(=) && (x = x.args[2]); x isa Expr && x.head === :call || continue; q = x.args[1]; v = q isa GlobalRef ? getfield(q.mod, q.name) : q; v isa Union{Core.Builtin,Core.IntrinsicFunction} && nameof(v) !== :apply_type && nameof(v) !== :_apply_iterate || push!(bad, first(string(x), 120)); end
    println(TAG, " ", name, ": ", length(ci), " method(s), result ", ci[1][2], ", unresolved calls ", length(bad)); foreach(println, first(bad, 4))
end
scan("ring", a.kernels[1], (f.fa, f.ua, c.fb, c.fa, g[1], g[2], g[3], g[4], Int(c.p.nx), Int(c.p.ny), c.N, Int(f.p.nx), f.N, T(.5), T(1), T(.1)), (g[5], Int(f.p.ny)))
scan("under", a.kernels[2], (c.fa, c.ua, f.fa, h[1], h[2], h[3], Int(c.p.nx), c.N, Int(f.p.nx), Int(f.p.ny), f.N, T(1), T(.1)), (h[4], Int(c.p.ny)))
