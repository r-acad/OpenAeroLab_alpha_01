# edit_seam.jl: code_v14 -> code_v15 (patch.jl): the moments of the cells around a patch's ring are formed once (they were formed for each of the eight or more fine cells that use them, twice in time); under a patch only a band along its edge is renewed every step, all of it at the end of steps!
s = read("code_v14/patch.jl", String); one!(o, n; k=1) = (c = count(o, s); c == k || error("$c times: $o"); global s = replace(s, o => n))
sub!(a, b, new) = (i = findfirst(a, s)[1]; j = findnext(b, s, i)[1]; global s = s[1:prevind(s, i)]*new*s[j:end])
one!("ic::Int; kc::Int; tin; tout; w;", "ic::Int; kc::Int; tin; tout; edge; band::Matrix{Bool}; w;")
sub!("# The moments of the box's cell c", "# one cell of the box under the patch", raw"""
const BAND = 8      # cells of the box around a patch, inwards from its edge, that are renewed every step: further than one step carries anything (gradient, facet, its sampling point, cell)
# the ten moments of the cells the ring reads (list: their places in the first row)
@kernel function strip!(Z, @Const(f), @Const(list), nxc, Nc)
    u, j = @index(Global, NTuple)
    @inbounds begin; a = ten(f, Int(list[u]) + nxc*(j - 1), Nc); Base.Cartesian.@nexprs 10 m -> Z[u, j, m] = a[m]; end
end
@inline ten10(Z, u, j) = @inbounds Base.Cartesian.@ntuple 10 m -> Z[u, j, m]
@inline between(Zo, Zn, u, j, nyc, half) = (r = j < 1 ? j + nyc : j > nyc ? j - nyc : j; half ? (a = ten10(Zo, u, r); blend(a, ten10(Zn, u, r), eltype(a)(0.5))) : ten10(Zo, u, r))
# one cell of the ring: from the cell around it (gc: its place in the list) and four neighbours in the plane (gn, weights gw), two across the span. half: midway between the old moments Zo and the new Zn; else Zo, which then holds the new ones
@kernel function ringfill!(ff, uf, @Const(Zo), @Const(Zn), @Const(gc), @Const(gi), @Const(gn), @Const(gw), nyc, nxf, Nf, half::Bool, scale::T, keep::T) where T
    g, j = @index(Global, NTuple)
    @inbounds begin
        jc = (j + 1) ÷ 2; a0 = between(Zo, Zn, gc[g], jc, nyc, half); a = a0
        Base.Cartesian.@nexprs 4 m -> if gw[g, m] != zero(T); a = mix(a, between(Zo, Zn, gn[g, m], jc, nyc, half), a0, gw[g, m]); end
        w = isodd(j) ? -T(0.125) : T(0.125); a = mix(a, between(Zo, Zn, gc[g], jc + 1, nyc, half), between(Zo, Zn, gc[g], jc - 1, nyc, half), w)
        c = Int(gi[g]) + nxf*(j - 1); z = scale; o = populations(a[1], one(T) + a[1], a[2], a[3], a[4], (z*a[5], z*a[6], z*a[7], z*a[8], z*a[9], z*a[10]), keep)
        Base.Cartesian.@nexprs 19 q -> ff[c + Nf*(q - 1)] = o[q]
        uf[c] = a[2]; uf[c+Nf] = a[3]; uf[c+2Nf] = a[4]; uf[c+3Nf] = a[1]
    end
end
""")
one!("rw[1 + di + 2dk, g]", "rw[g, 1 + di + 2dk]")
one!("    rc = Int32[]; ri = Int32[]; rw = NTuple{4,Float64}[]; for k in k0+1:k2, i in i1:i2;", "    par = levels[end]; band = zeros(Bool, nxc, nzc); deep(i, k) = min(i - i1, i2 - i, k2 - k) >= BAND && !(par.parent > 0 && par.band[par.i0 + (i + 1) ÷ 2, par.k0 + (k + 1) ÷ 2]); for k in k0+1:k2, i in i1:i2; band[i, k] = !deep(i, k); end\n    rc = Int32[]; ri = Int32[]; rw = NTuple{4,Float64}[]; el = Int[]; for k in k0+1:k2, i in i1:i2;")
one!("push!(rw, v ./ sum(v)); end", "push!(rw, v ./ sum(v)); band[i, k] && push!(el, length(rc)); end\n    li = sort(unique([gc; [n[m] for (n, w) in zip(gn, gw) for m in 1:4 if T(w[m]) != 0]])); pl = Dict(c => Int32(u) for (u, c) in enumerate(li)); gu = [pl[c] for c in gc]; nu4 = [ntuple(m -> T(w[m]) != 0 ? pl[n[m]] : Int32(1), 4) for (n, w) in zip(gn, gw)]; Z() = KernelAbstractions.zeros(be, T, length(li), nyc, 10)")
one!("mat(v) = T[r[m] for m in 1:length(v[1]), r in v]; imat(v) = Int32[r[m] for m in 1:4, r in v]", "mat(v) = T[r[m] for r in v, m in 1:4]; imat(v) = Int32[r[m] for r in v, m in 1:4]")
one!("(up(gc), up(gi), up(imat(gn)), up(mat(gw)), length(gc)), (up(rc), up(ri), up(mat(rw)), length(rc)), nothing,", "(up(gu), up(gi), up(imat(nu4)), up(mat(gw)), length(gc), up(li), length(li), Z(), Z()), (up(rc), up(ri), up(mat(rw)), length(rc)), (up(rc[el]), up(ri[el]), up(mat(rw[el])), length(el)), band, nothing,")
one!("(ringfill!(be), undermean!(be))", "(ringfill!(be), undermean!(be), strip!(be))")
one!("nothing, nothing, nothing, (0., 0.), nothing, Array(s.flag))", "nothing, nothing, nothing, zeros(Bool, 0, 0), nothing, (0., 0.), nothing, Array(s.flag))")
one!("\"Fills the ring of patch l at the time t of the last step of the box around it (0: before it, 1: after it).\"", "\"Fills the ring of patch l at the time t of the last step of the box around it: 1 (after it, and after the means under the patch) or 0.5, between the moments kept from the last call with 1 and the new ones.\"")
one!("a.kernels[1](f.fa, f.ua, c.fb, c.fa, g[1], g[2], g[3], g[4], Int(c.p.nx), Int(c.p.ny), c.N, Int(f.p.nx), f.N, T(t), T(z), T(1 - of); ndrange=(g[5], Int(f.p.ny)))", "half = t == 0.5; half || t == 1 || error(\"the ring is filled at 0.5 or 1\")\n    a.kernels[3](half ? g[9] : g[8], c.fa, g[6], Int(c.p.nx), c.N; ndrange=(g[7], Int(c.p.ny))); a.kernels[1](f.fa, f.ua, g[8], g[9], g[1], g[2], g[3], g[4], Int(c.p.ny), Int(f.p.nx), f.N, half, T(z), T(1 - of); ndrange=(g[5], Int(f.p.ny)))")
one!("\"The means of the patch l into the cells under it.\"\nfunction under!(L, l)", "\"The means of the patch l into the cells under it; full = false: only into the band along its edge, all that the flow around it can feel within a step.\"\nfunction under!(L, l; full=true)")
one!("g = a.tout; z", "g = full ? a.tout : a.edge; g[4] == 0 && return; z")
one!("step!(L, l + 1); under!(L, l + 1); ring!(L, l + 1, 1)", "step!(L, l + 1); under!(L, l + 1; full=false); ring!(L, l + 1, 1)")
one!("steps!(L, n; before=nothing) = (for _ in 1:n; step!(L; before); end;", "\"n steps; at the end every cell under a patch holds the patch's mean again (between, only the band along its edge does).\"\nsteps!(L, n; before=nothing) = (for _ in 1:n; step!(L; before); end; for l in length(L):-1:2; under!(L, l); end;")
write("code_v15/patch.jl", s); println("written")
