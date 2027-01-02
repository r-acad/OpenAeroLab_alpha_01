# t2.jl <folder>: rule T2 after 1 and 20 steps: the reviewer's case top_up.jl (even stream straight up through the tops of two nested patches), inner top at the highest place allowed and one layer higher.
using Printf
const DIR = ARGS[1]; include(joinpath(DIR, "hbox.jl")); using .HBox; include(joinpath(DIR, "patch.jl")); using .Patches; const PT = Patches
vel(s, d) = reshape(Array(s.ua), Int(s.p.nx), Int(s.p.ny), Int(s.p.nz), 4)[:, :, :, d]
const W0 = .02; f(x, z) = (0., 0., W0, 0.); kw = (friction=(false, false), sgs=:none, mix=0.); base() = HBox.setup(; nx=40, ny=4, nz=40, zl=fill(2., 41), zu=fill(38., 41), nu=.01, u2=f, T=Float64, kw...)
for gap in (0, -1); L = PT.first_level(base()); PT.add!(L, 6, 34, 20, x -> 2.; u2=f, kw...); lid1 = Int(L[2].s.p.nz) - 2
    try; PT.add!(L, 20, 50, lid1 - 2 - gap, x -> L[2].s.zl[1]; u2=f, kw...); catch e; println("gap $gap refused: ", sprint(showerror, e)); continue; end
    PT.start!(L); for (more, n) in ((1, 1), (19, 20)); PT.steps!(L, more); e = [(s = L[l].s; w = vel(s, 3); m = Int(s.p.nx) ÷ 2; n3 = Int(s.p.nz); maximum(abs, w[m-3:m+3, :, n3-7:n3-2] ./ W0 .- 1)) for l in 2:3]; @printf("gap %d, step %d: speed in the top six layers off by %.1e (outer patch), %.1e (inner patch) of the stream\n", gap, n, e...); end; end
