# The option :pcr_split of the line solver, put into the installed solver.   edit_split.jl <repo>
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const D=joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav");kern=replace(read(joinpath(@__DIR__,"split_kernel.jl"),String),"\r\n"=>"\n")
shape="""
\"\"\"The launch shape of :pcr_split for a longest line of `maxlen` cells: (NM, W, NPT, LG, K), the lines cut into 2^K parts of at most NM cells, or
nothing above 4 PCR_NMAX (Thomas). K = 0 is `_k_line_pcr!` itself. Parts of 512 cells were the fastest or as fast as any on lines of 700 to 2,048
cells (RTX 3080, 23 Dec 2026: 96 lines of 1,536 cells 0.19 ms, Thomas 1.96 ms).\"\"\"
function pcr_split_shape(maxlen::Integer)
    K = maxlen <= 512 ? 0 : maxlen <= 1024 ? 1 : 2
    q = pcr_shape(cld(maxlen, 1 << K))
    q === nothing ? nothing : (q..., K)
end
"The launch shape of a parallel line solver, or nothing: the family takes Thomas."
_pcr_any_shape(solver::Symbol, maxlen) = solver === :pcr_split ? pcr_split_shape(maxlen) : pcr_shape(maxlen)
"""
rep(joinpath(D,"linsolve_lines.jl"),
"\"The line solvers (`line_solver` of PBConfig): :thomas (the default, one work item per line) or :pcr.\"\nconst LINE_SOLVERS = (:thomas, :pcr)"=>
"\"\"\"The line solvers (`line_solver` of PBConfig): :thomas (the default, one work item per line), :pcr, or :pcr_split (23 Dec 2026: :pcr with lines of\nmore than 512 cells cut into 2 or 4 interleaved parts, up to 4 PCR_NMAX cells; under :pcr a line above PCR_NMAX takes Thomas).\"\"\"\nconst LINE_SOLVERS = (:thomas, :pcr, :pcr_split)",
"\"\"\"The PCR launch shape (Float64) of a family whose longest line"=>kern*"\n\"\"\"The PCR launch shape (Float64) of a family whose longest line",
"\"\"\"\n    pcr_family(fam, fam64) -> LineFamily or nothing\n"=>shape*"\n\"\"\"\n    pcr_family(fam, fam64, solver=:pcr) -> LineFamily or nothing\n",
"or nothing (Float32 Thomas) without fam64 or above PCR_NMAX.\n"=>"or nothing (Thomas) without fam64 or above the solver's longest line.\n",
"function pcr_family(fam::LineFamily, fam64)\n"=>"function pcr_family(fam::LineFamily, fam64, solver::Symbol=:pcr)\n",
"    pcr_shape(pf.maxlen) === nothing ? nothing : pf\n"=>"    _pcr_any_shape(solver, pf.maxlen) === nothing ? nothing : pf\n",
"with `solver` (:thomas or :pcr): z = T^-1 r,"=>"with `solver` (LINE_SOLVERS): z = T^-1 r,",
"(`pcr_family`; without one, or above PCR_NMAX, Thomas).\"\"\""=>"(`pcr_family`; without one, or above PCR_NMAX -- 4 PCR_NMAX for :pcr_split -- Thomas).\"\"\"",
"    pf = solver === :pcr ? pcr_family(fam, fam64) : nothing\n"=>"    pf = solver === :thomas ? nothing : pcr_family(fam, fam64, solver)\n",
"    else\n        NM, W, NPT, LG = pcr_shape(pf.maxlen)\n"=>"    elseif solver === :pcr_split && pf.maxlen > 512\n        NM, W, NPT, LG, K = pcr_split_shape(pf.maxlen)\n        _launch_wg!(_k_line_pcr_split!, backend, (nl << K)*W, W, x, z, r, set, pf.ptr, pf.cell, pf.ta, pf.td, pf.tc, mode,\n                    Val(NM), Val(NPT), Val(LG), Val(K))\n    else\n        NM, W, NPT, LG = pcr_shape(pf.maxlen)\n")
rep(joinpath(D,"linsolve_mg.jl"),"    fam64 = (!shared && solver === :pcr) ?\n"=>"    fam64 = (!shared && solver !== :thomas) ?\n",
"        if solver === :pcr                 # the PCR's"=>"        if solver !== :thomas              # the PCR's",
"solver = :thomas or\n:pcr; with"=>"solver = :thomas,\n:pcr or :pcr_split; with")
rep(joinpath(D,"pimple.jl"),"line_solver=(:thomas, :pcr), prec_precision"=>"line_solver=LINE_SOLVERS, prec_precision",
"#                   sweeps and the k-omega solves (changes the line solves' rounding)\n"=>"#                   sweeps and the k-omega solves (changes the line solves' rounding); or :pcr_split, the same with lines of more\n#                   than 512 cells cut into interleaved parts (linsolve_lines.jl)\n")
rep(joinpath(D,"knobs.jl"),"_parse_choice((\"thomas\", \"pcr\"); name=\"PB_LINE_SOLVER\")"=>"_parse_choice((\"thomas\", \"pcr\", \"pcr_split\"); name=\"PB_LINE_SOLVER\")",
"k-omega): thomas (the default) or pcr (workgroup PCR)\""=>"k-omega): thomas (the default), pcr (workgroup PCR) or pcr_split (long lines in parts)\"")
rep(joinpath(D,"src","gpu_precompile_workload.jl"),
"\"The parallel line solver is compiled for each power of two of the longest line: all of them, on one line of eight cells.\""=>"\"The parallel line solver is compiled for each power of two of the longest line, and for each cut of longer lines: all of them, on one line of eight cells.\"",
"    d(x) = PBCav._dev(be, x); n = 8; v(a) = d(fill(a, n)); NM = 32\n"=>"    d(x) = PBCav._dev(be, x); n = 8; v(a) = d(fill(a, n)); NM = 32; line = (d(Int32[1]), d(Int32[1, n + 1]), d(Int32.(1:n)), v(0.0), v(1.0), v(0.0), Int32(0))\n",
"be, q[2], q[2], v(0.0), v(0.0), v(1.0), d(Int32[1]), d(Int32[1, n + 1]), d(Int32.(1:n)), v(0.0), v(1.0), v(0.0), Int32(0),\n                          Val(q[1]), Val(q[3]), Val(q[4])); NM *= 2\n    end\n"=>"be, q[2], q[2], v(0.0), v(0.0), v(1.0), line..., Val(q[1]), Val(q[3]), Val(q[4])); NM *= 2\n    end\n    for len in (1024, 2048, 4096)\n        q = PBCav.pcr_split_shape(len); PBCav._launch_wg!(PBCav._k_line_pcr_split!, be, q[2] << q[5], q[2], v(0.0), v(0.0), v(1.0), line..., Val(q[1]), Val(q[3]), Val(q[4]), Val(q[5]))\n    end\n")
