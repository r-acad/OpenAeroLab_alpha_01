# Tests of the 24 Dec 2026 solver changes (edit_c24.jl), added to tools/tests/pbcav_steady_march.jl.   edit_c24_tests.jl <repo>
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
rep(joinpath(ARGS[1],"tools","tests","pbcav_steady_march.jl"),
"""@testset "laminar, and without the vortex" begin""" => """@testset "the mesh's own factor and the relative goal of the coupled solve" begin
    base = Dict("PB_DOMAIN" => "freeair", "PB_RE" => "3e6"); cfg(v) = P.freeair_config(P.read_knobs(merge(base, Dict("PB_CPL_AU" => v)))[1])
    au(v, n) = P.simplec_factor(cfg(v), (; nc=n))
    @test au("0.8", 175_104) == 0.8 && au("0.95", 700_416) == 0.95                               # a number is the number on every mesh
    @test au("mesh", 175_104) ≈ 0.97 && au("mesh", 43_776) ≈ 0.94 && au("mesh", 700_416) ≈ 0.985 && au("mesh", 1000) == 0.8 && au("mesh", 10^8) == 0.995
    for bad in ("0", "auto", "1.5"); @test_throws ArgumentError cfg(bad); end
    # the factor and the goal change the work, not the answer
    a = case(; drop=0, kw=Dict("PB_CPL_AU" => "0.95")); ra = steady(a); b = case(; drop=0, kw=Dict("PB_CPL_AU" => "mesh")); rb = steady(b)
    e = case(; drop=0, kw=Dict("PB_CPL_AU" => "0.95")); re = steady(e; opt=P.SteadyOptions(; cpl_eta=1e-2))
    println("Krylov iterations with the factor 0.95, the mesh's own (0.8 here), and 0.95 with the relative goal 1e-2: ", ra.steady.krylov, ", ", rb.steady.krylov, ", ", re.steady.krylov)
    @test ra.outcome === :STEADY && P.SteadyOptions().cpl_eta > 1e-10 && allunique((ra.steady.krylov, rb.steady.krylov, re.steady.krylov))
    for r in (rb, re); @test r.outcome === :STEADY && isapprox(ra.loads.CL, r.loads.CL; rtol=1e-6) && isapprox(ra.loads.CD, r.loads.CD; rtol=1e-5); end
end

@testset "a laminar nose" begin
    base = Dict("PB_DOMAIN" => "freeair", "PB_RE" => "3e6"); @test P.read_knobs(base)[1]["PB_SST_LAMINAR"] == (0.0, 0.0)
    for bad in ("0.1", "0.1,2", "a,b", "-0.1,0"); @test_throws ArgumentError P.read_knobs(merge(base, Dict("PB_SST_LAMINAR" => bad))); end
    a = case(; drop=0); @test a.w.turb.lam === nothing; ra = steady(a)                              # off unless asked for
    c = case(; drop=0, kw=Dict("PB_SST_LAMINAR" => "0.1,0.2")); z = findall(==(0.0), c.w.turb.lam); m = c.m; other = setdiff(1:m.nc, z)
    near(up) = [m.xc[i] for i in z if (m.yc[i] > 0) == up]
    @test !isempty(z) && 0.05 < maximum(near(true)) < 0.13 && 0.15 < maximum(near(false)) < 0.23 && maximum(abs.(m.yc[z])) < 0.09 && all(==(1.0), c.w.turb.lam[other])
    r = steady(c); mut = Array(P.lev(c.st.mut, 2))          # (no drag to compare: this mesh does not resolve the wall layer)
    @test ra.outcome === :STEADY && r.outcome === :STEADY && all(iszero, mut[z]) && count(>(0), mut[other]) > length(other) ÷ 2 && !isapprox(r.loads.CD, ra.loads.CD; rtol=1e-2)
    @test occursin("laminar_nose=0.1,0.2", P.freeair_config_line(c.cfg, c.fs, c.k)) && !occursin("laminar_nose", P.freeair_config_line(a.cfg, a.fs, a.k))
    # with a base strip: only cells of the C block
    b = blunt_case(; kw=Dict("PB_SST_LAMINAR" => "0.1,0.1")); z = findall(==(0.0), b.w.turb.lam); @test !isempty(z) && all(i -> b.m.cblk[i] == 0 && b.m.xc[i] < 0.13, z)
end

@testset "laminar, and without the vortex" begin""",
"""function blunt_case(; alpha=4.0, baffle="", drop=0)""" => """function blunt_case(; alpha=4.0, baffle="", drop=0, kw=Dict{String,String}())""",
"    isempty(baffle) || (kn[\"PB_BAFFLE\"] = baffle)\n" => "    isempty(baffle) || (kn[\"PB_BAFFLE\"] = baffle); merge!(kn, kw)\n")
