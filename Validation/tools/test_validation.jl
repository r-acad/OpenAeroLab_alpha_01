# test_validation.jl : the checker finds what it must find. Works on copies in a temporary folder.   julia --startup-file=no Validation/tools/test_validation.jl
using Test
const HERE = @__DIR__; const TOP = normpath(joinpath(HERE, ".."))
fresh(f) = mktempdir() do d
    t = joinpath(d, "Validation"); mkpath(joinpath(t, "tools")); cp(joinpath(HERE, "validation.jl"), joinpath(t, "tools", "validation.jl")); cp(joinpath(TOP, "README.md"), joinpath(t, "README.md"))
    c = joinpath(t, "low_speed", "nlf0416_re4m"); mkpath(dirname(c)); cp(joinpath(TOP, "low_speed", "nlf0416_re4m"), c)
    for m in eachmatch(r"\]\((\.\./[^)#]+README\.md)", read(joinpath(c, "README.md"), String)); p = normpath(joinpath(c, m[1])); isfile(p) || (mkpath(dirname(p)); write(p, "")); end      # the pages it links to
    m = Module(); Base.include(m, joinpath(t, "tools", "validation.jl")); V = Base.invokelatest(getglobal, m, :Validation); Base.invokelatest(f, V, c)
end
change(p, a, b) = (s = read(p, String); occursin(a, s) || error("nothing to change: ", a); write(p, replace(s, a => b; count=1)))
const CASE = joinpath("low_speed", "nlf0416_re4m")
@testset "validation tool" begin
    fresh() do V, c
        @test isempty(V.faults(CASE))
        @test V.between([0., 1., 2.], [0., 10., 40.], 1.5) == 25 && isnan(V.between([0., 1.], [0., 1.], 1.1)) && V.between([2., 0., 1.], [40., 0., 10.], 0.5) == 5
        r = Dict("name"=>"q", "reference_value"=>2.0, "ours_value"=>2.1, "from"=>"x", "measure"=>"percent", "allowed"=>5.0)
        @test V.value(c, r) ≈ 5 && V.agrees(c, r) && !V.agrees(c, merge(r, Dict("ours_value"=>2.11))) && V.value(c, merge(r, Dict("measure"=>"difference", "ours_value"=>1.5))) ≈ -0.5
        write(joinpath(c, "results", "a.csv"), "# remark\nalpha,side,y\n0,up,1\n1,up,2\n2,up,4\n1,low,-7\n"); write(joinpath(c, "reference", "b.csv"), "alpha,y\n0,1\n2,5\n")
        q = Dict("name"=>"t", "ours"=>"results/a.csv", "reference"=>"reference/b.csv", "y"=>"y", "ours_where"=>Dict("side"=>"up"), "measure"=>"max_abs")
        @test V.value(c, q) ≈ -1 && V.value(c, merge(q, Dict("measure"=>"mean_abs"))) ≈ 2/3 && V.value(c, merge(q, Dict("measure"=>"max_abs_percent"))) ≈ -100/3 && V.value(c, merge(q, Dict("range"=>[0, 0.5]))) == 0
        @test V.value(c, merge(q, Dict("at"=>"reference"))) ≈ -1 && V.value(c, merge(q, Dict("reference_scale"=>2.0, "ours_scale"=>2.0))) ≈ -2
        write(joinpath(c, "results", "n.csv"), "alpha,y\n0,1\n1,\n2,4\n3,5\n9,6\n"); n = merge(q, Dict("ours"=>"results/n.csv", "measure"=>"mean_abs")); delete!(n, "ours_where")          # a row without a value, and a wide gap
        @test V.points(c, n) == [(0, 1, 1), (2, 5, 4)] && length(V.points(c, n; all=true)) == 5 && occursin("(mean of 2 of 5 points)", V.result_table(c, Dict("result"=>[n])))
        write(joinpath(c, "reference", "w.csv"), "alpha,y\n0,1\n0.5,1\n2,4\n5,1\n9,6\n"); w = merge(n, Dict("at"=>"reference", "reference"=>"reference/w.csv"))
        @test [p[1] for p in V.points(c, w)] == [0, 2, 9] && [p[1] for p in V.points(c, merge(w, Dict("gap"=>10)))] == [0, 2, 5, 9]
        @test_throws ErrorException V.value(c, merge(q, Dict("range"=>[5, 6]))); @test_throws ErrorException V.value(c, merge(q, Dict("y"=>"z"))); @test_throws ErrorException V.value(c, merge(q, Dict("measure"=>"percent")))
    end
    broken(what, word) = fresh() do V, c; what(c); w = V.faults(CASE); @test any(x -> occursin(word, x), w); end
    broken(c -> change(joinpath(c, "results", "loads.csv"), "0.475183", "0.575183"), "result table")                 # a number changed without a new report
    broken(c -> change(joinpath(c, "case.toml"), "verdict = \"AGREES\"", "verdict = \"PARTLY\""), "the numbers say AGREES")
    broken(c -> change(joinpath(c, "case.toml"), "allowed = 5.0", "allowed = 1.0"), "the numbers say PARTLY")
    broken(c -> change(joinpath(c, "case.toml"), "tuned = ", "tuning = "), "no field tuned")
    broken(c -> rm(joinpath(c, "reference", "SOURCES.md")), "SOURCES.md")
    broken(c -> rm(joinpath(c, "results", "polar.png")), "missing file")
    broken(c -> rm(joinpath(c, "setup"); recursive=true), "nothing in setup")
    broken(c -> open(io -> println(io, "see C:/", "somewhere"), joinpath(c, "setup", "note.txt"), "a"), "private path")
    fresh() do V, c; p = mkpath(joinpath(c, "reference", "papers")); write(joinpath(p, "a.txt"), "see C:/", "somewhere"); @test isempty(V.faults(CASE)); end      # reports of others stay on the computer
    broken(c -> change(joinpath(c, "case.toml"), "from = \"results/mesh_check.csv\"", ""), "needs `from`")
    broken(c -> write(joinpath(c, "results", "loads.csv"), "alpha,cl,cd\n0,1\n"), "has 2 entries")
end
