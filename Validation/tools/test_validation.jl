# test_validation.jl : the checker finds what it must find. Works on copies in a temporary folder.   julia --startup-file=no Validation/tools/test_validation.jl
using Test
const HERE = @__DIR__; const TOP = normpath(joinpath(HERE, ".."))
fresh(f) = mktempdir() do d
    t = joinpath(d, "Validation"); mkpath(joinpath(t, "tools")); for f in ("validation.jl", "error_bands.jl"); cp(joinpath(HERE, f), joinpath(t, "tools", f)); end; cp(joinpath(TOP, "README.md"), joinpath(t, "README.md"))
    c = joinpath(t, "low_speed", "nlf0416_re4m"); mkpath(dirname(c)); cp(joinpath(TOP, "low_speed", "nlf0416_re4m"), c)
    for m in eachmatch(r"\]\((\.\./[^)#]+README\.md)", read(joinpath(c, "README.md"), String)); p = normpath(joinpath(c, m[1])); isfile(p) || (mkpath(dirname(p)); write(p, "")); end      # the pages it links to
    m = Module(); Base.include(m, joinpath(t, "tools", "validation.jl")); V = Base.invokelatest(getglobal, m, :Validation); Base.invokelatest(f, V, c)
end
change(p, a, b) = (s = read(p, String); occursin(a, s) || error("nothing to change: ", a); write(p, replace(s, a => b; count=1)))
const CASE = joinpath("low_speed", "nlf0416_re4m")
"The error bands with the data they rest on, and an empty app beside them."
bands(f) = mktempdir() do d
    t = joinpath(d, "Validation"); mkpath(joinpath(t, "tools")); mkpath(joinpath(d, "apps", "airfoil_web", "static", "scripts"))
    for n in ("tools/validation.jl", "tools/error_bands.jl", "error_bands.toml", "ERROR_BANDS.md", "README.md"); cp(joinpath(TOP, n), joinpath(t, n)); end
    for p in unique(m[1] for m in eachmatch(r"page = \"([^\"]+)\"", read(joinpath(TOP, "error_bands.toml"), String))), (a, _, files) in walkdir(joinpath(TOP, p)), n in files
        endswith(n, ".csv") || n == "case.toml" || continue; q = joinpath(t, relpath(joinpath(a, n), TOP)); mkpath(dirname(q)); cp(joinpath(a, n), q)
    end
    m = Module(); Base.include(m, joinpath(t, "tools", "validation.jl")); V = Base.invokelatest(getglobal, m, :Validation); Base.invokelatest(f, V, t, joinpath(d, "apps", "airfoil_web", "static", "scripts", "error_bands.js"))
end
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
@testset "error bands" begin
    bands() do V, t, app
        @test V.student(4, 0.9) ≈ 1.5332 atol=1e-3; @test V.student(1, 0.9) ≈ 3.0777 atol=1e-3          # the printed tables of Student's t
        @test V.new_range([1., 2, 3, 4]) === nothing && all(isapprox.(V.new_range([1., 2, 3, 4, 5]), 3 .+ (-1, 1) .* (1.5332*sqrt(2.5)*sqrt(1.2)); atol=2e-3))
        @test any(occursin("error_bands.js", x) for x in V.bands_faults())                                 # not written yet
        V.write_bands(); @test isempty(V.bands_faults()) && V.lf(joinpath(t, "ERROR_BANDS.md")) == V.lf(joinpath(TOP, "ERROR_BANDS.md")) && V.lf(app) == V.lf(joinpath(TOP, "..", "apps", "airfoil_web", "static", "scripts", "error_bands.js"))
        B = V.bands(); h, a = V.held_by_others(B); @test 0.65 <= h/a <= 0.95; b = B[findfirst(x -> x.id == "lowspeed_largest_predicted", B)]; @test length(b.units) >= 6 && b.low <= b.mean <= b.high
        list = read(joinpath(t, "error_bands.toml"), String); broken(new, word) = (write(joinpath(t, "error_bands.toml"), new); w = V.bands_faults(); write(joinpath(t, "error_bands.toml"), list); any(occursin(word, x) for x in w))
        lines = split(list, "\n"); k = findfirst(l -> occursin("{page = \"low_speed/s814_re1_5m\"", l) && occursin("argest lift", l), lines)
        @test broken(join(lines[setdiff(1:end, k)], "\n"), "ERROR_BANDS.md is not") && broken(join(lines[setdiff(1:end, k)], "\n"), "error_bands.js is not")      # an entry taken away
        @test broken(replace(list, "section = \"S814\"" => "section = \"S805\""), "is not what the data give") && broken(replace(list, "low_speed/s814_re1_5m\", result = \"" => "low_speed/s814_re1_5m\", result = \"No such "; count=1), "0 comparisons with the name")
        m = joinpath(t, "panel_method", "largest_lift_ten_more_sections", "reference", "measured.csv"); x = split(read(m, String), "\n"); i = findfirst(l -> occursin("NACA 0006", l), x); head = split(x[findfirst(l -> occursin("largest_lift", l), x)], ",")
        c = split(x[i], ","); j = findfirst(==("largest_lift"), strip.(head)); c[j] = string(1.1*parse(Float64, c[j])); x[i] = join(c, ","); write(m, join(x, "\n"))                                 # one measured value 10 % higher
        @test any(occursin("ERROR_BANDS.md is not", y) for y in V.bands_faults()) && any(occursin("error_bands.js is not", y) for y in V.bands_faults())
    end
end
