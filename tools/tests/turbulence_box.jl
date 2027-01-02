# The turbulence box: its own checks, each a program of its own, and a very small run over the hump on the processor.
using Test
const ROOT = normpath(joinpath(@__DIR__, "..", "..")); const BOX = joinpath(ROOT, "solvers", "turbulence_box"); const WORK = mktempdir()
function program(name, file, args...; threads=1, env...)
    log = joinpath(WORK, name * ".log"); cmd = setenv(`$(Base.julia_cmd()[1]) --startup-file=no --threads=$threads --project=$(Base.active_project()) $(joinpath(BOX, file)) $args`; dir=WORK)
    ok = success(run(pipeline(ignorestatus(addenv(cmd, "CUDA_VISIBLE_DEVICES" => "-1", (string(k) => v for (k, v) in env)...)); stdout=log, stderr=log))); text = read(log, String); println(join(filter(contains(r"^(P\d|pass|FAIL|ended|try)"), split(text, '\n')), "\n")); flush(stdout); ok, text
end
met(t) = t[1] && occursin("MET", t[2]) && !occursin("MISSED", t[2]); passed(t) = t[1] && occursin("all pass", t[2])
"Mean Cp in the first column under a patch minus the last before it, in the last block of a run, at heights z (chords over the floor)."
function front(file, x, heights)
    open(file) do io; nx, nz, nb, _ = read!(io, zeros(Int64, 4)); M, U, x0, _, _, base = read!(io, zeros(6)); read!(io, zeros(2nx + 2)); read!(io, zeros(Float32, 4nx*nz)); B = read!(io, zeros(Float32, nx, nz, 8, nb))
        i = round(Int, (x - x0)*M); [(k = round(Int, z*M + base + .5); 2/3*(B[i+1, k, 4, nb] - B[i, k, 4, nb])/U^2) for z in heights]; end
end
"The friction coefficient printed at x/c 0.4, in the last line of a run."
printed(text) = (m = collect(eachmatch(r"friction x 1000 at 0\.4: (-?[\d.]+);", text)); isempty(m) ? NaN : parse(Float64, m[end][1]))
module Words; include(joinpath(Main.BOX, "inputs.jl")); end
module Wall; include(joinpath(Main.BOX, "finest.jl")); end
"The message with which a list of key=value words is refused; empty when it is taken."
refusal(words...) = try; Words.inputs!(Dict("geo" => "hump", "law" => "0", "every" => "20", "m" => "300", "plane" => ""), words; words=Dict("geo" => ("hump", "plate")), switches=("law",), whole=("every",), texts=("plane",), positive=("m", "every")); ""; catch err; err.msg; end
@testset "turbulence box" begin
    @testset "words that are not understood are refused by name" begin
        @test refusal("geo=plate", "law=1", "every=5", "m=40.5", "plane=0.1,0.2") == ""
        for (w, says) in ("geo=humb" => "geo=humb", "law=true" => "law=true", "every=2.5" => "every=2.5", "m=forty" => "m=forty", "m=NaN" => "m=NaN", "m=-40" => "m=-40", "every=0" => "every=0", "unit=1" => "unit", "span" => "span"); @test occursin(says, refusal(w)); end
        @test_throws ErrorException Words.triple("0.35:1.25", "fine"); @test_throws ErrorException Words.triple("1.25:0.35:0.2", "fine"); @test Words.triple("0.35:1.25:0.2", "fine") == [.35, 1.25, .2]
        @test Words.numbers("0.1,0.2", "plane") == [.1, .2] && isempty(Words.numbers("", "plane")); @test_throws "plane=abc" Words.numbers("abc", "plane")
        @test_throws ErrorException Words.runname(["m=40"]); @test Words.runname(["try", "m=40"]) == "try"
    end
    @testset "friction is read from the finest cells at each place" begin
        # box 0 to 1 with 10 cells a chord, a patch from 0.2 to 0.8 with 20, one in it from 0.3 to 0.6 with 40; the value is the number of the level
        x, v, m = Wall.finest([(0., 10, fill(1., 10)), (.2, 20, fill(2., 12)), (.3, 40, fill(3., 12))]); at(a) = v[argmin(abs.(x .- a))]
        @test issorted(x) && allunique(x) && at(.05) == at(.95) == 1 && at(.325) == 2 && at(.45) == 3 && at(.675) == 2 && m[argmin(abs.(x .- .45))] == 40
        @test all(==(1), Wall.smoothed(x, ones(length(x)), m, .05)) && Wall.smoothed([.5, 1.5, 2.5], [1., 2., 6.], [1, 1, 1], 1.)[2] ≈ 3
    end
    a = Threads.@spawn program("vortex", "checks/test_patch.jl", "vortex"; threads=3)
    @test passed(program("collision", "checks/test_box.jl", "collision"; BOX_ISO="0"))      # the same collision as the lattice solver of the app
    @test passed(program("laminar", "checks/test_box.jl", "laminar"))
    @test met(fetch(a)); @test met(program("uniform", "checks/test_patch.jl", "uniform")); @test met(program("shear", "checks/test_patch.jl", "shear"))
    # walls, patch tops, driving force, friction, made-up eddies, inflow, streams across the grid, friction out of balance, stored means, that friction acting on the stream, the slope across the span at a patch's edge, the mixing near the wall: fourteen checks, each with a line of its own
    w = program("wall", "checks/test_wall.jl"); @test met(w); @test [parse(Int, l[1]) for l in eachmatch(r"^P(\d+)"m, w[2])] == [8; 8:21]      # P8 in the box and in a patch
    ok, text = program("words", "hump.jl", "no", "m=40", "units=3"); @test !ok && occursin("units=3", text) && !isdir(joinpath(WORK, "results"))      # refused before anything is computed
    ok, text = program("fast", "hump.jl", "fast", "device=cpu", "m=40", "units=0.5", "block=0.5", "every=5", "U=0.45"); @test !ok && occursin("BLEW UP", text) && occursin("ended, blew up", text)      # a run that fails says so, also to the program that called it
    # the hump with a steep drop and a patch of finer cells from x 0.35 to 1.25: the pressure must pass the patch's front without a jump (0.126 in Cp here with sigma=1, where nothing damps the stress that changes sign from cell to cell)
    ok, text = program("hump", "hump.jl", "try", "device=cpu", "geo=drop", "m=100", "x0=-0.2", "x1=1.5", "span=0.06", "units=1.5", "block=0.75", "every=5", "fine=0.35:1.25:0.2"; threads=4)
    @test ok && occursin("ended", text) && !occursin("blew up", text); jump = front(joinpath(WORK, "results", "runs", "try.bin"), .35, (.135, .16, .185)); println("P6 jump of Cp at the patch's front: ", round.(jump; digits=4)); @test maximum(abs, jump) < .04
    println("friction x 1000 at 0.4: ", printed(text)); @test 5 < printed(text) < 8.5      # 6.8 here; 12.3 with the friction doubled, -6.3 with it reversed
end
