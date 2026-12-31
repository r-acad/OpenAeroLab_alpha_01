# The turbulence box: its own checks, each a program of its own, and a very small run over the hump on the processor.
using Test
const ROOT = normpath(joinpath(@__DIR__, "..", "..")); const BOX = joinpath(ROOT, "solvers", "turbulence_box"); const WORK = mktempdir()
function program(name, file, args...; threads=1, env...)
    log = joinpath(WORK, name * ".log"); cmd = setenv(`$(Base.julia_cmd()[1]) --startup-file=no --threads=$threads --project=$(Base.active_project()) $(joinpath(BOX, file)) $args`; dir=WORK)
    ok = success(run(pipeline(ignorestatus(addenv(cmd, "CUDA_VISIBLE_DEVICES" => "-1", (string(k) => v for (k, v) in env)...)); stdout=log, stderr=log))); text = read(log, String); println(join(filter(contains(r"^(P\d|pass|FAIL|ended|try)"), split(text, '\n')), "\n")); flush(stdout); ok, text
end
met(t) = t[1] && occursin("MET", t[2]) && !occursin("MISSED", t[2]); passed(t) = t[1] && occursin("all pass", t[2])
@testset "turbulence box" begin
    a = Threads.@spawn program("vortex", "checks/test_patch.jl", "vortex"; threads=3)
    @test passed(program("collision", "checks/test_box.jl", "collision"; BOX_ISO="0"))      # the same collision as the lattice solver of the app
    @test passed(program("laminar", "checks/test_box.jl", "laminar"))
    @test met(fetch(a)); @test met(program("uniform", "checks/test_patch.jl", "uniform")); @test met(program("shear", "checks/test_patch.jl", "shear"))
    ok, text = program("hump", "hump.jl", "try", "device=cpu", "m=40", "units=2", "block=1", "every=5"; threads=4); @test ok && occursin("ended", text) && !occursin("blew up", text) && isfile(joinpath(WORK, "results", "runs", "try.bin"))
end
