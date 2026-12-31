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
@testset "turbulence box" begin
    a = Threads.@spawn program("vortex", "checks/test_patch.jl", "vortex"; threads=3)
    @test passed(program("collision", "checks/test_box.jl", "collision"; BOX_ISO="0"))      # the same collision as the lattice solver of the app
    @test passed(program("laminar", "checks/test_box.jl", "laminar"))
    @test met(fetch(a)); @test met(program("uniform", "checks/test_patch.jl", "uniform")); @test met(program("shear", "checks/test_patch.jl", "shear"))
    # the hump with a steep drop and a patch of finer cells from x 0.35 to 1.25: the pressure must pass the patch's front without a jump (0.126 in Cp here with sigma=1, where nothing damps the stress that changes sign from cell to cell)
    ok, text = program("hump", "hump.jl", "try", "device=cpu", "geo=drop", "m=100", "x0=-0.2", "x1=1.5", "span=0.06", "units=1.5", "block=0.75", "every=5", "slim=0.02", "soft=1", "fine=0.35:1.25:0.2"; threads=4)
    @test ok && occursin("ended", text) && !occursin("blew up", text); jump = front(joinpath(WORK, "results", "runs", "try.bin"), .35, (.135, .16, .185)); println("P6 jump of Cp at the patch's front: ", round.(jump; digits=4)); @test maximum(abs, jump) < .04
end
