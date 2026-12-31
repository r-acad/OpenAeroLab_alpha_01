# Stability of a steady low-speed flow: on a mesh of 960 cells the modes found near three shifts against all modes worked out directly (solvers/low_speed_stability/small_check.jl).
using Test
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
@testset "modes near a shift against all modes" begin
    text = read(ignorestatus(`$(Base.julia_cmd()[1]) --startup-file=no --threads=$(Threads.nthreads()) --project=$(Base.active_project()) $(joinpath(ROOT, "solvers", "low_speed_stability", "small_check.jl")) $ROOT`), String); print(text)
    found = [(parse(Float64, m[1]), parse(Float64, m[2])) for m in eachmatch(r"nearest of all ([-\d.e+]+)\s+remainder ([-\d.e+]+)", text)]; @test length(found) == 15
    good = [f for f in found if f[2] < 1e-6]; @test length(good) >= 7 && all(f -> f[1] < 1e-5, good)       # a mode with a small remainder is one of the true ones
end
