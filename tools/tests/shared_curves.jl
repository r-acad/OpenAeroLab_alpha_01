# The one description of a section's curve, shared by the solvers and the design tools: its own checks (solvers/shared/curves/spline_core_test.jl).
using Test
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
@testset "curves of a section" begin
    text = read(ignorestatus(`$(Base.julia_cmd()[1]) --startup-file=no --project=$(Base.active_project()) $(joinpath(ROOT, "solvers", "shared", "curves", "spline_core_test.jl"))`), String); print(text)
    for l in split(text, '\n'); (startswith(l, "PASS ") || startswith(l, "FAIL ")) && @test startswith(l, "PASS "); end; @test occursin("ALL PASS", text)
end
