# The cases in Validation/: each is complete, its result table follows from its data files, and the checker finds what it must find.
using Test
const VALIDATION = normpath(joinpath(@__DIR__, "..", "..", "Validation", "tools"))
include(joinpath(VALIDATION, "test_validation.jl"))
include(joinpath(VALIDATION, "validation.jl"))
@testset "validation cases" begin
    for f in Validation.folders(); w = Validation.faults(f); isempty(w) || println(f, ":\n  ", join(w, "\n  ")); @test isempty(w); end
    @test occursin(Validation.index(Validation.folders()), replace(read(joinpath(Validation.ROOT, "README.md"), String), "\r\n" => "\n"))
end
