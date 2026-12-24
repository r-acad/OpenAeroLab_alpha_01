# The line solver :pcr_split (long lines cut into interleaved parts) against Thomas and against :pcr, on the CPU.
#   julia --project=solvers/pbcav_s1030/src/pbcav tools/tests/pbcav_line_split.jl
using Test, Random, KernelAbstractions
include(joinpath(@__DIR__, "..", "..", "solvers", "pbcav_s1030", "src", "pbcav", "PBCav.jl"))
const P = PBCav

"Lines of 1 to `len` cells (the first has `len`) through scattered cells, with the row margins of a momentum system; every other line is in the solved set."
function lines(len, nl)
    rng = MersenneTwister(len); n = rand(rng, 1:len, nl); n[1] = len; n[2] = 1; ptr = Int32.(cumsum([1; n])); N = Int(ptr[end]) - 1
    ta = -rand(rng, N); tc = -rand(rng, N); ta[ptr[1:nl]] .= 0; tc[ptr[2:nl+1] .- 1] .= 0; td = -1.05 .* (ta .+ tc) .+ 0.01; den = similar(td); cp = similar(td)
    for l in 1:nl; c = 0.0; for q in ptr[l]:ptr[l+1]-1; den[q] = td[q] - ta[q]*c; c = tc[q]/den[q]; cp[q] = c; end; end
    fam = P.LineFamily(:test, nl, len, ptr, Int32.(randperm(rng, N)), Int32[], Int32[], [Int32.(1:2:nl)], ta, td, tc, den, cp)
    (; fam, r=randn(rng, N), x0=randn(rng, N))
end
solve(c, solver, mode; fam=c.fam, fam64=nothing, T=Float64) = (x = T.(c.x0); z = zero(x); P.line_solve_set!(x, z, T.(c.r), fam.colours[1], fam, Int32(mode); solver, fam64); (x, z))

@testset "lines cut into parts" begin
    @test P.pcr_split_shape(512) == (512, 256, 2, 9, 0) && P.pcr_split_shape(513) == (512, 256, 2, 9, 1) && P.pcr_split_shape(1024)[[1, 5]] == [512, 1] |> Tuple
    @test P.pcr_split_shape(1536)[1] == 512 && P.pcr_split_shape(1536)[5] == 2 && P.pcr_split_shape(4096)[1] == 1024 && P.pcr_split_shape(4097) === nothing
    @testset "$len cells" for len in (5, 300, 513, 1000, 1025, 1536, 2047, 3001, 4096)
        c = lines(len, 12)
        for mode in 0:2
            a = solve(c, :thomas, mode); b = solve(c, :pcr_split, mode); k = mode == 2 ? 2 : 1
            @test maximum(abs, a[k] - b[k]) <= 1e-11*maximum(abs, a[k])
            @test all(q -> !(c.fam.cell[q] in 1:length(c.r)) || b[1][c.fam.cell[q]] === c.x0[c.fam.cell[q]], c.fam.ptr[2]:c.fam.ptr[3]-1)     # a line outside the set
            len <= 512 && @test b[k] == solve(c, :pcr, mode)[k]                                                                             # the same launch
        end
        f = P.LineFamily(:test, c.fam.nlines, len, c.fam.ptr, c.fam.cell, Int32[], Int32[], c.fam.colours, map(v -> Float32.(v), (c.fam.ta, c.fam.td, c.fam.tc, c.fam.den, c.fam.cp))...)
        x = solve(c, :pcr_split, 1; fam=f, fam64=c.fam, T=Float32)[1]; y = solve(c, :thomas, 1)[1]
        @test eltype(x) === Float32 && maximum(abs, x - y) <= 1e-5*maximum(abs, y)
    end
    c = lines(5000, 4); @test solve(c, :pcr_split, 1)[1] == solve(c, :thomas, 1)[1]                                                          # above four parts: Thomas
    @test P.W7_SPEED_VALUES.line_solver == P.LINE_SOLVERS && :pcr_split in P.LINE_SOLVERS; @test_throws Exception P.read_knobs(Dict("PB_LINE_SOLVER" => "other"))
    @test P.read_knobs(Dict("PB_LINE_SOLVER" => "pcr_split"))[1]["PB_LINE_SOLVER"] === :pcr_split && P.read_knobs(Dict{String,String}())[1]["PB_LINE_SOLVER"] === :thomas
end
