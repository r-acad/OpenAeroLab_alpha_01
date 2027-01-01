# The number that carries its derivatives in one vector of the processor (solvers/shared/linear/vector_dual.jl): each operation that the solvers' equations use, against a one-derivative number and against differences.
using Test
include(joinpath(@__DIR__, "..", "..", "solvers", "shared", "linear", "vector_dual.jl"))
seed(v, k) = Dv(v, ntuple(m -> m == k ? 1.0 : 0.0, Val(6)))
const ONE = ["sqrt" => sqrt, "exp" => exp, "log" => log, "log1p" => log1p, "tanh" => tanh, "abs" => abs, "minus" => -, "square" => (x -> x^2), "cube below" => (x -> x^(-3)), "power 1.5" => (x -> x^1.5), "2 to the" => (x -> 2^x),
    "plain numbers" => (x -> (3 - 2x) * 0.5f0 + Int32(3) * x / 7 - (x - 1.0) + (1 + x)), "over it" => (x -> 1 / x), "clamp" => (x -> clamp(x, 0.9, 5.0)), "largest" => (x -> max(x, 1.0f0) + min(x, 2))]
const TWO = ["sum" => +, "difference" => -, "product" => *, "quotient" => /, "hypot" => hypot, "power" => ^, "largest" => max, "smallest" => min]

@testset "one number" begin
    for (name, f) in ONE, x in (0.7, 1.3, 2.6)
        a = f(seed(x, 3)); h = 1e-6 * x; d = (f(x + h) - f(x - h)) / 2h
        @testset "$name at $x" begin; @test isapprox(val(a), f(x); rtol=4eps()); @test isapprox(deriv(a, 3), d; atol=1e-7 * max(1, abs(d))); @test all(m -> deriv(a, m) == 0, (1, 2, 4, 5, 6)); end
    end
end
@testset "two numbers" begin
    for (name, f) in TWO, (x, y) in ((0.7, 1.9), (1.3, 0.4), (2.6, 2.5))
        a = f(seed(x, 1), seed(y, 6)); h = 1e-6; dx = (f(x + h, y) - f(x - h, y)) / 2h; dy = (f(x, y + h) - f(x, y - h)) / 2h
        @testset "$name at $x, $y" begin; @test val(a) == f(x, y); @test isapprox(deriv(a, 1), dx; atol=1e-7 * max(1, abs(dx))); @test isapprox(deriv(a, 6), dy; atol=1e-7 * max(1, abs(dy))); @test all(m -> deriv(a, m) == 0, 2:5); end
    end
end
@testset "where a slope does not exist" begin                # no slope times nothing is nothing, not a number that is none
    @test deriv(sqrt(Dv(0.0)), 1) == 0 && val(sqrt(Dv(0.0))) == 0; @test all(m -> deriv(hypot(seed(0.0, 1), Dv(0.0)), m) == 0, 1:6); @test deriv(Dv(0.0)^0.5, 2) == 0
    @test isinf(deriv(sqrt(seed(0.0, 2)), 2)); @test deriv(Dv(2.0)^Dv(3.0), 1) == 0
end
@testset "nothing is lost on the way" begin                  # a conversion that would drop the derivatives is refused
    @test_throws MethodError Float64(seed(1.0, 1)); @test eltype([1.0, seed(2.0, 1)]) == Dv; @test isfinite(seed(1.0, 2)) && isnan(seed(NaN, 2)) && !isfinite(Dv(1.0, (0.0, Inf, 0.0, 0.0, 0.0, 0.0)))
    @test seed(1.0, 1) < 2 && !(seed(1.0, 1) == 2) && seed(2.0, 3) == 2; @test eps(Dv) == eps(Float64) && floatmax(seed(1.0, 1)) == floatmax(Float64)
end
