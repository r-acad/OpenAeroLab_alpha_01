const SC = joinpath(@__DIR__, "..", "stall_correction_20261227", "sections"); const ST = joinpath(@__DIR__, "..", "stall_test_set_20261227", "sections")
# file, Re, strips upper and lower (1: natural), measured largest lift, its angle, measured rows (file, section, layer)
const CASES = Dict("nlf0416" => (joinpath(SC, "nlf0416.dat"), 4e6, 1., 1., 1.767, 14.2), "naca4412" => (joinpath(SC, "naca4412.dat"), 3e6, 1., 1., 1.52, 13.1), "0012" => (joinpath(ST, "naca0012.dat"), 6e6, .05, .05, 1.62, 17.15),
    "s814" => (joinpath(ST, "s814.dat"), 1.5e6, 1., 1., 1.320, 10.8), "s805" => (joinpath(ST, "s805.dat"), 1e6, 1., 1., 1.185, 14.2), "618" => (joinpath(ST, "naca633618.dat"), 1.5e6, 1., 1., 1.423, 10.5),
    "du97" => (joinpath(@__DIR__, "sections", "du97w300.dat"), 1.5e6, 1., 1., 1.641, 12.6))
const TRIPS = Dict("nlf0416" => (4e6, .075, .075, "TP-1861", "nlf0416"), "naca4412" => (6e6, .08, .08, "", "naca4412"), "s814" => (1.5e6, .02, .10, "13(c)", "s814"), "s805" => (1e6, .02, .05, "", "s805"), "618" => (1.5e6, .05, .10, "", "naca633618"))
const FORMS = Dict("base" => (6.70f0, 0.75f0, false), "ab" => (6.75f0, 0.83f0, false), "k" => (6.70f0, 0.75f0, true), "abk" => (6.75f0, 0.83f0, true))
pts(f) = (P = [parse.(Float64, split(l)) for l in eachline(f) if length(split(l)) == 2 && all(x -> tryparse(Float64, x) !== nothing, split(l))]; ([p[1] for p in P], [p[2] for p in P]))
