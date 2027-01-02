# The exact derivatives of the low-speed solver against flows settled anew: runs the repository's own test, which prints every derivative ("by ..."), the same number from
# flows settled anew at small steps on both sides, and how far they are apart. Small meshes (960 and 5,312 cells), processor only. From the repository's folder (about 5 minutes):
#   julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/exact_sensitivities/setup/run.jl
const REPOSITORY = haskey(ENV, "SOLVER") ? normpath(joinpath(ENV["SOLVER"], "..", "..")) : normpath(joinpath(@__DIR__, "..", "..", "..", ".."))
empty!(ARGS); include(joinpath(REPOSITORY, "tools", "tests", "pbcav_sensitivity.jl"))
