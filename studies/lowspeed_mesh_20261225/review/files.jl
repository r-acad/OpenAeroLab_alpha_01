include("common.jl")
part = parse(Int, ARGS[1]); n = parse(Int, ARGS[2])
fs = sort(filter(endswith(".dat"), readdir(joinpath(OUTD, "foils"); join=true)))
for f in fs[part:n:end]; compare(basename(f), f); end
