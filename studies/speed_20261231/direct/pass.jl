# pass.jl <repo> <state.jls>: seconds of one residual by plain numbers, with one derivative, with six; the machine code of a product; where a pass spends its time
include(joinpath(ARGS[1], "solvers", "hydrofoil", "cav_lin.jl")); using Profile, InteractiveUtils
S = deserialize(ARGS[2]); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P); q = copy(S.q); apply_options!(saved_options(S))
println(Sys.CPU_NAME, ", -O", Base.JLOptions().opt_level); t0 = minimum(@elapsed(residual(C, q)) for _ in 1:5); @printf("plain %.4f s\n", t0)
q1 = Dn.(q); R1 = similar(q1); t1 = minimum(@elapsed(residual!(R1, q1, C.wd[1], G, P)) for _ in 1:5); @printf("one derivative %.4f s\n", t1)
T = Dv; W = Work{T}(G); q6 = T.(q); R6 = similar(q6); t6 = minimum(@elapsed(residual!(R6, q6, W, G, P)) for _ in 1:5); @printf("six %.4f s\n", t6)
io = IOBuffer(); code_native(io, *, (T, T); debuginfo=:none, syntax=:intel); a = String(take!(io)); println("a product: packed ", count(r"v(mul|add|fmadd\w*)pd", a), ", single ", count(r"v(mul|add|fmadd\w*)sd", a))
if length(ARGS) > 2
    Profile.init(delay=0.0005); Profile.clear(); @profile (for _ in 1:10; residual!(R6, q6, W, G, P); end); io = IOBuffer(); Profile.print(IOContext(io, :displaysize => (300, 230)); format=:flat, sortedby=:count, mincount=20, C=false)
    d = Dict{Int,Int}(); for l in split(String(take!(io)), "\n"); m = match(r"^\s*(\d+)\s+(\d+)\s.*cav_lin\.jl\s+(\d+) residual!", l); m === nothing || (k = parse(Int, m[3]); d[k] = get(d, k, 0) + parse(Int, m[1])); end
    src = readlines(joinpath(ARGS[1], "solvers", "hydrofoil", "cav_lin.jl")); for (k, v) in first(sort(collect(d); by=x -> -x[2]), 24); println(lpad(v, 6), " l.", k, " ", first(strip(src[k]), 150)); end
end
