# wall_order.jl switches=wallp=1,wallv=1,wallt=1 : rules O1 to O3 of PLAN.md. Uses the public test's own functions; only the Reynolds number of its case f_wall2 is changed here.
#   cd results && julia --startup-file=no --threads=2 --project=<worktree>/src ../wall_order.jl switches=wallp=1,wallv=1,wallt=1
const SETUP = joinpath(@__DIR__, "../../TEMP_DELETEABLE/vp1/Validation/code_verification/hydrofoil_made_up_flow/setup/made_up_flow.jl")
include(SETUP)
"Error of row 1 beyond the quadratic continuation of rows 4 to 6 (at the distances y), root mean square over the middle three quarters."
function local_error(st)
    E = st.q[1, :, :] .- st.qex[1, :, :]; n = size(E, 1); s = 0.; c = 0
    for i in n÷8+1:n-n÷8; y = st.yc[i, :]; l(a, b, d) = (y[1] - y[b])*(y[1] - y[d])/((y[a] - y[b])*(y[a] - y[d])); s += (E[i, 1] - l(4, 5, 6)*E[i, 4] - l(5, 4, 6)*E[i, 5] - l(6, 4, 5)*E[i, 6])^2; c += 1; end
    sqrt(s/c)
end
mean_error(st) = (E = st.q[1, :, :] .- st.qex[1, :, :]; abs(sum(E .* st.vol)/sum(st.vol)))
table = Dict{Tuple{Int,Int},NTuple{2,Float64}}()
for Re in (20, 200, 2000)
    c = CASES["f_wall2"]; CASES["f_wall2"] = MCase(c.name, c.term, c.mode, Float64(Re), c.alpha, c.pinned, c.field, c.wd, c.topkind)
    main(["re$Re", "case=f_wall2", "mesh=stretched", "levels=64,128,256", "out=runs"])
    for N in (64, 128, 256); st = deserialize(joinpath(SCRATCH, "states", "re$(Re)_L$N.jls")); table[(Re, N)] = (local_error(st), mean_error(st)); end
end
println("\nlocal error D of the wall row, and mean density error")
for Re in (20, 200, 2000); d = [table[(Re, N)] for N in (64, 128, 256)]; o(k) = (log2(d[1][k]/d[2][k]), log2(d[2][k]/d[3][k]))
    @printf("Re %5d   D %.3e %.3e %.3e  orders %.2f %.2f    mean %.3e %.3e %.3e  orders %.2f %.2f\n", Re, d[1][1], d[2][1], d[3][1], o(1)..., d[1][2], d[2][2], d[3][2], o(2)...); end
a, b, c, f = table[(20, 256)][1], table[(200, 256)][1], table[(2000, 256)][1], table[(2000, 128)][1]
@printf("O1: D(20)/D(200) at 256 cells = %.1f  %s\n", a/b, 5 <= a/b <= 20 ? "met" : "MISSED")
@printf("O2: order at Re 2000 %.2f, D(20)/D(2000) = %.1f  %s\n", log2(f/c), a/c, log2(f/c) >= 1.8 || a/c >= 50 ? "met" : "MISSED")
m = log2(table[(2000, 128)][2]/table[(2000, 256)][2]); @printf("O3: order of the mean at Re 2000 %.2f  %s\n", m, m >= 1.8 ? "met" : "MISSED")
