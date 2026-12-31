# layer.jl <case> <model> <angle>: the momentum loss in the stored flow, from the wall to the wake. The field file holds cell centres and velocities (no pressure).
# Along a mesh line from the wall: the tangential speed without its boundary layer is q_e(n) = U_inf-side value corrected by integrating the vorticity from outside in, so that
#   theta = integral of (u/Ue)(1 - u/Ue) dn over the vortical layer, Ue = speed at the edge of the vorticity (|omega| n-integral reaches 99.5 %).
# In the wake the same along the mesh lines that cross it; drag by the rule of Squire and Young, cd = 2 theta (Ue)^((H+5)/2), at every station: constant along the wake if the solver keeps momentum.
using Serialization, Printf, TOML
const F = normpath(joinpath(@__DIR__, "..", "..", "TEMP_DELETEABLE", "sweep_fields")); const R = normpath(joinpath(@__DIR__, "..", "stall_test_set_20261227", "results", "runs_m"))
function field(name, al)
    d = deserialize(joinpath(F, @sprintf("%s_%05.2f.jls", name, al))); ni, nj = maximum(d.ci), maximum(d.cj); M(v) = (A = fill(NaN, ni, nj); for c in eachindex(v); A[d.ci[c], d.cj[c]] = Float64(v[c]); end; A)
    (; x=M(d.x), y=M(d.y), u=M(d.u), v=M(d.v), ni, nj, cl=d.cl, cd=d.cd, al=d.alpha)
end
function show_shape(d)
    println("ni $(d.ni) nj $(d.nj)  row 1 x: ", join([@sprintf("%d:%.4f,%.5f", i, d.x[i, 1], d.y[i, 1]) for i in round.(Int, range(1, d.ni, length=17))], "  "))
end
if abspath(PROGRAM_FILE) == @__FILE__; d = field(ARGS[1]*"_"*ARGS[2], parse(Float64, ARGS[3])); show_shape(d); println(d.cl, " ", d.cd, " column at mid: ", join([@sprintf("%.6f", hypot(d.x[d.ni÷2, j] - d.x[d.ni÷2, 1], d.y[d.ni÷2, j] - d.y[d.ni÷2, 1])) for j in (2, 3, 5, 10, 20, 40, 60, 80, 100, 120, d.nj)], " ")); end
