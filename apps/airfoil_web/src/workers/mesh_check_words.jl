# The automatic mesh checks in words, for the message that a run was not started. Included by both low-speed workers and their tests.
module MeshCheckWords
const NAMES = Dict("theta_max"=>"lean of a cell face, degrees", "minang"=>"smallest corner of a cell, degrees", "skew_of_max"=>"offset of a cell face, share of the cell distance",
    "skew_OF"=>"offset of a cell face, share of the cell distance", "rn_out"=>"growth of the cells far from the wall", "theta_b_outlet"=>"lean of a face at the outlet, degrees",
    "VR_max"=>"size of a cell against its neighbour", "vr_nonjunction"=>"size of a cell against its neighbour", "vr_junction"=>"size of a cell against its neighbour behind the trailing edge",
    "rn_band"=>"growth of the cells away from the wall", "rn_else"=>"growth of the cells far from the wall", "rt_foil"=>"spacing along the surface, cell to cell",
    "rt_cut"=>"spacing along the wake, cell to cell", "rt_te"=>"spacing across the trailing edge, cell to cell", "rt_base"=>"spacing along the blunt edge, cell to cell",
    "rt_corner_max"=>"spacing around the corners of the blunt edge", "rt_corner_min"=>"spacing around the corners of the blunt edge",
    "ar_wall3"=>"length to height of the outermost cells", "AR_outlet3"=>"length to height of the cells at the outlet", "jr_hi"=>"squareness of the long cells", "thb_outlet_max"=>"lean of a face at the outlet, degrees")

"`failures`: \"G2a theta_max 67.02 > 65\" or \"G2a theta_max=67.0234 > 65.0\", one per failed check. A check that both sets make is named once."
function sentence(failures)
    said = String[]; items = String[]
    for f in failures
        m = match(r"^\S+ (\w+)[^=\d<>]*[= ]\s*(\S+) ([<>]) (\S+)$", f)
        m === nothing && (push!(items, f); continue)
        name = get(NAMES, m[1], m[1]); name in said && continue
        push!(said, name); v = tryparse(Float64, m[2]); v === nothing || (v = round(v; sigdigits=5))
        push!(items, "$name: $(something(v, m[2])) (at $(m[3] == "<" ? "least" : "most") $(m[4]))")
    end
    "The run was not started: this section's mesh is outside the quality limits (Create mesh shows it): " * join(items, "; ") * "."
end
end
