# Free transition for the port (6 Dec 2026; cross-transfer plan item L2; the transonic solver's design route, development notes section 119):
# the transition point of each surface read from the flow's own wall pressure by the e^N envelope method of
# ../shared/transition/en_bl.jl (laminar integral boundary layer + XFOIL's amplification envelope; transition where
# N reaches Ncrit or at laminar separation), to be imposed as the port's smooth trips (cav_lin.jl TRIP_ON) and iterated with the flow
# (run_case.jl key trans=en). Included after cav_lin.jl. The reader is used unchanged; a liquid has no compressible edge flow, so
# the reader is called at a small Mach number (en_mach, 0.02), where its edge relations are the incompressible ones to 1e-4.
# In its own namespace: run_case.jl binds the name `log` to its log file in Main, and the reader calls log() (found by the load test of
# 6 Dec: "objects of type IOStream are not callable").
module EnTransition
include(joinpath(@__DIR__, "..", "shared", "transition", "en_bl.jl"))
end

"The foil's wall faces in wall order: midpoints (x, y) and pressure coefficients (the first cell's pressure, as cav_adjoint.jl wall_cp; under a wall key the residual's wall pressure, as wall_cp then). A C+H mesh with no wall key is refused (W1.12 step 2 review: its row 1 lies below the wall)."
function trans_wall(C::Cav, q::AbstractArray{Float64,3})
    G = C.G; P = C.P; cols = G.NIW+1:G.NIW+G.NIF
    if wall_keys()                                                 # (W1.12 step 2, cav_lin.jl wall_keys) the residual's own wall pressure of the foil's faces
        jw = G.NH + 1; pw = wall_fluxes(C, Array{Float64,3}(q)).pw  # (the foil's faces: row 1's bottom on the C mesh, j-face NH + 1 on the C+H mesh; first in wall order)
        return [0.5 * (G.X[i, jw] + G.X[i+1, jw]) for i in cols], [0.5 * (G.Y[i, jw] + G.Y[i+1, jw]) for i in cols], [(pw[k] - P.pref) / P.qinf for k in 1:G.NIF]
    end
    G.NH > 0 && error("trans_wall: a C+H mesh (NH = $(G.NH)) with no wall key; this reading takes the cells of row 1, which lie below the wall there (W1.12 step 2 review, finding 2): set a wall key (wallp, wallv or wallt), or wait for the wall-row fix")
    xm = [0.5 * (G.X[i, 1] + G.X[i+1, 1]) for i in cols]; ym = [0.5 * (G.Y[i, 1] + G.Y[i+1, 1]) for i in cols]
    cp = [(eos(P, q[1, i, 1], q[4, i, 1])[1] - P.pref) / P.qinf for i in cols]
    xm, ym, cp
end

"""The e^N reading of wall data given in the port's wall order (face midpoints in the mesh's frame, pressure coefficients):
(upper, lower, how_upper, how_lower), stations in x/c. The reader takes x as the chordwise station, so the midpoints are carried
to the chord frame first: origin at the nose node, x along the chord line to the trailing edge's midpoint, lengths over the chord
(the frame of the trips, trip_build; the identity on a mesh whose chord is the x axis from 0 to 1, a rotation on the optimiser's
pitched sections)."""
function trans_of(C::Cav, xm, ym, cp; ncrit=9.0, mach=0.02)
    G = C.G; fw = G.NIW + 1; lw = G.NIW + G.NIF + 1
    _, le, lowerfirst = trip_build(G.X, G.Y, G.NIW, G.NIF, 0.5, 0.5, 0.02)
    lex, ley = G.X[le, 1], G.Y[le, 1]; cx = 0.5 * (G.X[fw, 1] + G.X[lw, 1]) - lex; cy = 0.5 * (G.Y[fw, 1] + G.Y[lw, 1]) - ley; c2 = cx * cx + cy * cy
    xs = [((xm[k] - lex) * cx + (ym[k] - ley) * cy) / c2 for k in eachindex(xm)]; ys = [(-(xm[k] - lex) * cy + (ym[k] - ley) * cx) / c2 for k in eachindex(xm)]
    lowerfirst || (xs = reverse(xs); ys = reverse(ys); cp = reverse(cp))   # the reader wants lower trailing edge -> nose -> upper trailing edge
    r = EnTransition.en_transition(xs, ys, cp; mach=mach, re=C.P.Re, ncrit=ncrit)
    (upper=r.upper, lower=r.lower, how_upper=r.how_upper, how_lower=r.how_lower)
end

"The e^N reading of a state: (upper, lower, how_upper, how_lower) with the stations in x/c (trans_wall, then trans_of)."
function trans_read(C::Cav, q::AbstractArray{Float64,3}; ncrit=9.0, mach=0.02)
    xm, ym, cp = trans_wall(C, q)
    trans_of(C, xm, ym, cp; ncrit=ncrit, mach=mach)
end
