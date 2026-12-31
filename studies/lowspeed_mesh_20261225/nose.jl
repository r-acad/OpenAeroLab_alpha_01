# nose.jl: the four meshes of the study: old (straight refinement, the generator's nose), new (Airfoil Lab's settings of 25 Dec 2026), and one of the two changes only (smooth, nose)
function new_or_old(sec,al,kind,lev;flow=Dict{String,Any}())
    kind=="direct" && return direct(sec,al,2^lev;flow)   # the reference of STUDY_LOG section 6 (direct.jl)
    kind in ("old","new","smooth","nose") || error("mesh ",kind);b,k,call,src=setup(sec,al;flow,old=kind in ("old","smooth"))
    (kind in ("new","smooth") ? PBCav.refine_curve(b,PBCav.section_curve(PBCav.foil_path(call)),lev)[1] : PBCav.subdivide(b,lev)),k,call,src
end
