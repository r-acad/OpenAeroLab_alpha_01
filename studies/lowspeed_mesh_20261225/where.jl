# where.jl <repo> <sections> <alpha>: where the largest angle and volume ratio are, Standard level, straight and smooth
include(joinpath(@__DIR__,"meshes.jl"))
for sec in split(ARGS[2],',')
    b,k,call=setup(String(sec),parse(Float64,ARGS[3]));c=PBCav.section_curve(PBCav.foil_path(call))
    for (t,m) in (("parent",b),("straight",PBCav.subdivide(b,1)),("smooth",PBCav.refine_curve(b,c,1)[1]))
        a=PBCav.mesh_audit(faces(m));println(basename(sec)," ",t," NI ",m.NI," NIW ",m.NIW," NIF ",m.NIF," NJ ",m.NJ," | angle ",round(a.theta_max;digits=2)," >60: ",a.theta_gt60," >65: ",a.theta_gt65," at ",a.theta_at," | volume ",round(a.VR_max;digits=3)," at ",a.VR_at," | outer growth at ",a.rn_out_at," | smallest corner at ",a.angle_min_at)
    end
end
