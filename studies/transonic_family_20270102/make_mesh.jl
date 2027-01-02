# make_mesh.jl <checkout> <out.jls> [g1 cap g3 dn1 te_ds le_ds [n_foil n_wake n_normal]] : the finest mesh of the family, made with the public mesh maker; the coarser ones are this mesh with nodes left out
using Serialization,Printf
const TREE=ARGS[1];include(joinpath(TREE,"src","cmesh","cmesh_gen.jl"))
v=parse.(Float64,ARGS[3:min(8,end)]);g1,cap,g3,dn1,te_ds,le_ds=length(v)==6 ? v : (1.057,.004,1.057,1.41e-6,2.5e-4,2.32e-4)
nf,nw,nn=length(ARGS)>=11 ? parse.(Int,ARGS[9:11]) : (2304,384,256)
af=CMeshGen.read_airfoil_dat(joinpath(TREE,"apps","airfoil_web","data","references","rae2822_agard.dat"))
c=CMeshGen.condition_airfoil(af);a=c.airfoil;xm=minimum(a.x);k=maximum(abs(c.curvature[i]) for i in eachindex(c.curvature) if a.x[i]<=xm+.02)
b=CMeshGen.marched_airfoil_mesh(af;n_foil=nf,n_wake=nw,n_normal=nn,dn1,alpha_deg=2.79,far=30.0,wake_aspect=200.0,g1,cap,g3,te_ds,le_ds_factor=le_ds*max(k,1.0))
m=b.mesh;m.strip===nothing||error("blunt");@printf("nose spacing drawn %.4g, asked %.4g\n",b.info.le_ds,le_ds)
serialize(ARGS[2],(X=m.X,Y=m.Y,NIW=m.NIW,NIF=m.NIF,NI=m.NI,NJ=m.NJ))
