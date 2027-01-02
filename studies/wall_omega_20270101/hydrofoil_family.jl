# hydrofoil_family.jl <worktree's solvers/hydrofoil> <out.csv> <wallw 0|1> <level ...> : the hydrofoil solver (SST, no vapour) on NACA 0012, sharp edge, 2 degrees, Re 3e6, on meshes each twice as fine as the
# one before in both directions (first cell halved too), with and without wallw. Friction and pressure drag.
using Printf; const H=ARGS[1]; include(joinpath(H,"cav_adjoint.jl"))
ww=ARGS[3]
for l in parse.(Int,ARGS[4:end])
    f=2.0^l;n=round(Int,96f);kv=Dict("mesh"=>"marched","foil"=>joinpath(H,"data","naca0012_tmr_sharp.dat"),"nfoil"=>string(n),"nwake"=>string(round(Int,32f)),"nnormal"=>string(round(Int,40f)),"far"=>"15","wake_aspect"=>"200","dn1"=>string(3.2e-5/f),"alpha"=>"2","re"=>"3e6","mach"=>"0.15","turb"=>"sst","wdiag"=>"1","vortex"=>"0.3","wallw"=>ww,"kwlag"=>"2")
    G=mesh_from_keys(kv);apply_options!(kv);C=Cav(G,make_par(;sigma=12.0,alpha_deg=2.0,Re=3e6,mach=0.15));q=freestream(C);t=time()
    h=newton!(C,q;steps=150,cfl=10.0,growth=1.5,cflmax=1e6,cflramp=20.0,tol=1e-9,ref=reference(C),tupdate=:log,tlim=3.0,wet=true,verbose=false)[2];F=functionals(C,q);L=loads(C,q)
    l0=(; (k=>getfield(L,k) for k in propertynames(L) if getfield(L,k) isa Real)...)
    @printf("CASE wallw=%s level %d %d x %d cells steps %d residual %.1e CL %.6f CD %.7f %.0f s %s\n",ww,l,G.NI,G.NJ,length(h),h[end],F.cl,F.cd,time()-t,string(l0));flush(stdout)
    open(ARGS[2],"a") do io;println(io,join((ww,l,G.NI,G.NJ,length(h),h[end],F.cl,F.cd,F.cpmin_hard),','));end
end
