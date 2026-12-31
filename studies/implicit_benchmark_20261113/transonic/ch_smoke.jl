# Light check that a marched C+H mesh (mesh_regular.jl, blunt trailing edge) is accepted by the public two-block
# operator of the app's compressible C+H run (conforming interfaces, conservative gas + SST, steady local pseudo-time)
# and marches on it. Private, 14 Nov 2026. It is the app's EXPLICIT C+H relaxation, not the implicit Newton march
# (which is single-block so far): a few thousand steps show admission and stability, not a converged solution.
#   julia --startup-file=no --threads=16 --project=<repo>/src ch_smoke.jl <out dir>
# Environment: JOB_NFOIL (384), JOB_NWAKE (96), JOB_NNORMAL (96), JOB_STEPS (3000), JOB_CFL (0.1), JOB_ALPHA (2.5)
using Printf,Serialization,TOML
using KernelAbstractions,StaticArrays
const LBM_F=Float32
const HERE=@__DIR__
const REPO=normpath(joinpath(HERE,"..","..","..","..","01_PUBLIC_PROJECT_REPOSITORY"))
include(joinpath(REPO,"src","collision","lattice.jl"))
include(joinpath(REPO,"src","cmesh","cmesh_gen.jl"))
include(joinpath(REPO,"src","cmesh","cmesh_metrics.jl"))
include(joinpath(REPO,"src","compressible","cmesh_solver_ka.jl"))
for f in ("gas_strip_prototype.jl","gas_strip_sst_prototype.jl","gas_strip_sst_steady.jl")
    include(joinpath(REPO,"apps","airfoil_web","src","runtime",f))
end
include(joinpath(HERE,"mesh_regular.jl"))
const G=CMeshSolverKA;const P=GasStripPrototype;const S=GasStripSSTPrototype;const L=GasStripSSTSteady
OUT=ARGS[1];mkpath(OUT)
env(k,d)=parse(typeof(d),get(ENV,k,string(d)))
mach,re,alpha=0.73,3.0e6,env("JOB_ALPHA",2.5);steps=env("JOB_STEPS",3000);cfl=env("JOB_CFL",0.1)
af=CMeshGen.read_airfoil_dat(joinpath(REPO,"apps","airfoil_web","data","references","onera_oat15a.dat"))
dn1=.7/(re*sqrt((.026*re^(-1/7))/2))
tm=@elapsed m=regular_transonic_mesh(af;n_foil=env("JOB_NFOIL",384),n_wake=env("JOB_NWAKE",96),n_normal=env("JOB_NNORMAL",96),dn1,alpha_deg=alpha).mesh
st=m.strip;cells=m.NI*m.NJ+st.NI*st.NJ
@printf("mesh: C %d x %d + strip %d x %d = %d cells in %.2f s\n",m.NI,m.NJ,st.NI,st.NJ,cells,tm)
# the two blocks exactly as the app's C+H worker builds them
base=(st.X[1,1],st.Y[1,1],st.X[1,end],st.Y[1,end])
mc=CMeshMetrics._build_metrics(m.X,m.Y,m.NIW,m.NIF,fill(UInt8(0),m.NI);extra_segments=[base])
mh=CMeshMetrics._build_metrics(st.X,st.Y,m.NIW,0,fill(UInt8(4),st.NI);channel_provenance=true,wall_segments=[base])
cx,cy,cz,w,_,_=build_d3q39_static()
build(met)=G.build_sol_ka(KernelAbstractions.CPU(),met;drot=2f0,cxv=cx,cyv=cy,czv=cz,wv=w)
c,h=build(mc),build(mh);G.GLOBAL_DT[]=0
for s in (c,h)
    G.set_freestream_ka!(s,mach,alpha;pg_correction=false)
    s.fullvisc=Int32(1);s.nu_lam=Float32(hypot(s.uxi,s.uyi)/re);s.recon=Int32(1);s.wall_flux=true
end
flow=P.build_pair(c,h)                      # throws if an interface face of the two blocks does not coincide
println("two-block operator: interfaces conform (the strip's edge faces are the C block's wake faces, bit for bit)")
coupled=S.build_coupled(flow;tu_inf=.001,mu_t_ratio=.1);pilot=L.build_steady(coupled)
function loads()
    r=c.NIW+1:c.NIW+c.NIF
    fx=-sum(Float64.(view(c.Fj_mx,r,1)))-sum(Float64.(view(h.Fi_mx,1,:)));fy=-sum(Float64.(view(c.Fj_my,r,1)))-sum(Float64.(view(h.Fi_my,1,:)))
    q=.5Float64(c.rho_inf)*hypot(Float64(c.uxi),Float64(c.uyi))^2;ca,sa=Float64(c.ca),Float64(c.sa)
    ((-fx*sa+fy*ca)/q,(fx*ca+fy*sa)/q,-sum(Float64.(view(h.Fi_mx,1,:)))/q)
end
resid()=max(Float64(maximum(abs,c.dc_r)),Float64(maximum(abs,h.dc_r)))
S.residual!(coupled);r0=resid();rows=Any[];rejections=0;t0=time();ok=true;failure=""
io=open(joinpath(OUT,"history.csv"),"w");println(io,"step,seconds,mass_residual_linf,CL,CD,base_CD")
try
    for n in 1:steps
        a=L.step!(pilot,cfl;max_pseudo_dt=.01,clock_margin=.9);global rejections+=a.rejections
        if n%100==0||n==1||n==steps
            cl,cd,cb=loads();r=resid()
            all(isfinite,(cl,cd,r))||error("non-finite loads or residual at step $n")
            @printf(io,"%d,%.2f,%.6e,%.6f,%.6f,%.6f\n",n,time()-t0,r,cl,cd,cb);flush(io)
            n%500==0&&(@printf("step %5d  t=%6.1fs  mass residual %.3e (start %.3e)  CL %.4f  CD %.5f  rejections %d\n",n,time()-t0,r,r0,cl,cd,rejections);flush(stdout))
            push!(rows,(n,r,cl,cd))
        end
    end
catch e
    global ok=false;global failure=first(sprint(showerror,e),300);println("FAILED: ",failure)
finally
    close(io)
end
open(joinpath(OUT,"summary.toml"),"w") do f
    TOML.print(f,Dict("case"=>"ONERA OAT15A, M 0.73, alpha $alpha deg, Re 3e6, fully turbulent, constant kinematic viscosity",
        "operator"=>"app C+H two-block explicit steady relaxation (GasStripSSTSteady), CPU, Float32","cfl"=>cfl,
        "cells"=>cells,"C_block"=>[m.NI,m.NJ],"strip_block"=>[st.NI,st.NJ],"mesh_seconds"=>tm,"steps_requested"=>steps,
        "steps_done"=>isempty(rows) ? 0 : rows[end][1],"rejections"=>rejections,"completed"=>ok,"failure"=>failure,
        "mass_residual_linf_start"=>r0,"mass_residual_linf_end"=>isempty(rows) ? NaN : rows[end][2],
        "CL_end"=>isempty(rows) ? NaN : rows[end][3],"CD_end"=>isempty(rows) ? NaN : rows[end][4],"seconds"=>time()-t0);sorted=true)
end
serialize(joinpath(OUT,"mesh_nodes.jls"),(X=m.X,Y=m.Y,NI=m.NI,NJ=m.NJ,NIW=m.NIW,NIF=m.NIF,strip=(X=st.X,Y=st.Y,NI=st.NI,NJ=st.NJ)))
println(ok ? "completed $steps steps, $rejections rejected steps" : "stopped early")
