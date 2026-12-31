# Cold job: fresh process, fresh mesh from the XFOIL .dat file, implicit coupled RANS solve (mesh sequencing,
# Newton-Krylov flow step with a two-level preconditioner, implicit SST, RRE), field export. CPU only.
# The clock starts at JOB_START_EPOCH (set by the launcher before Julia starts). Private prototype driver.
const JOB_START=parse(Float64,get(ENV,"JOB_START_EPOCH",string(time())))
const T_ENTRY=time()
using Dates,Printf,Serialization,LinearAlgebra,Statistics,TOML,SparseArrays
using KernelAbstractions,StaticArrays,WriteVTK
const LBM_F=Float32
const LAB=@__DIR__
const WS=normpath(joinpath(LAB,"..","..",".."))
const REPO=joinpath(WS,"01_PUBLIC_PROJECT_REPOSITORY")
const OLD=joinpath(WS,"02_PRIVATE_PROJECT_DEVELOPMENT","validation","airfoil_mesh_solver_20261112","compressible")
const FOILPATH=get(ENV,"JOB_FOIL",joinpath(OLD,"n2412_aplus_20261112_220739","naca2412_finite_te_401.dat"))
const MACH=parse(Float64,get(ENV,"JOB_MACH","0.3"));const ALPHA=parse(Float64,get(ENV,"JOB_ALPHA","4.0"))
const RE=parse(Float64,get(ENV,"JOB_RE","3e6"))
# Fine-level stop: CL and CD ranges over the last 20 steps below this relative tolerance.
const FINE_LOAD_TOL=parse(Float64,get(ENV,"JOB_LOAD_TOL","1e-4"))
const OUT=joinpath(LAB,"results",get(ENV,"JOB_TAG","cold_"*Dates.format(now(UTC),"yyyymmdd_HHMMSS")));mkpath(OUT)
include(joinpath(REPO,"src","collision","lattice.jl"))
include(joinpath(REPO,"src","cmesh","cmesh_gen.jl"))
include(joinpath(REPO,"src","cmesh","cmesh_metrics.jl"))
include(joinpath(REPO,"apps","airfoil_web","src","mesh","transonic_mesh.jl"))
include(joinpath(REPO,"src","compressible","cmesh_solver_ka.jl"))
const M=CMeshSolverKA
const KA=KernelAbstractions
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","twogrid.jl","roeblocks.jl","accel.jl","rans.jl","sequencing.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
include(joinpath(LAB,"proto","drive.jl"))
const T_LOADED=time()

function job_mesh()
    dn1=.7/(RE*sqrt((.026*RE^(-1/7))/2))
    af=CMeshGen.read_airfoil_dat(FOILPATH)
    # JOB_MESH_ALPHA: wake/far-field alignment angle of the mesh (default: the flow angle).
    ma=parse(Float64,get(ENV,"JOB_MESH_ALPHA",string(ALPHA)))
    built=_build_transonic_mesh(af;n_foil=384,n_wake=64,n_normal=112,dn1,alpha_deg=ma,trip_upper=0.,trip_lower=0.,
        n_base=2,farfield_angle_deg=ma,mesh_refinement=:aplus_uniform_quality,normal_collar=false,shock_layer=false)
    m=built.mesh
    (X=m.X,Y=m.Y,NIW=m.NIW,NIF=m.NIF,NI=m.NI,NJ=m.NJ)
end
function job_solver(nd)
    T=Float64
    met=CMeshMetrics.build_metrics(nd.X,nd.Y,nd.NIW,nd.NIF;trip_upper=0.,trip_lower=0.,scalar_type=T)
    cx,cy,cz,qw,_,_=build_d3q39_static(T)
    s=M.build_sol_ka(KA.CPU(),met;drot=T(2),cxv=cx,cyv=cy,czv=cz,wv=qw,scalar_type=T)
    s.wall_flux=true;s.fullvisc=Int32(1)
    M.set_airfoil_muscl_ka!(s,nd.X,nd.Y;limiter=:venkat)
    # Subsonic case: reconstruction effectively unlimited (smoothing coefficient 1000).
    w=M._AIRFOIL_MUSCL[s]
    M._AIRFOIL_MUSCL[s]=M.AirfoilMUSCLWorkspace(w.geometry,w.states,w.theta,w.status,w.limiter,1000f0,w.previous_recon)
    M.set_freestream_ka!(s,MACH,ALPHA);s.nu_lam=hypot(s.uxi,s.uyi)/RE
    M.set_sst_ka!(s);M.applyBC_ka!(s,Int32(2));M.prepare_dt_ka!(s,.45f0)
    M.sst_step_ka!(s;corrected_wall_metric=true)
    s
end

function job()
    t=time();nodes=job_mesh();tmesh=time()-t
    @printf("startup: launcher->entry %.1fs, imports+includes %.1fs, fresh mesh %.1fs (%d x %d)\n",T_ENTRY-JOB_START,T_LOADED-T_ENTRY,tmesh,nodes.NI,nodes.NJ);flush(stdout)
    serialize(joinpath(OUT,"mesh_nodes.jls"),nodes)
    r=lab_cold_run(nodes,job_solver;outdir=OUT,cflmax=(1e4,1e4,1e4),lintol=0.3,maxit=60,
        load_tol=(1e-3,3e-4,FINE_LOAD_TOL),window=(10,15,20),nsteps=(120,120,160),every=2)
    s=r.s;t=time();g=s.g
    interior(a)=Array(a)[g+1:g+s.NI,g+1:g+s.NJ]
    rho=interior(s.rho);u=interior(s.ux);v=interior(s.uy);temp=interior(s.T)
    cs2=Float64(M._gas_cs2(Float64));pressure=cs2.*rho.*temp
    qinf=.5*s.rho_inf*(s.uxi^2+s.uyi^2);pinf=cs2*s.rho_inf*s.T_inf
    gam=1+cs2/Float64(s.eint)
    vtk_grid(joinpath(OUT,"flow_fields"),nodes.X,nodes.Y) do vtk
        vtk["density",VTKCellData()]=rho;vtk["u",VTKCellData()]=u;vtk["v",VTKCellData()]=v
        vtk["temperature",VTKCellData()]=temp;vtk["pressure",VTKCellData()]=pressure
        vtk["Cp",VTKCellData()]=(pressure.-pinf)./qinf
        vtk["Mach",VTKCellData()]=hypot.(u,v)./sqrt.(gam.*cs2.*temp)
        vtk["turbulent_k",VTKCellData()]=interior(s.tk);vtk["turbulent_omega",VTKCellData()]=interior(s.tom)
        vtk["eddy_viscosity_ratio",VTKCellData()]=interior(s.nut)./s.nu_lam
    end
    serialize(joinpath(OUT,"final_state.jls"),(;conditions=(Mach=MACH,Re=RE,alpha=ALPHA),
        fields=Dict(string(n)=>Array(getproperty(s,n)) for n in (:rho,:ux,:uy,:T,:tk,:tom,:nut,:tnl))))
    texport=time()-t
    total=time()-JOB_START
    sm=r.summary
    sm["job_total_seconds"]=total;sm["launcher_to_entry_seconds"]=T_ENTRY-JOB_START
    sm["imports_includes_seconds"]=T_LOADED-T_ENTRY;sm["fresh_mesh_seconds"]=tmesh;sm["export_seconds"]=texport
    sm["conditions"]=Dict("foil"=>FOILPATH,"Mach"=>MACH,"Re"=>RE,"alpha_deg"=>ALPHA,"cells"=>nodes.NI*nodes.NJ)
    sm["threads"]=Threads.nthreads();sm["backend"]="KernelAbstractions CPU, Float64"
    sm["gas_cs2"]=cs2;sm["fine_load_tolerance"]=FINE_LOAD_TOL
    sm["method"]="mesh sequencing 4-2-1; pseudo-transient Newton-Krylov flow (forward-FD Jv, GMRES, two-level preconditioner: alternating zebra line relaxation + agglomerated coarse LU on first-order Roe blocks); implicit SST (line-relaxation GMRES); reduced-rank extrapolation; MUSCL reconstruction unlimited (subsonic)"
    sm["five_minute_job"]=total<=300
    open(io->TOML.print(io,sm;sorted=true),joinpath(OUT,"summary.toml"),"w")
    @printf("JOB DONE: total %.1fs (startup %.1fs, mesh %.1fs, solve %.1fs, export %.1fs)  CL=%.6f CD=%.6f  six/cold=%s mass=%.1e\n",
        total,T_LOADED-JOB_START,tmesh,sm["solve_seconds"],texport,sm["final_CL"],sm["final_CD"],
        string(round.(sm["final_six_over_cold"];sigdigits=3)),sm["final_mass_imbalance"])
    println("OUT ",OUT)
end
job()
