# Transonic validation cases through the public Newton-Krylov march (src/compressible/cmesh_steady_newton_ka.jl).
# Private driver (14 Nov 2026). CPU, Float64. Fresh process, fresh mesh, cold start with mesh sequencing.
#   julia --startup-file=no --threads=16 --project=<repo>/src drive_transonic.jl
# Environment:
#   JOB_CASE     case9 | case6 | oat15a_2.5 | oat15a_3.0 | oat15a_3.1   (the app's benchmark presets; steady ones only)
#   JOB_MESH     regular (mesh_regular.jl; sharp trailing edges) | app_nested (the app's :aplus_nested_refined at its
#                fine resolution, collar on, no shock layer) | uniform (the app's :aplus_uniform_quality profile)
#   JOB_LIMITER  venkat_chord (default) | unlimited ; JOB_KAPPA its smoothing coefficient (0.05)
#   JOB_CFLMAX (1e3), JOB_LINTOL (0.3), JOB_VORTEX (0.3), JOB_NSTEPS (200,200,300), JOB_LOAD_TOL (1e-4), JOB_TAG
const JOB_START=parse(Float64,get(ENV,"JOB_START_EPOCH",string(time())))
using Dates,Printf,Serialization,LinearAlgebra,Statistics,TOML,SparseArrays
using KernelAbstractions,StaticArrays,WriteVTK
const LBM_F=Float32
const HERE=@__DIR__
const WS=normpath(joinpath(HERE,"..","..","..",".."))
const REPO=joinpath(WS,"01_PUBLIC_PROJECT_REPOSITORY")
const REFDIR=joinpath(REPO,"apps","airfoil_web","data","references")
const CASES=Dict(
    "case9"=>(foil="rae2822_agard.dat",mach=0.734,re=6.5e6,alpha=2.79,trip=0.03,viscosity=:constant_dynamic,temp=288.15,label="RAE 2822, AGARD Case 9"),
    "case6"=>(foil="rae2822_agard.dat",mach=0.729,re=6.5e6,alpha=2.31,trip=0.03,viscosity=:sutherland,temp=460*5/9,label="RAE 2822, NASA Case 6"),
    "oat15a_2.5"=>(foil="onera_oat15a.dat",mach=0.73,re=3.0e6,alpha=2.5,trip=0.07,viscosity=:sutherland,temp=271.0,label="ONERA OAT15A, alpha 2.5 deg"),
    "oat15a_3.0"=>(foil="onera_oat15a.dat",mach=0.73,re=3.0e6,alpha=3.0,trip=0.07,viscosity=:sutherland,temp=271.0,label="ONERA OAT15A, alpha 3.0 deg"),
    "oat15a_3.1"=>(foil="onera_oat15a.dat",mach=0.73,re=3.0e6,alpha=3.1,trip=0.07,viscosity=:sutherland,temp=271.0,label="ONERA OAT15A, alpha 3.1 deg"))
const CASE=get(ENV,"JOB_CASE","case9");const C=CASES[CASE]
const MESHMODE=get(ENV,"JOB_MESH","uniform")
const LIMITER=Symbol(get(ENV,"JOB_LIMITER","venkat_chord"));const KAPPA=parse(Float32,get(ENV,"JOB_KAPPA","0.05"))
const CFLMAX=parse(Float64,get(ENV,"JOB_CFLMAX","1e3"));const LINTOL=parse(Float64,get(ENV,"JOB_LINTOL","0.3"))
const VORTEX=parse(Float64,get(ENV,"JOB_VORTEX","0.3"));const LOAD_TOL=parse(Float64,get(ENV,"JOB_LOAD_TOL","1e-4"))
const NSTEPS=Tuple(parse.(Int,split(get(ENV,"JOB_NSTEPS","200,200,300"),',')))
const GROWTH=parse(Float64,get(ENV,"JOB_GROWTH","1.5"))
# JOB_WAKE_ASPECT: aspect-ratio cap of the marched mesh's first wake rows (empty: the wall spacing to the outlet)
const WAKE_ASPECT=(v=get(ENV,"JOB_WAKE_ASPECT","");isempty(v) ? nothing : parse(Float64,v))
const OUT=joinpath(HERE,"results",get(ENV,"JOB_TAG",CASE*"_"*Dates.format(now(UTC),"yyyymmdd_HHMMSS")));mkpath(OUT)
include(joinpath(REPO,"src","collision","lattice.jl"))
include(joinpath(REPO,"src","cmesh","cmesh_gen.jl"))
include(joinpath(REPO,"src","cmesh","cmesh_metrics.jl"))
include(joinpath(REPO,"apps","airfoil_web","src","mesh","transonic_mesh.jl"))
include(joinpath(REPO,"src","compressible","cmesh_solver_ka.jl"))
const M=CMeshSolverKA
const KA=KernelAbstractions
isfile(joinpath(HERE,"mesh_regular.jl"))&&include(joinpath(HERE,"mesh_regular.jl"))
const T_LOADED=time()

function job_mesh()
    dn1=.7/(C.re*sqrt((.026*C.re^(-1/7))/2))
    af=CMeshGen.read_airfoil_dat(joinpath(REFDIR,C.foil))
    kw=(;n_foil=384,n_wake=64,n_normal=112,dn1,alpha_deg=C.alpha,trip_upper=C.trip,trip_lower=C.trip,n_base=2,farfield_angle_deg=C.alpha)
    built=MESHMODE=="app_nested" ? _build_transonic_mesh(af;kw...,n_foil=parse(Int,get(ENV,"JOB_APP_NFOIL","384")),n_wake=parse(Int,get(ENV,"JOB_APP_NWAKE","96")),
              n_normal=parse(Int,get(ENV,"JOB_APP_NNORMAL","144")),n_base=4,mesh_refinement=:aplus_nested_refined,normal_collar=true,shock_layer=false) :
          MESHMODE=="uniform" ? _build_transonic_mesh(af;kw...,mesh_refinement=:aplus_uniform_quality,normal_collar=false,shock_layer=false) :
          MESHMODE=="regular" ? regular_transonic_mesh(af;n_foil=parse(Int,get(ENV,"JOB_NFOIL","1152")),n_wake=parse(Int,get(ENV,"JOB_NWAKE","192")),
              n_normal=parse(Int,get(ENV,"JOB_NNORMAL","128")),dn1,alpha_deg=C.alpha,te_ds=parse(Float64,get(ENV,"JOB_TE_DS","1e-3")),wake_aspect=WAKE_ASPECT) : error("unknown JOB_MESH $MESHMODE")
    m=built.mesh
    MESHMODE=="regular"&&m.strip!==nothing&&error("blunt trailing edge: the marched mesh is C+H (two blocks); the Newton march is single-block so far. Use JOB_MESH=app_nested.")
    (X=m.X,Y=m.Y,NIW=m.NIW,NIF=m.NIF,NI=m.NI,NJ=m.NJ)
end
function job_solver(nd)
    T=Float64
    met=CMeshMetrics.build_metrics(nd.X,nd.Y,nd.NIW,nd.NIF;trip_upper=C.trip,trip_lower=C.trip,trip_side=:wall_order,scalar_type=T)
    cx,cy,cz,qw,_,_=build_d3q39_static(T)
    s=M.build_sol_ka(KA.CPU(),met;drot=T(2),cxv=cx,cyv=cy,czv=cz,wv=qw,scalar_type=T)
    s.wall_flux=true;s.fullvisc=Int32(1)
    if LIMITER===:unlimited
        M.set_airfoil_muscl_ka!(s,nd.X,nd.Y;limiter=:venkat);M.newton_unlimited_reconstruction!(s)
    else
        M.set_airfoil_muscl_ka!(s,nd.X,nd.Y;limiter=LIMITER,smooth_coefficient=KAPPA)
    end
    M.set_freestream_ka!(s,C.mach,C.alpha);s.nu_lam=hypot(s.uxi,s.uyi)/C.re
    C.viscosity===:sutherland ? M.set_air_sutherland_ka!(s,C.temp) : M.set_air_constant_dynamic_ka!(s)
    M.set_sst_ka!(s;tu_inf=0.001,mu_t_ratio=0.1);M.applyBC_ka!(s,Int32(2));M.prepare_dt_ka!(s,.45f0)
    M.sst_step_ka!(s;corrected_wall_metric=true)
    s
end

function job()
    t=time();nodes=job_mesh();tmesh=time()-t
    @printf("%s: M %.3f, alpha %.2f deg, Re %.3g, trips %.2f c, %s viscosity; mesh %s %d x %d = %d cells (%.1f s); limiter %s kappa %.3g\n",
        C.label,C.mach,C.alpha,C.re,C.trip,C.viscosity,MESHMODE,nodes.NI,nodes.NJ,nodes.NI*nodes.NJ,tmesh,LIMITER,KAPPA);flush(stdout)
    serialize(joinpath(OUT,"mesh_nodes.jls"),nodes)
    r=M.newton_cold_run(nodes,job_solver;outdir=OUT,cflmax=(CFLMAX,CFLMAX,CFLMAX),lintol=LINTOL,maxit=60,growth=GROWTH,
        load_tol=(1e-3,3e-4,LOAD_TOL),window=(10,15,20),nsteps=NSTEPS,every=2,vortex_relax=VORTEX)
    s=r.s;g=s.g
    interior(a)=Array(a)[g+1:g+s.NI,g+1:g+s.NJ]
    rho=interior(s.rho);u=interior(s.ux);v=interior(s.uy);temp=interior(s.T)
    cs2=Float64(M._gas_cs2(Float64));pressure=cs2.*rho.*temp
    qinf=.5*s.rho_inf*(s.uxi^2+s.uyi^2);pinf=cs2*s.rho_inf*s.T_inf;gam=1+cs2/Float64(s.eint)
    vtk_grid(joinpath(OUT,"flow_fields"),nodes.X,nodes.Y) do vtk
        vtk["density",VTKCellData()]=rho;vtk["u",VTKCellData()]=u;vtk["v",VTKCellData()]=v
        vtk["temperature",VTKCellData()]=temp;vtk["pressure",VTKCellData()]=pressure
        vtk["Cp",VTKCellData()]=(pressure.-pinf)./qinf
        vtk["Mach",VTKCellData()]=hypot.(u,v)./sqrt.(gam.*cs2.*temp)
        vtk["eddy_viscosity_ratio",VTKCellData()]=interior(s.nut)./s.nu_lam
        w=M._AIRFOIL_MUSCL[s];vtk["limiter_factor",VTKCellData()]=Array(w.theta)[1:s.NI,1:s.NJ]
    end
    # surface pressure coefficient from the first cell (freestream pressure and dynamic pressure of the solver's own state)
    open(joinpath(OUT,"surface_cp.csv"),"w") do io
        println(io,"x,y,cp,surface")
        xs=[(nodes.X[i,1]+nodes.X[i+1,1])/2 for i in nodes.NIW+1:nodes.NIW+nodes.NIF];ile=argmin(xs)
        for (k,i) in enumerate(nodes.NIW+1:nodes.NIW+nodes.NIF)
            println(io,join(((nodes.X[i,1]+nodes.X[i+1,1])/2,(nodes.Y[i,1]+nodes.Y[i+1,1])/2,(pressure[i,1]-pinf)/qinf,k<=ile ? "lower" : "upper"),','))
        end
    end
    serialize(joinpath(OUT,"final_state.jls"),(;conditions=(Mach=C.mach,Re=C.re,alpha=C.alpha),gam_vortex=Float64(s.gam),
        fields=Dict(string(n)=>Array(getproperty(s,n)) for n in (:rho,:ux,:uy,:T,:tk,:tom,:nut,:tnl))))
    theta=Array(M._AIRFOIL_MUSCL[s].theta)[1:s.NI,1:s.NJ]
    sm=r.summary
    sm["job_total_seconds"]=time()-JOB_START;sm["fresh_mesh_seconds"]=tmesh
    sm["case"]=CASE;sm["label"]=C.label
    sm["conditions"]=Dict("foil"=>C.foil,"Mach"=>C.mach,"Re"=>C.re,"alpha_deg"=>C.alpha,"trip"=>C.trip,"viscosity"=>string(C.viscosity),"cells"=>nodes.NI*nodes.NJ,"NI"=>nodes.NI,"NJ"=>nodes.NJ)
    sm["settings"]=Dict("mesh"=>MESHMODE,"limiter"=>string(LIMITER),"kappa"=>Float64(KAPPA),"cflmax"=>CFLMAX,"lintol"=>LINTOL,"vortex_relax"=>VORTEX,"growth"=>GROWTH,"wake_aspect"=>WAKE_ASPECT===nothing ? 0.0 : WAKE_ASPECT)
    sm["limiter_cells_below_0.99"]=count(<(0.99),theta);sm["limiter_cells_below_0.5"]=count(<(0.5),theta)
    sm["vortex_circulation"]=Float64(s.gam);sm["gas_cs2"]=cs2;sm["threads"]=Threads.nthreads()
    open(io->TOML.print(io,sm;sorted=true),joinpath(OUT,"summary.toml"),"w")
    @printf("JOB DONE: total %.1fs  CL=%.6f CD=%.6f  six/cold=%s mass=%.1e  limiter<0.99 in %d cells\n",sm["job_total_seconds"],sm["final_CL"],sm["final_CD"],
        string(round.(sm["final_six_over_cold"];sigdigits=3)),sm["final_mass_imbalance"],sm["limiter_cells_below_0.99"])
    println("OUT ",OUT)
end
job()
