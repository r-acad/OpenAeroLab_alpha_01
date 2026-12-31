# A blunt-trailing-edge transonic case through the two-block (C+H) Newton prototype (pair_newton.jl) on the marched
# C+H mesh. Private driver (14 Nov 2026). CPU, Float64. Fresh process, fresh mesh, cold start with mesh sequencing.
#   julia --startup-file=no --threads=16 --project=<repo>/src drive_ch.jl
# Environment: JOB_CASE (oat15a_2.5), JOB_KAPPA (0.2), JOB_CFLMAX (1e3), JOB_LINTOL (0.3), JOB_VORTEX (0.3),
#   JOB_NSTEPS (200,200,300), JOB_LOAD_TOL (1e-4), JOB_GROWTH (1.5), JOB_WAKE_ASPECT (200), JOB_LEVELS (4,2,1),
#   JOB_NFOIL (1152), JOB_NWAKE (192), JOB_NNORMAL (128), JOB_TE_DS (1e-3), JOB_TAG
const JOB_START=parse(Float64,get(ENV,"JOB_START_EPOCH",string(time())))
include(joinpath(@__DIR__,"ch_common.jl"))
env(k,d)=parse(typeof(d),get(ENV,k,string(d)))
const CASE=get(ENV,"JOB_CASE","oat15a_2.5");const C=CASES[CASE]
const KAPPA=env("JOB_KAPPA",0.2f0);const CFLMAX=env("JOB_CFLMAX",1e3);const LINTOL=env("JOB_LINTOL",0.3)
const VORTEX=env("JOB_VORTEX",0.3);const LOAD_TOL=env("JOB_LOAD_TOL",1e-4);const GROWTH=env("JOB_GROWTH",1.5)
const NSTEPS=Tuple(parse.(Int,split(get(ENV,"JOB_NSTEPS","200,200,300"),',')))
const LEVELS=Tuple(parse.(Int,split(get(ENV,"JOB_LEVELS","4,2,1"),',')))
const WAKE_ASPECT=env("JOB_WAKE_ASPECT",200.0)
const OUT=joinpath(CH,"results",get(ENV,"JOB_TAG",CASE*"_"*Dates.format(now(UTC),"yyyymmdd_HHMMSS")));mkpath(OUT)
const T_LOADED=time()

function job()
    t=time();nodes=case_mesh(C;n_foil=env("JOB_NFOIL",1152),n_wake=env("JOB_NWAKE",192),n_normal=env("JOB_NNORMAL",128),
        te_ds=env("JOB_TE_DS",1e-3),wake_aspect=WAKE_ASPECT);tmesh=time()-t
    st=nodes.strip;st===nothing&&error("sharp trailing edge: use transonic/drive_transonic.jl")
    cells=nodes.NI*nodes.NJ+st.NI*st.NJ
    @printf("%s: M %.3f, alpha %.2f deg, Re %.3g, trips %.2f c, %s viscosity; marched C+H mesh %d x %d + strip %d x %d = %d cells (%.1f s); limiter venkat_chord kappa %.3g\n",
        C.label,C.mach,C.alpha,C.re,C.trip,C.viscosity,nodes.NI,nodes.NJ,st.NI,st.NJ,cells,tmesh,KAPPA);flush(stdout)
    serialize(joinpath(OUT,"mesh_nodes.jls"),(X=nodes.X,Y=nodes.Y,NIW=nodes.NIW,NIF=nodes.NIF,NI=nodes.NI,NJ=nodes.NJ,strip=(X=st.X,Y=st.Y,NI=st.NI,NJ=st.NJ)))
    n=length(LEVELS);pick(v)=v[end-n+1:end]
    r=M.newton_pair_cold_run(nodes,nd->case_solver(C,nd;kappa=KAPPA),nd->case_solver(C,nd;kappa=KAPPA,trip=-1.0);levels=LEVELS,outdir=OUT,
        cflmax=ntuple(_->CFLMAX,n),lintol=LINTOL,maxit=60,growth=GROWTH,load_tol=pick((1e-3,3e-4,LOAD_TOL)),window=pick((10,15,20)),
        nsteps=pick(NSTEPS),every=2,vortex_relax=VORTEX)
    p=r.p;c=p.c;h=p.h;g=c.g
    interior(s,a)=Array(a)[g+1:g+s.NI,g+1:g+s.NJ]
    cs2=Float64(M._gas_cs2(Float64));qinf=.5*c.rho_inf*(c.uxi^2+c.uyi^2);pinf=cs2*c.rho_inf*c.T_inf;gam=1+cs2/Float64(c.eint)
    hn=M.newton_pair_strip_nodes(st)
    for (s,nd,name) in ((c,nodes,"flow_fields_C"),(h,hn,"flow_fields_strip"))
        rho=interior(s,s.rho);u=interior(s,s.ux);v=interior(s,s.uy);temp=interior(s,s.T);pr=cs2.*rho.*temp
        vtk_grid(joinpath(OUT,name),nd.X,nd.Y) do vtk
            vtk["density",VTKCellData()]=rho;vtk["u",VTKCellData()]=u;vtk["v",VTKCellData()]=v;vtk["temperature",VTKCellData()]=temp
            vtk["pressure",VTKCellData()]=pr;vtk["Cp",VTKCellData()]=(pr.-pinf)./qinf;vtk["Mach",VTKCellData()]=hypot.(u,v)./sqrt.(gam.*cs2.*temp)
            vtk["eddy_viscosity_ratio",VTKCellData()]=interior(s,s.nut)./s.nu_lam
            vtk["limiter_factor",VTKCellData()]=Array(M._AIRFOIL_MUSCL[s].theta)[1:s.NI,1:s.NJ]
        end
    end
    pressure=cs2.*interior(c,c.rho).*interior(c,c.T)
    open(joinpath(OUT,"surface_cp.csv"),"w") do io
        println(io,"x,y,cp,surface")
        xs=[(nodes.X[i,1]+nodes.X[i+1,1])/2 for i in nodes.NIW+1:nodes.NIW+nodes.NIF];ile=argmin(xs)
        for (k,i) in enumerate(nodes.NIW+1:nodes.NIW+nodes.NIF)
            println(io,join(((nodes.X[i,1]+nodes.X[i+1,1])/2,(nodes.Y[i,1]+nodes.Y[i+1,1])/2,(pressure[i,1]-pinf)/qinf,k<=ile ? "lower" : "upper"),','))
        end
    end
    fields(s)=Dict(string(n)=>Array(getproperty(s,n)) for n in (:rho,:ux,:uy,:T,:tk,:tom,:nut,:tnl))
    serialize(joinpath(OUT,"final_state.jls"),(;conditions=(Mach=C.mach,Re=C.re,alpha=C.alpha),gam_vortex=Float64(c.gam),fields=fields(c),fields_strip=fields(h)))
    thc=Array(M._AIRFOIL_MUSCL[c].theta)[1:c.NI,1:c.NJ];thh=Array(M._AIRFOIL_MUSCL[h].theta)[1:h.NI,1:h.NJ]
    sm=r.summary
    sm["job_total_seconds"]=time()-JOB_START;sm["fresh_mesh_seconds"]=tmesh;sm["case"]=CASE;sm["label"]=C.label
    sm["conditions"]=Dict("foil"=>C.foil,"Mach"=>C.mach,"Re"=>C.re,"alpha_deg"=>C.alpha,"trip"=>C.trip,"viscosity"=>string(C.viscosity),
        "cells"=>cells,"NI"=>nodes.NI,"NJ"=>nodes.NJ,"strip_NI"=>st.NI,"strip_NJ"=>st.NJ)
    sm["settings"]=Dict("mesh"=>"regular","topology"=>"C+H","limiter"=>"venkat_chord","kappa"=>Float64(KAPPA),"cflmax"=>CFLMAX,"lintol"=>LINTOL,
        "vortex_relax"=>VORTEX,"growth"=>GROWTH,"wake_aspect"=>WAKE_ASPECT)
    sm["limiter_cells_below_0.99"]=count(<(0.99),thc)+count(<(0.99),thh);sm["limiter_cells_below_0.5"]=count(<(0.5),thc)+count(<(0.5),thh)
    sm["vortex_circulation"]=Float64(c.gam);sm["gas_cs2"]=cs2;sm["threads"]=Threads.nthreads()
    open(io->TOML.print(io,sm;sorted=true),joinpath(OUT,"summary.toml"),"w")
    @printf("JOB DONE: total %.1fs  CL=%.6f CD=%.6f (base: CL %.6f CD %.6f)  six/cold=%s mass=%.1e  limiter<0.99 in %d cells\n",sm["job_total_seconds"],sm["final_CL"],sm["final_CD"],
        sm["base_CL"],sm["base_CD"],string(round.(sm["final_six_over_cold"];sigdigits=3)),sm["final_mass_imbalance"],sm["limiter_cells_below_0.99"])
    println("OUT ",OUT)
end
job()
