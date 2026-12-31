# naca_nasa.jl <repo> <model sa|sst> <mesh PB_MESH> <angle> : the NACA 0012 of NASA's Turbulence Modeling Resource (sharp, Re 6e6, turbulent from the nose), on the processor, in the solver's steady mode
using Printf;const R=ARGS[1];include(joinpath(R,"solvers","pbcav_s1030","src","pbcav","PBCav.jl"));using .PBCav;const P=PBCav
function main(model,mesh,al)
    e=Dict("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>joinpath(R,"solvers","pbcav_s1030","tools","naca0012_tmr_sharp_app1201.dat"),"PB_MESH"=>mesh,"PB_MESH_LE_DS"=>"0.0002","PB_MESH_TE_BASE"=>"0","PB_MARCH"=>"steady","PB_TURBULENCE"=>model,"PB_RE"=>"6e6","PB_STEADY_TOL"=>"1e-6","PB_TURB_STEADY_TOL"=>"1e-7",
        "PB_VORTEX"=>"point","PB_CPL_VISC_NONORTH"=>"jacobian","PB_TURB_OMEGA_BOUND"=>"0.2","PB_MESH_REMAP"=>"common","PB_MESH_REMAP_LAW"=>"128,1.12,5","PB_CPL_RESTART"=>"60","PB_CPL_MAXIT"=>"300","PB_TURB_STEP_RELAX"=>"0.5","PB_CPL_AU"=>"mesh","PB_ALPHA"=>string(al))
    model=="sa" || merge!(e,Dict("PB_SST_TU_INF"=>"0.00052","PB_SST_MUT_RATIO"=>"0.009"));for x in split(get(ENV,"XK",""),';');x=="" && continue;a,b=split(x,"=";limit=2);e[String(a)]=String(b);end
    k,src=P.read_knobs(e);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="n");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(b)
    m=P.build_faces(b);fs=P.FreeStream(;alpha=al);bc=P.freeair_bcset(m,fs);cfg=P.freeair_config(k);st=P.allocate_state(m);w=P.pbwork(m,bc,cfg);G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);pv=P.PointVortex(;relax=0.5,every=10,G)
    println(P.freeair_config_line(cfg,fs,k));t0=time();on=(s,r,l)->(r.step%20==0 && (@printf("  step %4d steady %.2e turb %.2e CL %.5f CD %.6f %.0f s\n",r.step,r.steady,r.steady_k,r.CL,r.CD,time()-t0);flush(stdout)))
    tol=(steady_tol=1e-6,turb_steady_tol=1e-7);println(P.coarse_start_line(P.steady_coarse_start!(st,m,b,bc,cfg,fs,pv;work=w,wall_cap=1500.0,tol...)));flush(stdout)
    r=P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=5400.0,vortex=pv,work=w,on_step=on,tol...)
    @printf("CASE %s mesh %s alpha %5.2f %6d cells %-10s %4d steps %6.0f s  CL %.5f CD %.6f CDp %.6f CDf %.6f\n",model,mesh,al,m.nc,r.outcome,r.nstep,time()-t0,r.loads.CL,r.loads.CD,r.loads.CDp,r.loads.CDf)
    P.write_surface_csv(joinpath(@__DIR__,"..","results","sa_naca0012",@sprintf("%s_%s_%+06.2f.surface.csv",model,split(mesh,',')[1],al)),P.surface_distribution(r.lw,m,fs))
end
main(ARGS[2],ARGS[3],parse(Float64,ARGS[4]))
