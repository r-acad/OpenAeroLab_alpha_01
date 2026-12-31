# unsteady_fields.jl: unsteady.jl with the flow kept every EVERY steps (default 25) for pictures (movie.jl): TEMP_DELETEABLE/unsteady/<name>.bin
# unsteady.jl <repo> <private root> <request.toml> <model> <from> <to> <dt> <T> [wall seconds]: does a run in real time (unsteady RANS, same model) give another lift near the stall than the steady run?
# The settled steady flow at angle <from> is given the angle <to> at t = 0 and marched in real time, backward Euler, step dt chords, for T chords; then the steady run at <to> from the same flow. results/unsteady/<name>.csv = t,CL,CD.
# The request gives foil, re, ncrit = 0 and the trips (first entry). The time march is first order, so a finding of unsteadiness needs a second step size.
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));using TOML,Printf,KernelAbstractions
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;using CUDA
const C=TOML.parsefile(joinpath(@__DIR__,"..","stall_correction_20261227","inputs","griffin.toml"))   # before E, which reads it: its place after E made all four runs of 28 Dec 18:11 stop at once
let s=read(joinpath(@__DIR__,"..","stall_correction_20261227","case_run.jl"),String);for l in split(s,'\n');(startswith(l,"const TOP=") || startswith(l,"const E=")) && include_string(Main,String(l));end;end
const Q=TOML.parsefile(ARGS[3]);const MODEL=ARGS[4];const A0,A1,DT,TEND=parse.(Float64,ARGS[5:8]);const WALL=length(ARGS)>8 ? parse(Float64,ARGS[9]) : 900.
const BE=CUDABackend();const NAME=@sprintf("%s_%s_%.2f_%.2f_dt%g",Q["name"],MODEL,A0,A1,DT);const OUT=joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","unsteady");mkpath(OUT);const EVERY=parse(Int,get(ENV,"EVERY","25"))
function head(io,m,al);x=Float64.(Array(m.xn));y=Float64.(Array(m.yn));c=Int32.(Array(m.cnode));f=Array(m.foil);a=Int32.(Array(m.bna)[f]);b=Int32.(Array(m.bnb)[f]);write(io,Int64[length(x),size(c,2),length(a)],[al],x,y,vec(c),a,b);end
function frame(io,s,x);write(io,[Float64(s.t),Float64(x.CL),Float64(x.CD)],Float32.(Array(P.lev(s.ux,2))),Float32.(Array(P.lev(s.uy,2))),Float32.(Array(P.lev(s.mut,2))));flush(io);end
function conf(al,dt,march)
    e=merge(E,Dict("PB_ALPHA"=>string(al),"PB_RE"=>Q["re"],"PB_SST_NCRIT"=>"0","PB_FOIL"=>Q["foil"],"PB_SST_SEPARATION"=>MODEL=="plain" ? "off" : MODEL=="griffin" ? "griffin2026" : MODEL,"PB_SST_LAMINAR"=>Q["trip"][1]));march=="time" && (e=merge(e,Dict("PB_MARCH"=>"time","PB_DT"=>string(dt))))
    k,src=P.read_knobs(e);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);k,src
end
function go()
    AirfoilLowSpeedNative.attach_graphs!(L_,CUDA);k,src=conf(A0,DT,"steady");b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(b);m=P.to_backend(BE,P.build_faces(b;backend=CPU()));tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"])
    vort(G)=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G)
    st=P.allocate_state(m;backend=BE);G0=nothing                             # up to A0 in steps of one degree: with the trips the start from the coarser mesh ran away at 13.87 (cw_plain, 28 Dec 15:35)
    for al in (A0-2,A0-1,A0);fs=P.FreeStream(;alpha=al);bc=P.freeair_bcset(m,fs;backend=BE);ki,_=conf(al,DT,"steady");cfg=P.freeair_config(ki;backend=BE);w=P.pbwork(m,bc,cfg)
        if G0===nothing;G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);pv=vort(G);P.steady_coarse_start!(st,m,b,bc,cfg,fs,pv;work=w,wall_cap=120.,tol...);else;pv=vort(G0);P.set_farfield!(bc,m,fs,G0;backend=BE);end
        r0=P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=300.,vortex=pv,work=w,tol...);@printf("CASE %s steady at %.2f: %s CL %.6f CD %.6f\n",NAME,al,r0.outcome,r0.loads.CL,r0.loads.CD);flush(stdout);G0=pv.G;r0.outcome in (:STEADY,"STEADY") || (println("CASE $NAME not settled at $al: stopped");return);end;snap=P._steady_snapshot(st,0.)
    fs=P.FreeStream(;alpha=A1);bc=P.freeair_bcset(m,fs;backend=BE);ks,_=conf(A1,DT,"steady");cs=P.freeair_config(ks;backend=BE);ws=P.pbwork(m,bc,cs);s2=P.allocate_state(m;backend=BE);P._steady_restore!(s2,snap[1]);P.set_farfield!(bc,m,fs,G0;backend=BE);rs=P.freeair_steady!(s2,m,bc,cs,fs;wall_cap=300.,vortex=vort(G0),work=ws,tol...)
    @printf("CASE %s steady at %.2f: %s CL %.6f CD %.6f\n",NAME,A1,rs.outcome,rs.loads.CL,rs.loads.CD);flush(stdout)
    kt,_=conf(A1,DT,"time");ct=P.freeair_config(kt;backend=BE);wt=P.pbwork(m,bc,ct);P._steady_restore!(st,snap[1]);st.t=0.;st.nstep=0;st.dt=DT;P.set_farfield!(bc,m,fs,G0;backend=BE);t0=time();n=Ref(0)
    println("  time march: turb_coupling ",ct.turb_coupling," mu_t ",ct.turb_mut," dt ",ct.dt);flush(stdout)
    fo=open(joinpath(OUT,NAME*".bin"),"w");head(fo,m,A1);frame(fo,(t=0.,ux=st.ux,uy=st.uy,mut=st.mut),(CL=rs.loads.CL,CD=rs.loads.CD))
    r=P.freeair_run!(st,m,bc,ct,fs;wall_cap=WALL,t_end=TEND,steady_tol=0.,vortex=vort(G0),work=wt,on_step=(s,x,l)->((n[]+=1)%EVERY==0 && frame(fo,s,x);n[]%50==0 && (@printf("   t %.3f dt %.2g CL %.5f CD %.5f  %.0f s\n",s.t,x.dt,x.CL,x.CD,time()-t0);flush(stdout))))
    close(fo);open(io->(println(io,"t,CL,CD");for h in r.hist;println(io,h.t,',',h.CL,',',h.CD);end),joinpath(OUT,NAME*".csv"),"w");H=[h for h in r.hist if h.t>=st.t-5];c=[h.CL for h in H];d=[h.CD for h in H]
    @printf("CASE %s in time to t %.2f (%d steps, %.0f s, %s): last CL %.6f CD %.6f; over the last 5 chords CL %.6f to %.6f, mean CD %.6f; against the steady run: lift %+.3f %%, drag %+.3f %%\n",NAME,st.t,r.nstep,time()-t0,r.outcome,c[end],d[end],minimum(c),maximum(c),sum(d)/length(d),100*(c[end]/rs.loads.CL-1),100*(d[end]/rs.loads.CD-1))
end
if get(ENV,"DRY","")=="1";for mc in ("steady","time");k,_=conf(A1,DT,mc);println(mc," ",[x=>k[x] for x in ("PB_MARCH","PB_DT","PB_SST_SEPARATION","PB_SST_LAMINAR","PB_RE")]);end;exit(0);end
const H=AirfoilLowSpeedNative.take_lock!(L_,"drag study, unsteady "*NAME);try;AirfoilGPULock.gate_wait(()->P.gpu_gate("drag study"));Base.invokelatest(go);finally;AirfoilGPULock.release!(H);end
