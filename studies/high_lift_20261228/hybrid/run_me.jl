# run_me.jl <repo> <private root> <input.toml> <mesh .jls> <angle>,... : several elements on the mixed mesh, turbulent from the noses; the first angle from the lifting start, the next from the flow before.
# A flow continued at a new incidence starts with the full pseudo-time step (ramp0 1.0): with the small first step of a fresh start the jolt of the new far field is refused (29 Dec 2026)
# BACKEND=cpu|cuda, RE, WALL (s an angle), TAG, XK (further settings A=b;C=d), FROM (a .flow with its snapshot: the first angle from that flow, same mesh)
# LAM="u,l;u,l": per element the laminar part of its upper and lower side in shares of its own chord (default: turbulent from the noses)
# A1=0.355: DIAGNOSIS ONLY, the SST limiter's constant everywhere (0.31 in the model; a large value switches the limiter off), set in this process, not in the solver
const DEV=get(ENV,"BACKEND","cuda");ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));using TOML,Printf,KernelAbstractions,Serialization
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=DEV=="cuda");const P=L_.native;const C=TOML.parsefile(ARGS[3]);DEV=="cuda" && @eval using CUDA
let s=read(joinpath(@__DIR__,"..","..","stall_correction_20261227","case_run.jl"),String);for l in split(s,'\n');(startswith(l,"const TOP=") || startswith(l,"const E=")) && include_string(Main,String(l));end;end
struct ElementBlock;X::Matrix{Float64};Y::Matrix{Float64};nw::Int;Xs::Matrix{Float64};Ys::Matrix{Float64};end
include("mesh_in.jl");haskey(ENV,"A1") && (z=-parse(Float64,ENV["A1"]);@eval P @inline _a1(::Nothing,c)=$z);const BE=DEV=="cuda" ? CUDABackend() : CPU();const WALL=parse(Float64,get(ENV,"WALL","600"));const OUT=joinpath(@__DIR__,"..","results","hybrid");mkpath(OUT);const NAME=first(splitext(basename(ARGS[4])))*get(ENV,"TAG","")
function knobs(al)
    e=merge(E,Dict("PB_ALPHA"=>string(al),"PB_RE"=>get(ENV,"RE","2.2e6"),"PB_FOIL"=>joinpath(@__DIR__,"..","sections","n0012.dat"),"PB_SST_SEPARATION"=>"off"));DEV=="cuda" || (e["PB_BACKEND"]="cpu")
    for x in split(get(ENV,"XK",""),';');x=="" && continue;a,b=split(x,"=";limit=2);e[String(a)]=String(b);end;get(e,"PB_TURBULENCE","sst")=="sa" && isdefined(P,:_komega_cut_update!) && for q in ("PB_SST_TU_INF","PB_SST_MUT_RATIO","PB_WALL_OMEGA","PB_TURB_OMEGA_BOUND","PB_TURB_OMEGA_NONORTH","PB_SST_SEPARATION");delete!(e,q);end;k,src=P.read_knobs(e);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);k,src
end
"Pressure and friction force of each element: lift, drag, pressure drag."
function element_loads(lw,m,el,fs)
    w=Array(lw.walls)[1:lw.nwall];o=Array(m.bown)[w];fp=(Array(lw.fpx),Array(lw.fpy));fv=(Array(lw.fvx),Array(lw.fvy));q=0.5fs.rho*fs.U^2*fs.chord;c,s=cosd(fs.alpha),sind(fs.alpha)
    [(i=findall(x->x in e.cells,o);X=sum(fp[1][i])/q;Y=sum(fp[2][i])/q;V=sum(fv[1][i])/q;Z=sum(fv[2][i])/q;(CL=(Y+Z)*c-(X+V)*s,CD=(X+V)*c+(Y+Z)*s,CDp=X*c+Y*s)) for e in el]
end
"The turbulent share of every cell (0 in the laminar parts named by LAM) and what it covers."
function laminar_cells(b,el,wd,lim)
    v=ones(length(wd));for (e,c,q) in zip(el,b.c,split(ENV["LAM"],';'))
        xu,xl=parse.(Float64,split(q,','));f=c.NIW+1:c.NIW+c.NIF+1;X=c.X[f,1];Y=c.Y[f,1];t=((X[1]+X[end])/2,(Y[1]+Y[end])/2);n=argmax(hypot.(X.-t[1],Y.-t[2]));o=(X[n],Y[n]);L=hypot(t[1]-o[1],t[2]-o[2]);m=0
        for i in 1:c.NIF;x=(X[i]+X[i+1])/2;y=(Y[i]+Y[i+1])/2;z=((x-o[1])*(t[1]-o[1])+(y-o[2])*(t[2]-o[2]))/L^2;z<(i>=n ? xu : xl) || continue;m+=1;for j in 1:c.NJ;k=first(e.cells)-1+(c.NIW+i-1)*c.NJ+j;wd[k]<lim*L && (v[k]=0.);end;end
        @printf("  laminar: nose at (%.4f, %.4f), chord %.4f, %d of %d wall faces\n",o...,L,m,c.NIF)
    end;v
end
function main()
    DEV=="cuda" && AirfoilLowSpeedNative.attach_graphs!(L_,CUDA)
    b=read_mesh(ARGS[4]);mh=P.build_faces(b);el=P.mesh_elements(b);m=P.to_backend(BE,mh);G=nothing;pv=nothing;st=nothing;snap=nothing;Gs=0.;haskey(ENV,"FROM") && (f0=deserialize(ENV["FROM"]);snap=map(x->copyto!(P.KernelAbstractions.allocate(BE,eltype(x),length(x)),x),f0.snap);Gs=f0.G);for (n,e) in enumerate(el);@printf("element %d: chord %.4f, vortex at (%.4f, %.4f), edge pairs %s\n",n,e.chord,e.centre...,string(length(e.pairs)));end
    for (n,al) in enumerate(parse.(Float64,split(ARGS[5],',')))
        @label again
        k,_=knobs(al);fs=P.FreeStream(;alpha=al);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE);w=P.pbwork(m,bc,cfg);haskey(ENV,"LAM") && (v=laminar_cells(b,el,Array(w.turb.wdist),P.laminar_depth(cfg));w.turb.lam=copyto!(P.KernelAbstractions.allocate(BE,Float64,length(v)),v));tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"]);t0=time()
        st=P.allocate_state(m;backend=BE);if snap===nothing;G=P.elements_start!(st,m,el,bc,cfg,fs;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G=sum(G));println("  start: circulations ",round.(G;digits=4),", lift of the potential flow ",round(2sum(G);digits=3),@sprintf(", %.1f s",time()-t0));flush(stdout)
        else;P.elements_start!(st,m,el,bc,cfg,fs;work=w)   # first the potential flow, as on a fresh start: the general pressure solver keeps the coarse levels of the first operator it sees, and those of a turbulent flow can break it (29 Dec: first step refused)
            P._steady_restore!(st,snap);P.set_farfield!(bc,m,fs,Gs;backend=BE);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G=Gs);end
        it=Ref(0);cl=Float64[];cd=Float64[];on=(s,r,l)->(it[]+=r.linear_its;push!(cl,r.CL);push!(cd,r.CD);(DEV=="cpu" || r.step%100==0) && (@printf("  step %4d outer %d its %4d steady %.2e CL %.5f CD %.6f %.0f s\n",r.step,r.outer,r.linear_its,r.steady,r.CL,r.CD,time()-t0);flush(stdout)))
        r=P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=WALL,vortex=pv,work=w,on_step=on,opt=P.SteadyOptions(;ramp0=snap===nothing ? 0.05 : 1.0),tol...);h=max(1,length(cl)-99):length(cl);sp(v)=isempty(v) ? NaN : maximum(v[h])-minimum(v[h]);r.refusal=="" || println("  refused: ",r.refusal)
        @printf("CASE %s alpha %6.2f %6d cells %-11s %4d steps %6d linear %6.1f s  CL %.5f CD %.6f CDp %.6f CM %.5f  spread of the last 100 steps CL %.1e CD %.1e\n",NAME,al,m.nc,r.outcome,r.nstep,it[],time()-t0,r.loads.CL,r.loads.CD,r.loads.CDp,r.loads.CM,sp(cl),sp(cd))
        for (q,e) in enumerate(element_loads(r.lw,m,el,fs));@printf("  element %d: CL %.5f CD %.6f CDp %.6f\n",q,e.CL,e.CD,e.CDp);end;flush(stdout)
        if r.nstep==0;snap===nothing && (println("  no step taken: stopped");break);println("  the restart was refused: the same incidence again from a fresh start");snap=nothing;@goto again;end
        snap=P._steady_snapshot(st,0.)[1];Gs=pv.G;P.write_surface_csv(joinpath(OUT,@sprintf("%s_%+06.2f.surface.csv",NAME,al)),P.surface_distribution(r.lw,m,fs))
        serialize(joinpath(@__DIR__,"..","..","..","TEMP_DELETEABLE","hl_meshes",@sprintf("%s_%+06.2f.flow",NAME,al)),(;xn=Array(m.xn),yn=Array(m.yn),cnode=Array(m.cnode),u=Array(P.lev(st.ux,1)),v=Array(P.lev(st.uy,1)),p=Array(P.lev(st.p,1)),mut=Array(P.lev(st.mut,1)),alpha=al,cl=r.loads.CL,cd=r.loads.CD,outcome=r.outcome,snap=map(Array,snap),G=Gs))
    end
end
if DEV=="cuda";const H=AirfoilLowSpeedNative.take_lock!(L_,"several elements");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("several elements"));Base.invokelatest(main);finally;AirfoilGPULock.release!(H);end;else;Base.invokelatest(main);end
