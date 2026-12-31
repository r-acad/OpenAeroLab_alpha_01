# sweep_m.jl <repo> <private root> <input.toml> <request.toml>: angles going up; each tries up to three starts, in the order of STARTS (Amendment 2 of PLAN.md), until one settles:
#   coarse: the flow on the coarser mesh, with the run's own model (not tried again once that flow has failed to settle); plain: the same with the plain model, the correction only on the full mesh;
#   before: the last settled flow, when it is at most BEFORE_MAX degrees away.
# The request: name (file name of a result without the angle), out (folder), foil, re, ncrit, separation (off, griffin2026 or a1,G,width), alpha = [...], trip = [...] ("" or "upper,lower" per angle).
# Two unsettled angles in a row end the sweep. Results as case_run.jl's, with the start, and the held decision; a run in which more than HELD_MAX cells ask for the other decision has not settled.
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));using TOML,Printf,KernelAbstractions,Serialization
const FIELDS=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","sweep_fields"));mkpath(FIELDS)      # the settled flows for pictures: cell centres, indices, velocities, Float32
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
let s=read(joinpath(@__DIR__,"..","stall_correction_20261227","case_run.jl"),String);for l in split(s,'\n');(startswith(l,"const TOP=") || startswith(l,"const E=")) && include_string(Main,String(l));end;end
const Q=TOML.parsefile(ARGS[4]);const WALL=parse(Float64,get(ENV,"TR_WALL","300"));const BE=CUDABackend()
const STARTS=split(get(ENV,"STARTS","coarse,plain,before"),',');const BEFORE_MAX=1.01;const HELD_MAX=73;const AGAIN=get(ENV,"AGAIN","0")=="1"      # AGAIN=1: a coarse start that failed at one angle is tried again at the next
function config(i;sep=Q["separation"])
    t=Q["trip"][i];e=merge(E,Dict("PB_ALPHA"=>string(Q["alpha"][i]),"PB_RE"=>Q["re"],"PB_SST_NCRIT"=>Q["ncrit"],"PB_FOIL"=>Q["foil"],"PB_SST_SEPARATION"=>sep),t=="" ? Dict{String,String}() : Dict("PB_SST_LAMINAR"=>t))
    k,src=P.read_knobs(e);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);k,src
end
function leg(i,m,b,how,last)                                                         # one angle from one start; nothing: that start is not to be had; `last` = (angle, snapshot, circulation, stations)
    k,_=config(i);al=Float64(Q["alpha"][i]);fs=P.FreeStream(;alpha=al);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE);st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"]);t0=time()
    if how!="before"
        cs=cfg;ws=w;if how=="plain";kp,_=config(i;sep="off");cs=P.freeair_config(kp;backend=BE);ws=P.pbwork(m,bc,cs);end
        G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G)
        q=P.steady_coarse_start!(st,m,b,bc,cs,fs,pv;work=ws,wall_cap=WALL*0.4,tol...);start=how;println("  ",how,": ",P.coarse_start_line(q));flush(stdout);q.used || return nothing
        how=="plain" && w.turb.tr!==nothing && Q["trip"][i]=="" && P.restart_transition!(w.turb.tr,ws.turb.tr.up.s,ws.turb.tr.lo.s;handed=true)
    else
        P._steady_restore!(st,last.snap[1]);G=last.G;P.set_farfield!(bc,m,fs,G;backend=BE);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G);start=@sprintf("%.2f",last.al)
        t=w.turb.tr;t===nothing || last.tr===nothing || Q["trip"][i]!="" || P.restart_transition!(t,last.tr...;handed=true)
    end
    way=NTuple{3,Float64}[];on=(s,r,l)->(t=w.turb.tr;t===nothing || (isempty(way) || way[end][2:3]!=P.transition_stations(t)) && push!(way,(Float64(r.step),P.transition_stations(t)...)))
    r=P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=WALL,vortex=pv,work=w,on_step=on,tol...);t=w.turb.tr
    @printf("CASE %s alpha %5.2f from %-7s %-10s %4d steps %6.1f s  CL %.6f CD %.6f CDp %.6f CM %.6f  restarts %d resets %d held from %d misfits %s\n",Q["name"],al,start,r.outcome,r.nstep,time()-t0,r.loads.CL,r.loads.CD,r.loads.CDp,r.loads.CM,r.steady.restarts,r.steady.resets,r.steady.held,r.steady.misfits)
    t===nothing || (println("  ",P.transition_line(t));println("  way ",join([@sprintf("%d:%.4f/%.4f",x...) for x in way],' ')));flush(stdout)
    d=Dict{String,Any}("outcome"=>string(r.outcome),"alpha"=>al,"cl"=>r.loads.CL,"cd"=>r.loads.CD,"cdp"=>r.loads.CDp,"cdf"=>r.loads.CDf,"cm"=>r.loads.CM,"steps"=>r.nstep,"seconds"=>time()-t0,"foil"=>basename(Q["foil"]),"re"=>Q["re"],"ncrit"=>Q["ncrit"],"trip"=>Q["trip"][i],
        "sst_separation"=>collect(cfg.sst_separation),"start"=>start,"held"=>r.steady.held,"misfits"=>collect(r.steady.misfits));t===nothing || (d["transition"]=P.transition_record(t))
    ok=r.outcome===:STEADY && r.steady.misfits[1]<=HELD_MAX;ok && serialize(joinpath(FIELDS,@sprintf("%s_%05.2f.jls",Q["name"],al)),(;x=Float32.(Array(m.xc)),y=Float32.(Array(m.yc)),ci=Array(m.ci),cj=Array(m.cj),u=Float32.(Array(P.lev(st.ux,1))),v=Float32.(Array(P.lev(st.uy,1))),cl=r.loads.CL,cd=r.loads.CD,alpha=al))
    (;ok,d,r,m,fs,keep=ok ? (al=al,snap=P._steady_snapshot(st,0.),G=pv.G,tr=t===nothing ? nothing : (t.up.s,t.lo.s)) : nothing)
end
function save(x)
    f=joinpath(Q["out"],@sprintf("%s_%05.2f.toml",Q["name"],x.d["alpha"]));P.write_surface_csv(f*".surface.csv",P.surface_distribution(x.r.lw,x.m,x.fs));open(io->(println(io,"step,steady,k,w,vortex,CL,CD");for h in x.r.hist;println(io,join((h.step,h.steady,h.steady_k,h.steady_w,h.Gamma_defect,h.CL,h.CD),','));end),f*".history.csv","w")
    open(io->TOML.print(io,x.d),f*".part","w");mv(f*".part",f;force=true)
end
function sweep()
    AirfoilLowSpeedNative.attach_graphs!(L_,CUDA);k,src=config(1);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(b);m=P.to_backend(BE,P.build_faces(b;backend=CPU()));last=nothing;bad=0;gone=Set{String}(Q["separation"]=="off" ? ["plain"] : String[])
    for i in eachindex(Q["alpha"])
        x=nothing;tries=String[]
        for how in STARTS
            how in gone && continue;how=="before" && (last===nothing || Q["alpha"][i]-last.al>BEFORE_MAX) && continue
            y=leg(i,m,b,how,last);push!(tries,how);y===nothing ? (AGAIN || push!(gone,how)) : (x=y);y!==nothing && y.ok && break
        end
        ok=x!==nothing && x.ok;x===nothing || (x.d["tries"]=tries;save(x));x===nothing && println("CASE ",Q["name"]," alpha ",Q["alpha"][i]," no start to be had, tried ",join(tries,' '))
        ok ? (last=x.keep;bad=0) : (bad+=1);bad>=2 && (println("two unsettled angles in a row: the sweep ends");break)
    end
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"stall test set, sweep "*Q["name"]);try;AirfoilGPULock.gate_wait(()->P.gpu_gate("stall test set"));Base.invokelatest(sweep);finally;AirfoilGPULock.release!(H);end
