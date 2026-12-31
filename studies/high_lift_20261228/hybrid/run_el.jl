# run_el.jl <repo> <private root> <input.toml> <mesh .jls> <angle>,... : several elements with the solver's own sweep (elements_sweep), on the card; turbulent from the noses
# RE, WALL (s an angle), TAG, XK (further settings A=b;C=d); writes a line CASE per angle, the surface file and the flow (as run_me.jl)
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));using TOML,Printf,KernelAbstractions,Serialization
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
let s=read(joinpath(@__DIR__,"..","..","stall_correction_20261227","case_run.jl"),String);for l in split(s,'\n');(startswith(l,"const TOP=") || startswith(l,"const E=")) && include_string(Main,String(l));end;end
struct ElementBlock;X::Matrix{Float64};Y::Matrix{Float64};nw::Int;Xs::Matrix{Float64};Ys::Matrix{Float64};end
include("mesh_in.jl");const OUT=joinpath(@__DIR__,"..","results","hybrid");mkpath(OUT);const NAME=first(splitext(basename(ARGS[4])))*get(ENV,"TAG","")
function knobs()
    e=merge(E,Dict("PB_ALPHA"=>"0","PB_RE"=>get(ENV,"RE","2.2e6"),"PB_FOIL"=>joinpath(@__DIR__,"..","sections","n0012.dat"),"PB_SST_SEPARATION"=>"off","PB_WALL_CAP"=>get(ENV,"WALL","600")))
    for x in split(get(ENV,"XK",""),';');x=="" && continue;a,b=split(x,"=";limit=2);e[String(a)]=String(b);end
    get(e,"PB_TURBULENCE","sst")=="sa" && for q in ("PB_SST_TU_INF","PB_SST_MUT_RATIO","PB_WALL_OMEGA","PB_TURB_OMEGA_BOUND","PB_TURB_OMEGA_NONORTH","PB_SST_SEPARATION");delete!(e,q);end
    k,src=P.read_knobs(e);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);k
end
function main()
    AirfoilLowSpeedNative.attach_graphs!(L_,CUDA);b=read_mesh(ARGS[4]);cl=Float64[];cd=Float64[];t0=Ref(time());sp(v)=isempty(v) ? NaN : (w=v[max(1,end-99):end];maximum(w)-minimum(w))
    step(al,r,l)=(r.step==1 && (empty!(cl);empty!(cd);t0[]=time());push!(cl,r.CL);push!(cd,r.CD);r.step%100==0 && (@printf("  step %4d outer %d its %4d steady %.2e CL %.5f CD %.6f %.0f s\n",r.step,r.outer,r.linear_its,r.steady,r.CL,r.CD,time()-t0[]);flush(stdout)))
    function point(p,s)
        @printf("CASE %s alpha %6.2f %6d cells %-11s %4d steps %6d linear %6.1f s  CL %.5f CD %.6f CDp %.6f CM %.5f  spread of the last 100 steps CL %.1e CD %.1e  from the %s flow\n",NAME,p.alpha,s.mesh.nc,p.outcome,p.nstep,p.linear,p.wall,p.loads.CL,p.loads.CD,p.loads.CDp,p.loads.CM,sp(cl),sp(cd),p.start)
        for (q,e) in enumerate(p.elements);@printf("  element %d: CL %.5f CD %.6f CDp %.6f\n",q,e.CL,e.CD,e.CDp);end;flush(stdout);m=s.mesh;st=s.state
        P.write_surface_csv(joinpath(OUT,@sprintf("%s_%+06.2f.surface.csv",NAME,p.alpha)),P.surface_distribution(s.lw,m,s.fs))
        serialize(joinpath(@__DIR__,"..","..","..","TEMP_DELETEABLE","hl_meshes",@sprintf("%s_%+06.2f.flow",NAME,p.alpha)),(;xn=Array(m.xn),yn=Array(m.yn),cnode=Array(m.cnode),u=Array(P.lev(st.ux,1)),v=Array(P.lev(st.uy,1)),p=Array(P.lev(st.p,1)),mut=Array(P.lev(st.mut,1)),alpha=p.alpha,cl=p.loads.CL,cd=p.loads.CD,outcome=p.outcome,snap=map(Array,P._steady_snapshot(st,0.)[1]),G=p.G))
    end
    r=P.elements_sweep(b,knobs(),parse.(Float64,split(ARGS[5],','));backend=CUDABackend(),on_step=step,on_point=point)
    for p in r;p.outcome===:NOT_REACHED && println("NOT REACHED ",NAME," alpha ",p.alpha,": ",p.refusal);end
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"several elements");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("several elements"));Base.invokelatest(main);finally;AirfoilGPULock.release!(H);end
