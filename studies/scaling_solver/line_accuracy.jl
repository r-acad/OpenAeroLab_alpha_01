# Is the split line solver as good a preconditioner as the old one on the Fine mesh?  Same arguments as iteration_cost.jl up to <level>, then <steps>.
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src");include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"))
using TOML,Printf,KernelAbstractions,LinearAlgebra
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
eval(Meta.parse(match(r"(?s)const E=.*?C\[\"knobs\"\]\)\)",read(joinpath(@__DIR__,"iteration_cost.jl"),String)).match))
function case(level,solver,steps)
    BE=CUDABackend();k,src=P.read_knobs(merge(E,Dict("PB_LINE_SOLVER"=>solver)));P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="pbcav");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks)
    b=P.freeair_blocks(b);level<0 ? (b=P.coarsen_blocks(b)[1]) : (b=P.subdivide(b,level));m=P.to_backend(BE,P.build_faces(b;backend=CPU()));AirfoilLowSpeedNative.attach_graphs!(L_,CUDA)
    fs=P.FreeStream(;alpha=4.0);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE);st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);G=P.kutta_circulation(m,bc,cfg,fs;work=w)[1]
    P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G);tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"])
    c=P.steady_coarse_start!(st,m,b,bc,cfg,fs,pv;work=w,wall_cap=300.0,tol...);f=joinpath(@__DIR__,"results","steps_$(level)_$(solver).csv")
    open(io->P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=420.0,vortex=pv,max_steps=steps,history=io,work=w,tol...),f,"w")
    cw=w.cpl;nc=m.nc;println("== solver ",solver,", level ",level,", ",nc," cells, after ",steps," steps");solver=="pcr" || return
    for (what,fam) in (("wall-normal",w.fj),("along the wall",w.fi))
        P.line_tridiag!(fam,cw.Pu,m;backend=BE);r=copy(view(cw.R,1:nc));ln=Array(fam.ta);td=Array(fam.td);tc=Array(fam.tc);mar=1 .+(ln.+tc)./td
        set=CuArray(Int32.(1:fam.nlines));o(s)=(x=CUDA.zeros(Float64,nc);z=similar(x);P.line_solve_set!(x,z,r,set,fam,Int32(1);backend=BE,solver=s);x);a=o(:thomas);d(x)=norm(x-a)/norm(a)
        @printf("   momentum, lines %s: longest %d cells, smallest row margin %.1e, median %.1e; against Thomas: pcr %.1e, pcr_split %.1e\n",what,fam.maxlen,minimum(mar),sort(mar)[end÷2],d(o(:pcr)),d(o(:pcr_split)))
    end
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"accuracy of the line solvers");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("line accuracy"));for s in ("pcr","pcr_split");Base.invokelatest(case,parse(Int,ARGS[5]),s,parse(Int,ARGS[6]));end;finally;AirfoilGPULock.release!(H);end
