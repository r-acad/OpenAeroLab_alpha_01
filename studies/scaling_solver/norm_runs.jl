# Whole steady runs with another error measure and stopping rule of the coupled linear solve (nothing of the solver is changed).
#   norm_runs.jl <repo> <private root> <input.toml> <foil> <mesh level> <alpha> <variants, comma separated> [wall cap, s] [start file]
#   variant: "norm=diag;eta=1e-2;theta_tol=...": norm orig (the residual over the cell volume) or diag (over the matrix diagonal: an error of velocity and pressure);
#   eta: the reduction asked for; pow: diag times volume^pow; the other names are SteadyOptions. The closing steps keep the solver's own rule.
src_=replace(read(joinpath(@__DIR__,"stop_runs.jl"),String),"\r\n"=>"\n");include_string(Main,src_[1:first(findfirst("function main()",src_))-1],joinpath(@__DIR__,"stop_runs.jl"))
using Serialization
const MODE=Ref((norm=:orig,eta=1e-10,pow=0.0));const RED=Float64[]
@eval P @kernel function _k_lab_weights!(Wt,a,d,vol,nc::Int32,pw::Float64);i=@index(Global);@inbounds begin;k=(i-1)÷nc;c=i-k*nc;s=pw==0.0 ? 1.0 : vol[c]^pw;Wt[i]=s/(k<2 ? a[c] : d[c]);end;end
@eval P function cpl_fgmres!(cw::CoupledWork,w,m::PBMesh,bc,cfg)
    M=$(Main).MODE[]
    if M.norm===:orig || cfg.theta_tol<5e-7;r=_cpl_fgmres!(cw,w,m,bc,cfg,cpl_apply!,cpl_precond!,cpl_dot);push!($(Main).RED,r.rest/r.r0);return r;end
    _launch!(_k_lab_weights!,cfg.backend,cw.N,cw.Wt,w.a,w.psys.diag,m.vol,Int32(m.nc),M.pow);pb_sync(cfg.backend)
    r=_cpl_fgmres!(cw,w,m,bc,with_config(cfg;cpl_eta=M.eta,cpl_abs=0.0),cpl_apply!,cpl_precond!,cpl_dot);push!($(Main).RED,r.rest/r.r0);r
end
function main()
    c=setup();pv=c.vortex(c.G);file=length(ARGS)>8 ? ARGS[9] : ""
    if isfile(file);x,g=deserialize(file);x=map(CuArray,x)
    else;q=P.steady_coarse_start!(c.st,c.m,c.b,c.bc,c.cfg,c.fs,pv;baffle=c.plan,work=c.w,wall_cap=600.0,c.tol...);say(P.coarse_start_line(q));x,g=P._steady_snapshot(c.st,pv.G);file=="" || serialize(file,(map(Array,x),g));end
    for v in split(ARGS[7],',')
        kv=Dict(Symbol(split(s,'=')[1])=>split(s,'=')[2] for s in split(v,';') if occursin('=',s));MODE[]=(norm=Symbol(pop!(kv,:norm,"orig")),eta=parse(Float64,pop!(kv,:eta,"1e-10")),pow=parse(Float64,pop!(kv,:pow,"0")));empty!(RED)
        T=Dict(zip(fieldnames(P.SteadyOptions),fieldtypes(P.SteadyOptions)));o=P.SteadyOptions(;(a=>T[a](parse(Float64,b)) for (a,b) in kv)...)
        P._steady_restore!(c.st,x);P.set_farfield!(c.bc,c.m,c.fs,g;backend=c.BE);r=P.freeair_steady!(c.st,c.m,c.bc,c.cfg,c.fs;opt=o,wall_cap=CAP,vortex=c.vortex(g),work=c.w,c.tol...)
        if isempty(r.hist);println(v,": ",r.outcome," ",r.refusal," ",r.tally);continue;end
        it=[h.linear_its for h in r.hist];rd=sort(RED)[max(1,length(RED)÷2)]
        @printf("%-56s %-11s %4d steps %6d iterations (%3.0f a step, last ten %3.0f) %6.1f s, refused %s, reduction %.0e, CL %.8f CD %.9f, residual %.1e\n",v,r.outcome,r.nstep,r.steady.krylov,sum(it)/length(it),sum(last(it,10))/min(10,length(it)),r.wall,isempty(r.tally) ? "0" : join(("$a $b" for (a,b) in r.tally)," "),rd,r.loads.CL,r.loads.CD,r.hist[end].steady);flush(stdout)
    end
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"error measure of the linear solver");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("error measure"));Base.invokelatest(main);finally;AirfoilGPULock.release!(H);end
