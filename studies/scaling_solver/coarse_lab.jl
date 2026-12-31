# One frozen coupled system of a steady run, solved with corrections from coarser meshes: iterations and time (nothing of the solver is changed).
#   coarse_lab.jl <repo> <private root> <input.toml> <foil> <mesh level> <alpha> <state file> <steps before> <coarser meshes> <variants>
#   variant "std" or "pre/post/k1[/k2...]": preconditioner before and after the correction (0 or 1), k iterations on each coarser mesh (the last level's k; the others recurse)
src_=replace(read(joinpath(@__DIR__,"stop_runs.jl"),String),"\r\n"=>"\n");include_string(Main,src_[1:first(findfirst("function main()",src_))-1],joinpath(@__DIR__,"stop_runs.jl"))
using Serialization
struct Frozen<:Exception;cfg;end
@eval P cpl_fgmres!(cw::CoupledWork,w,m::PBMesh,bc,cfg)=$(Main).HOLD[] ? throw($(Main).Frozen(cfg)) : _cpl_fgmres!(cw,w,m,bc,cfg,cpl_apply!,cpl_precond!,cpl_dot)
const HOLD=Ref(false)
freeze(f)=(HOLD[]=true;try;f();error("not frozen");catch e;e isa Frozen || rethrow();e.cfg;finally;HOLD[]=false;end)
@kernel function _k_restrict!(rc,r,chi,nc::Int32,nf::Int32);t=@index(Global);@inbounds begin;k=Int32((t-1)÷nc);C=Int32(t)-k*nc;s=0.0;for q in 1:4;c=chi[q,C];c>0 && (s+=r[c+k*nf]);end;rc[t]=s;end;end
@kernel function _k_prolong!(z,e,ix,wt,nf::Int32,nc::Int32);t=@index(Global);@inbounds begin;k=Int32((t-1)÷nf);c=Int32(t)-k*nf;s=0.0;for q in 1:4;s+=wt[q,c]*e[ix[q,c]+k*nc];end;z[t]+=s;end;end
@kernel function _k_sub3!(y,a,b);i=@index(Global);@inbounds y[i]=a[i]-b[i];end
"Children of every coarse cell, and the four coarse cells and weights of every fine one (linear in the index space of its block; extrapolation limited by `ex`)."
function transfer(BE,m,mc,ri,rj,rs;ex=1.0)
    blk=Array(m.cblk);ci=Array(m.ci);cj=Array(m.cj);chi=zeros(Int32,4,mc.nc);n=zeros(Int,mc.nc);ix=zeros(Int32,4,m.nc);wt=zeros(4,m.nc);at(c,r)=r==1 ? Float64(c) : (c+0.5)/2
    for c in 1:m.nc
        b=Int(blk[c]);ni=mc.blk_ni[b+1];nj=mc.blk_nj[b+1];s=b==0 ? rj : rs;C=P.cell_index(mc,b,cld(Int(ci[c]),ri),cld(Int(cj[c]),s));n[C]+=1;chi[n[C],C]=c
        x=at(ci[c],ri);y=at(cj[c],s);i0=clamp(floor(Int,x),1,max(ni-1,1));j0=clamp(floor(Int,y),1,max(nj-1,1));i1=min(i0+1,ni);j1=min(j0+1,nj);tx=clamp(ni>1 ? x-i0 : 0.0,-0.25ex,1+0.25ex);ty=clamp(nj>1 ? y-j0 : 0.0,-0.25ex,1+0.25ex)
        ix[:,c].=(P.cell_index(mc,b,i0,j0),P.cell_index(mc,b,i1,j0),P.cell_index(mc,b,i0,j1),P.cell_index(mc,b,i1,j1));wt[:,c].=((1-tx)*(1-ty),tx*(1-ty),(1-tx)*ty,tx*ty)
    end
    (chi=P._dev(BE,chi),ix=P._dev(BE,ix),wt=P._dev(BE,wt))
end
"The next coarser mesh with the state averaged over the children (volume weights) and its own frozen system."
function coarser(l)
    BE=l.BE;bk,ri,rj,rs=P.coarsen_blocks(l.b);kc=l.plan===nothing ? nothing : P.coarsen_cuts(collect(P.BaffleCut,l.plan.cuts),ri,rj);mc=P.to_backend(BE,P.build_faces(bk;backend=CPU(),baffle=kc));bcc=P.freeair_bcset(mc,l.fs;backend=BE);P.set_farfield!(bcc,mc,l.fs,l.g;backend=BE)
    T=transfer(BE,l.m,mc,ri,rj,rs);T0_=transfer(BE,l.m,mc,ri,rj,rs;ex=0.0);w=P.pbwork(mc,bcc,l.base);st=P.allocate_state(mc;backend=BE);V=Array(l.m.vol);chi=Array(T.chi);ok=l.state
    avg(A;lg=false)=[(s=0.0;v=0.0;for q in 1:4;c=chi[q,C];c>0 && (s+=V[c]*(lg ? log(max(A[c],1e-300)) : A[c]);v+=V[c]);end;lg ? exp(s/v) : s/v) for C in 1:mc.nc]
    f=(avg(ok.ux),avg(ok.uy),avg(ok.p));n=Ref(0);P.init_state!(st,mc,(x,y)->(n[]+=1;(f[1][n[]],f[2][n[]],f[3][n[]]));rho_l=l.base.rho_l,backend=BE);tk=(rk=avg(ok.rk;lg=true),rw=avg(ok.rw;lg=true),mut=avg(ok.mut;lg=true))
    for x in (:rk,:rw,:mut),L in 1:P.NTIME;copyto!(P.lev(getfield(st,x),L),CuArray(tk[x]));end
    P.project_start!(st,mc,bcc,l.base;work=w,bernoulli=false);st.dt=l.dt;cf=P.with_config(l.cfg;cpl_au=parse(Float64,get(ENV,"LAB_AUC","0.95")),pseudo_ec=l.cfg.pseudo_ec/2,pseudo_ev=l.cfg.pseudo_ev/4)
    P.with_speed_modes(cf) do;freeze(()->P.pimple_step!(st,mc,bcc,w,cf));end
    merge(l,(;b=bk,plan=kc===nothing ? nothing : (;cuts=kc),m=mc,bc=bcc,w,cfg=cf,T,T0_,state=merge((ux=f[1],uy=f[2],p=f[3]),tk)))
end
function main()
    c=setup();BE=c.BE;file=ARGS[7]
    if !isfile(file)
        pv=c.vortex(c.G);q=P.steady_coarse_start!(c.st,c.m,c.b,c.bc,c.cfg,c.fs,pv;baffle=c.plan,work=c.w,wall_cap=600.0,c.tol...);say(P.coarse_start_line(q));r=P.freeair_steady!(c.st,c.m,c.bc,c.cfg,c.fs;wall_cap=1300.0,vortex=pv,max_steps=parse(Int,ARGS[8]),work=c.w,c.tol...)
        x,g=P._steady_snapshot(c.st,pv.G);serialize(file,(map(Array,x),g));say("state stored after $(r.nstep) steps, steady residual $(r.hist[end].steady)")
    end
    x,g=deserialize(file);P._steady_restore!(c.st,map(CuArray,x));P.set_farfield!(c.bc,c.m,c.fs,g;backend=BE);w=P.pbwork(c.m,c.bc,c.cfg)
    cfg=freeze(()->P.freeair_steady!(c.st,c.m,c.bc,P.with_config(c.cfg;cpl_au=parse(Float64,get(ENV,"LAB_AU","0.95"))),c.fs;opt=P.SteadyOptions(;ramp0=1.0,ec0=20.0,anderson_start=0.0),wall_cap=400.0,vortex=c.vortex(g),max_steps=1,work=w,c.tol...))
    s=NamedTuple{P.STEADY_SNAP_FIELDS}(x);L=Any[(;BE,b=c.b,plan=c.plan,m=c.m,bc=c.bc,w,cfg,base=c.cfg,fs=c.fs,g,dt=c.st.dt,state=(ux=s.ux,uy=s.uy,p=s.p,rk=s.rk,rw=s.rw,mut=s.mut))]
    for _ in 1:parse(Int,ARGS[9]);push!(L,coarser(L[end]));say("coarser mesh $(L[end].m.nc) cells");end
    B=[(r=similar(l.w.cpl.R),z=similar(l.w.cpl.R),y=similar(l.w.cpl.R)) for l in L];R0=copy(w.cpl.R);go(f,l,n,a...)=P._launch!(f,BE,n,a...)
    function cycle(i,pre,post,ks,lin)                       # the preconditioner of level i
        l=L[i];(isempty(ks) || i==length(L)) && return P.cpl_precond!
        n=L[i+1];T=lin ? n.T : n.T0_;inner=cycle(i+1,pre,post,ks[2:end],lin)
        function (z,r,cw,w_,m,bc,cf)
            b=B[i];copyto!(b.r,r);N=cw.N
            pre==1 ? (P.cpl_precond!(z,cw.T2,cw,w_,m,bc,cf);P.cpl_apply!(cw.Y,z,cw,w_,m,bc,cf);go(P._k_cpl_wres1!,l,N,b.z,b.r,cw.Y)) : (fill!(z,0.0);copyto!(b.z,b.r))
            nw=n.w.cpl;go(_k_restrict!,l,nw.N,nw.R,b.z,T.chi,Int32(n.m.nc),Int32(m.nc));P.pb_sync(BE)
            P._cpl_fgmres!(nw,n.w,n.m,n.bc,P.with_config(n.cfg;cpl_eta=1e-3,cpl_abs=0.0,cpl_maxit=ks[1]),P.cpl_apply!,inner,P.cpl_dot)
            go(_k_prolong!,l,N,z,nw.dx,T.ix,T.wt,Int32(m.nc),Int32(n.m.nc))
            if post==1;P.cpl_apply!(cw.Y,z,cw,w_,m,bc,cf);go(P._k_cpl_wres1!,l,N,b.z,b.r,cw.Y);P.pb_sync(BE);copyto!(cw.T2,b.z);P.cpl_precond!(b.y,cw.T2,cw,w_,m,bc,cf);go(P._k_cpl_axpy!,l,N,z,1.0,b.y);end
            P.pb_sync(BE);z
        end
    end
    N_=Ref(0)
    function alternate(p,ks)                                # "aP/k[/k2]": iterations 2, 2+P, ... take the correction from the coarser mesh alone, the others the solver's preconditioner
        n=L[2];T=n.T;inner=length(ks)>1 && length(L)>2 ? cycle(2,1,1,ks[2:end],true) : P.cpl_precond!
        function (z,r,cw,w_,m,bc,cf)
            N_[]+=1;mod(N_[]-2,p)==0 || return P.cpl_precond!(z,r,cw,w_,m,bc,cf)
            nw=n.w.cpl;go(_k_restrict!,1,nw.N,nw.R,r,T.chi,Int32(n.m.nc),Int32(m.nc));P.pb_sync(BE)
            P._cpl_fgmres!(nw,n.w,n.m,n.bc,P.with_config(n.cfg;cpl_eta=1e-3,cpl_abs=0.0,cpl_maxit=ks[1]),P.cpl_apply!,inner,P.cpl_dot)
            fill!(z,0.0);go(_k_prolong!,1,cw.N,z,nw.dx,T.ix,T.wt,Int32(m.nc),Int32(n.m.nc));P.pb_sync(BE);z
        end
    end
    for v in split(ARGS[10],',')
        a=v=="std" ? Int[] : parse.(Int,split(strip(v,['a','c']),'/'));pc=v=="std" ? P.cpl_precond! : startswith(v,'a') ? alternate(a[1],a[2:end]) : cycle(1,a[1],a[2],a[3:end],!endswith(v,'c'));cw=w.cpl
        for k in 1:2                                        # the first one compiles, and captures the graphs
            copyto!(cw.R,R0);P.pb_sync(BE);N_[]=0;t=time();mx=k==1 ? 3 : 300;r=P.with_speed_modes(cfg) do;P._cpl_fgmres!(cw,w,c.m,c.bc,P.with_config(cfg;cpl_maxit=mx),P.cpl_apply!,pc,P.cpl_dot);end;P.pb_sync(BE);t=time()-t
            k==2 && (@printf("%-16s %3d iterations, %7.3f s, %6.1f ms an iteration, residual %.3e -> %.3e %s\n",v,r.iters,t,1000t/r.iters,r.r0,r.rest,r.converged ? "" : "NOT CONVERGED");flush(stdout))
        end
    end
end
@eval P @kernel function _k_cpl_wres1!(y,R,Yv);i=@index(Global);@inbounds y[i]=R[i]-Yv[i];end
const H=AirfoilLowSpeedNative.take_lock!(L_,"corrections from coarser meshes");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("coarse corrections"));Base.invokelatest(main);finally;AirfoilGPULock.release!(H);end
