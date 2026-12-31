# One frozen coupled system, solved with other estimates of the velocity's response to a pressure gradient in the pressure block (nothing of the solver is changed).
#   resp_lab.jl <repo> <private root> <input.toml> <foil> <mesh level> <alpha> <state file> <steps before> <variants, comma separated>
#   variant "au=0.95;d=simplec;ad=1;back=0;sw=1;av=a": au the momentum block's factor; d the response: simplec (the solver's), full (A d = V solved by line sweeps, its diagonal plus (1/ad-1) a);
#   av a (mean) or h (harmonic) on the faces; back 1: the velocity after the pressure from one more momentum sweep; sw momentum sweeps
src_=replace(read(joinpath(@__DIR__,"coarse_lab.jl"),String),"\r\n"=>"\n");include_string(Main,src_[1:first(findfirst("@kernel function _k_restrict!",src_))-1],joinpath(@__DIR__,"coarse_lab.jl"))
@kernel function _k_dsys!(dg,rhs,a,vol,f::Float64);c=@index(Global);@inbounds begin;dg[c]=a[c]*(1+f);rhs[c]=vol[c];end;end
@kernel function _k_dface!(Df,d,own,nei,fw,h::Int32);f=@index(Global);@inbounds begin;a=d[own[f]];b=d[nei[f]];w=fw[f];Df[f]=h==1 ? 1/(w/a+(1-w)/b) : w*a+(1-w)*b;end;end
@kernel function _k_dbface!(Db,d,bkind,bown);b=@index(Global);@inbounds Db[b]=P.is_pressure_bc(bkind[b]) ? d[bown[b]] : 0.0;end
@kernel function _k_pmul!(y,x,dc,k::Int32);c=@index(Global);@inbounds y[c]=k==1 ? dc[c]*x[c] : k==2 ? -x[c]/dc[c] : k==3 ? -dc[c]*x[c] : x[c];end
@kernel function _k_dsc!(ds,ex,a,at);c=@index(Global);@inbounds ds[c]=at[c]+a[c]-ex[c];end
@kernel function _k_blend!(z,y,t::Float64);c=@index(Global);@inbounds z[c]=(1-t)*z[c]+t*y[c];end
@kernel function _k_brhs!(y,r,vol,g);c=@index(Global);@inbounds y[c]=r[c]-vol[c]*g[c];end
@eval P @kernel function _k_lab_weights!(Wt,a,d,vol,nc::Int32,pw::Float64);i=@index(Global);@inbounds begin;k=(i-1)÷nc;c=i-k*nc;s=pw==0.0 ? 1.0 : vol[c]^pw;Wt[i]=s/(k<2 ? a[c] : d[c]);end;end
function main()
    c=setup();BE=c.BE;m=c.m;bc=c.bc;file=ARGS[7]
    if !isfile(file)
        pv=c.vortex(c.G);q=P.steady_coarse_start!(c.st,m,c.b,bc,c.cfg,c.fs,pv;baffle=c.plan,work=c.w,wall_cap=600.0,c.tol...);say(P.coarse_start_line(q));r=P.freeair_steady!(c.st,m,bc,c.cfg,c.fs;wall_cap=500.0,vortex=pv,max_steps=parse(Int,ARGS[8]),work=c.w,c.tol...)
        x,g=P._steady_snapshot(c.st,pv.G);serialize(file,(map(Array,x),g));say("state stored after $(r.nstep) steps, steady residual $(r.hist[end].steady)")
    end
    x,g=deserialize(file);P._steady_restore!(c.st,map(CuArray,x));P.set_farfield!(bc,m,c.fs,g;backend=BE);w=P.pbwork(m,bc,c.cfg)
    cfg=freeze(()->P.freeair_steady!(c.st,m,bc,c.cfg,c.fs;opt=P.SteadyOptions(;ramp0=1.0,ec0=20.0,anderson_start=0.0),wall_cap=400.0,vortex=c.vortex(g),max_steps=1,work=w,c.tol...))
    cw=w.cpl;nc=m.nc;R0=copy(cw.R);W0=copy(cw.Wt);go(f,n,a...)=P._launch!(f,BE,n,a...);d=similar(cw.Dc);dg=similar(d);rh=similar(d);tnew=c.st.t+c.st.dt;b1=similar(d);b2=similar(d);b3=similar(d);ex=similar(d);ds=similar(d);rh2=similar(d);sysd=P.FaceSystem(dg,w.msx.upper,w.msx.lower,rh)
    sweep!(y,s,n)=for _ in 1:n;P.line_gs_sweep!(y,s,m,w.fj,w.rw,w.zw,cfg.line_solver;backend=BE);P.line_gs_sweep!(y,s,m,w.fi,w.rw,w.zw,cfg.line_solver;backend=BE);end
    for v in split(ARGS[9],',')
        o=Dict(split(s,'=')[1]=>split(s,'=')[2] for s in split(v,';'));au=parse(Float64,get(o,"au","0.95"));cf=P.with_config(cfg;cpl_au=au,cpl_sweeps=parse(Int,get(o,"sw","1")),cpl_vcycles=parse(Int,get(o,"vc","1")),cpl_newton=get(o,"newton","1")=="1",convection=get(o,"conv","lu")=="lu" ? cfg.convection : :upwind,cpl_visc_nonorth=get(o,"visc","j")=="j" ? cfg.cpl_visc_nonorth : :deferred);back=parse(Int,get(o,"back","0"))
        P.with_speed_modes(cfg) do
            go(P._k_cpl_cell_pc!,nc,cw.pdiag,cw.Dc,w.a,w.at,m.vol,au)
            if get(o,"d","simplec")=="simplec";go(P._k_cpl_dpc_face!,m.nf,w.Df,w.a,w.at,m.vol,m.own,m.nei,m.fw,au);go(P._k_cpl_dpc_bface!,m.nb,w.Db,w.a,w.at,m.vol,bc.kind,m.bown,au)
            elseif o["d"]=="unit";fill!(cw.Dc,1.0);fill!(w.Df,1.0);fill!(w.Db,1.0)
            else
                copyto!(d,cw.Dc);ref=Array(d);go(_k_dsys!,nc,dg,rh,w.a,m.vol,1/parse(Float64,get(o,"ad","1"))-1);P.line_tridiag!(w.fj,sysd,m;backend=BE);P.line_tridiag!(w.fi,sysd,m;backend=BE);sweep!(d,sysd,parse(Int,get(o,"nd","60")));P.pb_sync(BE)
                D=Array(d);q=sort(D./ref);@printf("   response over the solver's estimate: least %.2g, median %.2g, 95 %% %.2g, largest %.2g\n",q[1],q[end÷2],q[(95length(q))÷100],q[end])
                copyto!(cw.Dc,d);go(_k_dface!,m.nf,w.Df,d,m.own,m.nei,m.fw,Int32(get(o,"av","a")=="h"));go(_k_dbface!,m.nb,w.Db,d,bc.kind,m.bown)
            end
            P.pb_sync(BE);P.assemble_pressure!(w,m,c.st,bc,cf,tnew;tbar=w.tbar);P.mg_update!(w,m,cf,true);P.line_tridiag!(w.fj,cw.Pu,m;backend=BE);P.line_tridiag!(w.fi,cw.Pu,m;backend=BE);cf.prec_precision===:f32 && P._cpl_f32_load!(cw,w,m,BE);P.pb_sync(BE)
            haskey(P._w7(cw),:graphs) && empty!(P._w7(cw)[:graphs])
            pcd=get(o,"pcd","0");th=parse(Float64,get(o,"th","1"));sysa=P.FaceSystem(w.a,w.msx.upper,w.msx.lower,rh2);P.fs_rowsum!(ex,sysa,m;backend=BE);go(_k_dsc!,nc,ds,ex,w.a,w.at)
            function pc(z,r,cw_,w_,m_,bc_,cfx)
                P.cpl_precond!(z,r,cw_,w_,m_,bc_,cfx)
                if pcd!="0"                                   # p = A_p applied to phi, A_p the momentum operator without its walls (row sum: the time term): ad = A (D phi)/V, da = D (A phi)/V
                    zp=P.cfield(z,3,nc);go(_k_pmul!,nc,b1,zp,cw.Dc,Int32(pcd=="ad" ? 1 : 0));fill!(b3,0.0);go(P._k_fs_resid!,nc,b2,b3,b1,ds,w.msx.upper,w.msx.lower,m.cface,m.own,m.nei,Int32(m.nf))
                    go(_k_pmul!,nc,b1,b2,m.vol,Int32(2));pcd=="da" && (go(_k_pmul!,nc,b2,b1,cw.Dc,Int32(1));copyto!(b1,b2));go(_k_blend!,nc,zp,b1,th);P.pb_sync(BE)
                end
                back==0 && return z
                for (k,gg,b) in ((1,cw.ggx,b1),(2,cw.ggy,b2));zk=P.cfield(z,k,nc);go(_k_brhs!,nc,b,P.cfield(cw.T2,k,nc),m.vol,gg);copyto!(b2===b ? cw.Pv.rhs : cw.Pu.rhs,b);y=k==1 ? rh : dg;copyto!(y,zk);sweep!(y,k==1 ? cw.Pu : cw.Pv,back);copyto!(zk,y);end
                P.pb_sync(BE);z
            end
            out=String[]
            for (nm,wt,eta,ab) in (("1e-1",:diag,1e-1,0.0),("1e-3",:diag,1e-3,0.0),("solver's rule",:orig,1e-10,cfg.cpl_abs))
                wt===:diag ? go(P._k_lab_weights!,cw.N,cw.Wt,w.a,w.psys.diag,m.vol,Int32(nc),0.0) : copyto!(cw.Wt,W0);copyto!(cw.R,R0);P.pb_sync(BE);t=time()
                r=P._cpl_fgmres!(cw,w,m,bc,P.with_config(cf;cpl_eta=eta,cpl_abs=ab,cpl_maxit=400),P.cpl_apply!,back==0 && pcd=="0" ? P.cpl_precond! : pc,P.cpl_dot);P.pb_sync(BE);push!(out,@sprintf("%s %3d%s (%.2f s)",nm,r.iters,r.converged ? "" : "+",time()-t))
            end
            @printf("%-40s %s\n",v,join(out,"   "));flush(stdout)
        end
    end
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"response to a pressure gradient");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("pressure response"));Base.invokelatest(main);finally;AirfoilGPULock.release!(H);end
