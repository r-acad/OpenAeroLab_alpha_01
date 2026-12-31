# Which error does a prototype preconditioner fail to reduce? Power iteration on e <- e - M^-1 A e for the compact block matrix of a cached
# probe state (state=<name>, from probe.jl), and where the dominant error sits. pcs=<names>, ecs=<ratios>, w=<sweep damping list>.
const EX=Dict{String,String}();for a in copy(ARGS);for k in ("ecs","pcs","state","w","its");startswith(a,k*"=") && (EX[k]=split(a,'=')[2];filter!(!=(a),ARGS));end;end
include("setup.jl");include("block5.jl")
function modes()
    l=build_levels(1)[1];m=l.m;bc=l.bc;w=l.w;st=l.st;d=open(deserialize,joinpath(OUT,"..","probe_"*EX["state"]*".jls"))
    foreach(f->copyto!(getfield(st,f),d[1][f]),P.STATE_FIELDS);P.set_farfield!(bc,m,FS,d[2];backend=BE);o=P.SteadyOptions();nc=m.nc
    for ec in parse.(Float64,split(get(EX,"ecs","1000"),':'))
        cfg=P.with_config(l.cfg;pseudo_ec=ec,pseudo_ev=o.ev,pseudo_dtmax=o.dtmax,mom_tol=0.3*d[3],theta_tol=o.theta_tol,turb_mut=:frozen,extrapolate=false)
        st.dt=o.dt_continuity;P.restore_level!(st);P.turb_update!(w,m,st,bc,cfg;level=2);P.assemble_momentum!(w,m,st,bc,cfg,st.t+st.dt)
        w.cpl===nothing && (w.cpl=P.CoupledWork(m,w,cfg));cw=w.cpl;P.cpl_freeze!(cw,w,m,st,bc,cfg,st.t+st.dt,true)
        A=block5(w,cw,m,bc,cfg);ni,nj,niw=l.b.NI,l.b.NJ,l.b.NIW;up=hypot.(st.ux[:,1,2],st.uy[:,1,2])
        scale=vcat(ones(2nc),ones(nc))
        for name in split(EX["pcs"],':'),om in parse.(Float64,split(get(EX,"w","1"),':'))
            p=split(name,'_');dirs=p[2];L=p[1][1]=='s' ? nothing : hierarchy(A,ni,nj,niw,dirs,[(2,2)];lin='l' in p[1]);F=[sweep(A,ni,nj,niw,q) for q in dirs]
            step(b)=if L===nothing;x=zeros(3nc);for f in F;x.+=om.*(f\(b.-A*x));end;x
                else x=zeros(3nc);for f in F;x.+=om.*(f\(b.-A*x));end;x.+=L[1].P*(L[2].smooth[1]\(L[1].R*(b.-A*x)));for f in reverse(F);x.+=om.*(f\(b.-A*x));end;x;end
            e=[sin(1.7k)+cos(.3k^1.1) for k in 1:3nc];r=0.0
            for k in 1:parse(Int,get(EX,"its","40"));e2=e.-step(A*e);r=norm(e2)/norm(e);e=e2./norm(e2);end
            q=[sum(abs2,e[k*nc+1:(k+1)*nc]) for k in 0:2];s=e[1:nc].^2 .+e[nc+1:2nc].^2 .+e[2nc+1:3nc].^2;c=partialsortperm(s,1:3;rev=true)
            js=[sum(s[(i-1)*nj+j] for i in 1:ni) for j in 1:nj];jt=partialsortperm(js,1:3;rev=true)
            osc(dir)=(num=0.0;den=0.0;for i in 1:ni-1,j in 1:nj-1;a=e[2nc+(i-1)*nj+j];b=dir==1 ? e[2nc+i*nj+j] : e[2nc+(i-1)*nj+j+1];num+=a*b;den+=(a*a+b*b)/2;end;num/den)
            note(@sprintf("Ec %g %-8s damp %.2f: growth %.4f  share u %.2f v %.2f p %.2f  p neighbour correlation i %.2f j %.2f",ec,name,om,r,q...,osc(1),osc(2)))
            for k in c;note(@sprintf("     cell i %d j %d x %.3f y %.4f share %.3f |u| %.3f vol %.2e",m.ci[k],m.cj[k],m.xc[k],m.yc[k],s[k],up[k],m.vol[k]));end
            note("     rows j with most of it: "*join((@sprintf("%d (%.2f)",j,js[j]) for j in jt),", "))
        end
    end
end
Base.invokelatest(modes)
