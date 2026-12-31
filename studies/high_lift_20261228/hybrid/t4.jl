# t4.jl <repo> <private root> <mixed mesh .jls>: the refresh of the general multigrid (processor): the operators, line factors and coarsest inverse after a refresh with other face couplings, against the same calculated on the host with the kept interpolation
ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);include(joinpath(ARGS[1],"apps","airfoil_web","src","lowspeed_native_loader.jl"));using Serialization,Printf,LinearAlgebra
const P=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030")).native
function sysof(m,g)
    s=P.FaceSystem(m);for f in 1:m.nf;a=Int(m.own[f]);b=Int(m.nei[f]);k=m.fa[f]*g(0.5(m.xc[a]+m.xc[b]),0.5(m.yc[a]+m.yc[b]));s.upper[f]=-k;s.lower[f]=-k;s.diag[a]+=k;s.diag[b]+=k;end
    for q in m.dirichlet;c=Int(m.bown[q]);s.diag[c]+=m.ba[q]*g(m.xc[c],m.yc[c]);end;s
end
rel(a,b)=isempty(a) ? 0.0 : maximum(abs,a.-b)/maximum(abs,b)
function main()
    g=deserialize(ARGS[3]);nb=length(g.X);m=P.build_faces(P.HybridBlocks("mixed",[P.hybrid_cblock(g.X,g.Y,g.nw)],g.xn[nb+1:end],g.yn[nb+1:end],g.c,g.far))
    g2(x,y)=1+0.9sin(3x)*cos(5y);s1=sysof(m,(x,y)->1.0);s2=sysof(m,g2);t0=time();h=P.build_pressure_mg(s1,m;plan=true);@printf("build with plan %.1f s\n",time()-t0)
    P.mg_refresh!(h,s1);h1=P.build_pressure_mg(s1,m);println("same system: ",join([@sprintf("%.1e/%.1e",rel(a.val,b.val),rel(a.lden,b.lden)) for (a,b) in zip(h.levels,h1.levels)],' '))
    t0=time();P.mg_refresh!(h,s2);t=time()-t0;A=P.facesys_hcsr(s2,m);out=String[]
    for (k,L) in enumerate(h.levels)
        e=rel(Array(L.val),A.val);d=[A.val[q] for r in 1:A.n for q in A.ptr[r]:A.ptr[r+1]-1 if A.col[q]==r]
        if k==1 || L.coarse===:dense;f=0.0;else;c=zeros(Int,A.n);for (i,s) in enumerate(L.colours),r in s;c[r]=i;end;f=rel(L.lden,[d[r]+0.5sum(abs(A.val[q]) for q in A.ptr[r]:A.ptr[r+1]-1 if A.col[q]!=r && c[A.col[q]]==c[r];init=0.0) for r in 1:A.n]);end
        push!(out,@sprintf("%.1e/%.1e",e,f));L.coarse===:dense && (push!(out,@sprintf("inverse %.1e",opnorm(Matrix(L.Minv)*P.hdense(A)-I,1)));break)
        p=P.HCSR(L.n,h.levels[k+1].n,Int.(L.Pptr),Int.(L.Pcol),Array(L.Pval));A=P.hsym_drop(P.hmul(P.hmul(P.htranspose(p),A),p))
    end
    println("other couplings: ",join(out,' '),@sprintf("; refresh %.2f s",t))
    A=P.facesys_hcsr(s2,m);b=[sinpi(7m.xc[c])*m.vol[c] for c in 1:m.nc];for (nm,hh) in (("refreshed",h),("built anew",P.build_pressure_mg(s2,m)))
        x=zeros(m.nc);r=copy(b);z=zero(r);P.mg_vcycle!(z,hh,r);p=copy(z);rz=dot(r,z);n=0;r0=norm(r);while norm(r)>1e-8r0 && n<200;Ap=P.hmatvec(A,p);a=rz/dot(p,Ap);x.+=a.*p;r.-=a.*Ap;P.mg_vcycle!(z,hh,r);rn=dot(r,z);p.=z.+(rn/rz).*p;rz=rn;n+=1;end;println(nm,": ",n," iterations")
    end
end
Base.invokelatest(main)
