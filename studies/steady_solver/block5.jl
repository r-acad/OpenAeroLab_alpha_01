# The compact coupled block matrix as a sparse matrix, and sparse prototypes of its approximate solvers (development only).
using SparseArrays,LinearAlgebra
"""The compact first-order block matrix of the frozen system in the unknowns (u, v, p) of all cells, after the row operation
r_c <- r_c + sum_f S.(interpolated r_u)/a_f, which turns the momentum interpolation's H into a u + V grad p. wide: keep the interpolated
cell pressure gradient of the momentum interpolation (a 9-point part); newton: the convection's derivative in the flux."""
function block5(w,cw,m,bc,cfg;wide=false,newton=true)
    nc=m.nc;I=Int[];J=Int[];V=Float64[];add(i,j,v)=(push!(I,i);push!(J,j);push!(V,v))
    a=w.a;up=w.msx.upper;lo=w.msx.lower;U(c)=c;VV(c)=nc+c;Q(c)=2nc+c
    for c in 1:nc;add(U(c),U(c),a[c]);add(VV(c),VV(c),a[c]);end
    Gi=[Tuple{Int,Float64,Float64}[] for _ in 1:nc]                 # V grad p of each cell: (cell, x, y)
    for f in 1:m.nf
        o=m.own[f];n=m.nei[f];q=m.fw[f];q1=1-q;sx=m.Sx[f];sy=m.Sy[f]
        add(U(o),U(n),up[f]);add(VV(o),VV(n),up[f]);add(U(n),U(o),lo[f]);add(VV(n),VV(o),lo[f])
        for (c,s) in ((o,1.0),(n,-1.0));push!(Gi[c],(o,s*q*sx,s*q*sy),(n,s*q1*sx,s*q1*sy));end
    end
    for b in 1:m.nb;o=m.bown[b];P.is_pressure_bc(bc.kind[b]) || push!(Gi[o],(o,m.bSx[b],m.bSy[b]));end
    for c in 1:nc,(k,x,y) in Gi[c];add(U(c),Q(k),x);add(VV(c),Q(k),y);end
    for f in 1:m.nf
        o=m.own[f];n=m.nei[f];q=m.fw[f];q1=1-q;sx=m.Sx[f];sy=m.Sy[f];ab=q*a[o]+q1*a[n];D=(q*m.vol[o]+q1*m.vol[n])/ab*m.fa[f]
        fl=[(U(o),q*a[o]*sx/ab),(VV(o),q*a[o]*sy/ab),(U(n),q1*a[n]*sx/ab),(VV(n),q1*a[n]*sy/ab),(Q(o),D),(Q(n),-D)]
        if wide;for (c,s) in ((o,q),(n,q1)),(k,x,y) in Gi[c];push!(fl,(Q(k),s*(x*sx+y*sy)/ab));end;end
        for (j,v) in fl
            add(Q(o),j,v);add(Q(n),j,-v)
            if newton && cfg.cpl_newton
                r=cfg.rho_l;add(U(o),j,r*v*cw.eox[f]);add(VV(o),j,r*v*cw.eoy[f]);add(U(n),j,-r*v*cw.enx[f]);add(VV(n),j,-r*v*cw.eny[f])
            end
        end
    end
    for b in 1:m.nb
        P.is_pressure_bc(bc.kind[b]) || continue
        o=m.bown[b];add(Q(o),U(o),m.bSx[b]);add(Q(o),VV(o),m.bSy[b]);add(Q(o),Q(o),m.ba[b]*m.vol[o]/a[o])
        wide && for (k,x,y) in Gi[o];add(Q(o),Q(k),(x*m.bSx[b]+y*m.bSy[b])/a[o]);end
    end
    cw.rref>0 && add(Q(cw.rref),Q(cw.rref),cw.kref)
    sparse(I,J,V,3nc,3nc)
end
"The row operation on a residual r (in place)."
function rowop!(r,w,m,bc)
    nc=m.nc;a=w.a
    for f in 1:m.nf
        o=m.own[f];n=m.nei[f];q=m.fw[f];q1=1-q;ab=q*a[o]+q1*a[n]
        v=((q*r[o]+q1*r[n])*m.Sx[f]+(q*r[nc+o]+q1*r[nc+n])*m.Sy[f])/ab;r[2nc+o]+=v;r[2nc+n]-=v
    end
    for b in 1:m.nb;P.is_pressure_bc(bc.kind[b]) || continue;o=m.bown[b];r[2nc+o]+=(r[o]*m.bSx[b]+r[nc+o]*m.bSy[b])/a[o];end
    r
end
# ---- sparse prototypes of a block multigrid: every level a structured C block with a 5-point pattern of 3 x 3 blocks --------------------
struct Lev;A;ni;nj;niw;smooth;P;R;end          # smooth: list of (factor, A-part) of the zebra sweeps; P: aggregation to the next level
"Line and colour of every cell (i-1)nj+j for lines along j (through the wake cut) or along i."
function lines(ni,nj,niw,dir)
    line=zeros(Int,ni*nj);col=zeros(Int,ni*nj);nif=ni-2niw
    for i in 1:ni,j in 1:nj
        c=(i-1)*nj+j
        if dir=='j'
            q=i<=niw+nif ? i : ni+1-i;line[c]=q;col[c]=i==niw+nif && nif>1 && iseven(nif) ? 3 : 1+mod(q,2)
        else
            line[c]=j;col[c]=1+mod(j,2)
        end
    end
    line,col
end
"One zebra sweep over the lines of `dir` as a triangular solve: in-line couplings and those to earlier colours are kept."
function sweep(A,ni,nj,niw,dir)
    n=ni*nj;line,col=lines(ni,nj,niw,dir);I,J,V=findnz(A);cell(k)=mod1(k,n)
    keep=[(a=cell(I[q]);b=cell(J[q]);(line[a]==line[b] && (dir=='j' || abs((a-1)÷nj-(b-1)÷nj)<=1)) || col[b]<col[a]) for q in eachindex(I)]
    lu(sparse(I[keep],J[keep],V[keep],3n,3n))
end
"Piecewise-constant aggregation by (ri, rj); wake columns keep their partner across the cut."
function aggregate(ni,nj,ri,rj)
    n=ni*nj;Ni=ni÷ri;Nj=cld(nj,rj);N=Ni*Nj;I=Int[];J=Int[]
    for i in 1:ni,j in 1:nj,k in 0:2
        push!(I,k*n+(i-1)*nj+j);push!(J,k*N+((i-1)÷ri)*Nj+(j-1)÷rj+1)
    end
    sparse(I,J,1.0,3n,3N),Ni,Nj
end
"Bilinear interpolation from the 2 x 2 aggregates in the index space of the block (linear extrapolation at its edges; along i only within a side)."
function bilinear(ni,nj)
    n=ni*nj;Ni=ni÷2;Nj=cld(nj,2);N=Ni*Nj;I=Int[];J=Int[];V=Float64[]
    w1(i,M)=(x=(i+0.5)/2;i0=clamp(floor(Int,x),1,max(M-1,1));M==1 ? ((1,1.0),(1,0.0)) : (t=clamp(x-i0,0.0,1.0);((i0,1-t),(i0+1,t))))
    for i in 1:ni,j in 1:nj,(a,p) in w1(i,Ni),(b,q) in w1(j,Nj),k in 0:2
        p*q==0 && continue;push!(I,k*n+(i-1)*nj+j);push!(J,k*N+(a-1)*Nj+b);push!(V,p*q)
    end
    sparse(I,J,V,3n,3N)
end
"Hierarchy: dirs = the sweeps of a level in order, e.g. \"ji\"; rs = the aggregation ratios of each level."
function hierarchy(A,ni,nj,niw,dirs,rs;lin=false,pscale=1.0)
    L=Lev[]
    for (ri,rj) in rs
        R_,Ni,Nj=aggregate(ni,nj,ri,rj);P_=lin ? bilinear(ni,nj) : R_;push!(L,Lev(A,ni,nj,niw,[sweep(A,ni,nj,niw,d) for d in dirs],P_,R_'))
        A=R_'*A*P_
        if pscale!=1;N=Ni*Nj;q=2N+1:3N;S_=blockdiag(spzeros(2N,2N),A[q,q]);A=A+(pscale-1)*S_;end
        niw=niw÷ri;ni=Ni;nj=Nj
    end
    push!(L,Lev(A,ni,nj,niw,Any[lu(A)],nothing,nothing));L
end
function cycle(L,q,b;post=true,om=1.0,gamma=1)
    l=L[q];l.P===nothing && return l.smooth[1]\b
    x=zeros(length(b))
    for F in l.smooth;x.+=F\(b.-l.A*x);end
    for _ in 1:(q+1==length(L) ? 1 : gamma);x.+=om.*(l.P*cycle(L,q+1,l.R*(b.-l.A*x);post,om,gamma));end
    post && for F in reverse(l.smooth);x.+=F\(b.-l.A*x);end
    x
end
"Names: s_<dirs> sweeps only; t_<dirs>_<r> two levels, r x r aggregates; v_<dirs> V-cycle of 2 x 2 aggregates; w_<dirs> its W-cycle; suffix 1 pre-smoothing only. Letters after the
first: l bilinear prolongation (constant restriction), h the coarse p-p block halved per level, n without the Newton term."
function make_pc(name,l,w,cw,bc,cfg)
    name[1]=='f' && return make_fact(name,l,w,cw,bc,cfg);name[1]=='x' && return make_sw(name,l,w,cw,bc,cfg)
    m=l.m;A=block5(w,cw,m,bc,cfg;newton=!occursin('n',split(name,'_')[1]));ni=l.b.NI;nj=l.b.NJ;niw=l.b.NIW;p=split(name,'_');dirs=p[2];post=!endswith(name,"_1")
    if p[1]=="lu5";F=lu(A);return (z,r,a...)->copyto!(z,F\rowop!(collect(r),w,m,bc));end
    rs=if p[1][1]=='s';Tuple{Int,Int}[];elseif p[1][1]=='t';r=parse(Int,p[3]);[(r,r)]
    else;R=Tuple{Int,Int}[];a,b,c=ni,nj,niw;while iseven(a) && iseven(c) && c>=8 && b>4;push!(R,(2,2));a÷=2;c÷=2;b=cld(b,2);end;R;end
    if p[1][1]=='s'
        F=[sweep(A,ni,nj,niw,d) for d in dirs]
        return (z,r,a...)->(b=rowop!(collect(r),w,m,bc);x=zeros(length(b));for f in F;x.+=f\(b.-A*x);end;copyto!(z,x))
    end
    L=hierarchy(A,ni,nj,niw,dirs,rs;lin=occursin('l',p[1]),pscale=occursin('h',p[1]) ? 0.5 : 1.0)
    (z,r,a...)->copyto!(z,cycle(L,1,rowop!(collect(r),w,m,bc);post,gamma=p[1][1]=='w' ? 2 : 1))
end
# ---- block factorisations of the compact matrix with exact sub-solves: what each Schur approximation can reach at best -------------------
"""f_<S>[_c]: u* = A^-1 r_u, p = S^-1 (r_c - B u*), u = u* - A^-1 G p (or, with _c, u* - D grad p, the installed cheap form).
S: ex exact; simplec the installed Schur operator; pcd V^-1 A_p L^-1; lsc L^-1 (B Q G -> B Q A Q G) L^-1 with Q = 1/V and L the compact
geometric Laplacian. lscw: the same with L = B Q G + C'."""
function make_fact(name,l,w,cw,bc,cfg)
    m=l.m;nc=m.nc;M=block5(w,cw,m,bc,cfg);p=split(name,'_');iu=1:2nc;ip=2nc+1:3nc
    A=M[iu,iu];G=M[iu,ip];B=M[ip,iu];C=M[ip,ip];FA=lu(A);Qv=spdiagm(vcat(1 ./m.vol,1 ./m.vol));k1=1/cfg.cpl_au-1
    "Two-point Laplacian with a face coefficient."
    function lap(df,db)
        I=Int[];J=Int[];V=Float64[];add(i,j,v)=(push!(I,i);push!(J,j);push!(V,v))
        for f in 1:m.nf;o=m.own[f];n=m.nei[f];d=df(f)*m.fa[f];add(o,o,d);add(n,n,d);add(o,n,-d);add(n,o,-d);end
        for b in 1:m.nb;P.is_pressure_bc(bc.kind[b]) && add(Int(m.bown[b]),Int(m.bown[b]),db(b)*m.ba[b]);end
        sparse(I,J,V,nc,nc)
    end
    S=if p[2]=="ex";F=lu(C-sparse(B*(FA\Matrix(G))));r->F\r
    elseif p[2]=="simplec";F=lu(lap(f->w.Df[f],b->w.Db[b]));r->F\r
    elseif p[2]=="pcd"
        F=lu(lap(f->1.0,b->1.0));Ap=spdiagm(w.at)
        I=Int[];J=Int[];V=Float64[];for f in 1:m.nf;o=m.own[f];n=m.nei[f];append!(I,(o,o,n,n));append!(J,(o,n,n,o));append!(V,(-w.msx.upper[f],w.msx.upper[f],-w.msx.lower[f],w.msx.lower[f]));end
        Ap=Ap+sparse(I,J,V,nc,nc);r->(Ap*(F\r))./m.vol
    else
        L=p[2]=="lscw" ? B*Qv*G+lap(f->1.0,b->1.0)-lap(f->1.0,b->1.0) : lap(f->1.0,b->1.0)
        p[2]=="lscw" && (L=L+0.25*lap(f->1.0,b->1.0))
        F=lu(L);K=B*Qv*A*Qv*G;p[2]=="lsc" || p[2]=="lscw" ? (r->F\(K*(F\r))) : error(name)
    end
    cheap=length(p)>2 && p[3]=="c";Dc=vcat(cw.Dc,cw.Dc)./vcat(m.vol,m.vol)
    (z,r,a...)->(b=rowop!(collect(r),w,m,bc);us=FA\b[iu];q=S(b[ip].-B*us);u=cheap ? us.-Dc.*(G*q) : us.-FA\(G*q);copyto!(z,vcat(u,q)))
end
"Line sweeps with a momentum-only i-line pass: j coupled zebra lines along j, m momentum-only zebra lines along i, d j-lines in downstream order."
function sweep2(A,ni,nj,niw,ch)
    n=ni*nj
    ch=='j' && return sweep(A,ni,nj,niw,'j')
    if ch=='m'
        F=sweep(blockdiag(A[1:2n,1:2n],sparse(1.0I,n,n)),ni,nj,niw,'i');return b->(x=F\vcat(b[1:2n],zeros(n));x)
    end
    I,J,V=findnz(A);cell(k)=mod1(k,n);nif=ni-2niw        # d: both wake/foil sides marched from the leading edge outwards
    pos(c)=(i=(c-1)÷nj+1;q=abs(i-(ni+1)/2);q)
    keep=[(a=cell(I[q]);b=cell(J[q]);pos(b)<=pos(a)) for q in eachindex(I)]
    lu(sparse(I[keep],J[keep],V[keep],3n,3n))
end
sol(F::Function,b)=F(b);sol(F,b)=F\b
"x_<dirs>[_<r>]: sweeps of sweep2 in order, then (with r) an exact coarse grid of r x r aggregates and the sweeps reversed."
function make_sw(name,l,w,cw,bc,cfg)
    m=l.m;A=block5(w,cw,m,bc,cfg);ni,nj,niw=l.b.NI,l.b.NJ,l.b.NIW;p=split(name,'_');F=[sweep2(A,ni,nj,niw,c) for c in p[2]]
    if length(p)>2;r=parse(Int,p[3]);R,_,_=aggregate(ni,nj,r,r);Pr=occursin('l',p[1]) ? bilinear(ni,nj) : R;Fc=lu(R'*A*Pr);end
    (z,r,a...)->(b=rowop!(collect(r),w,m,bc);x=zeros(length(b));for f in F;x.+=sol(f,b.-A*x);end;
        if length(p)>2;x.+=Pr*(Fc\(R'*(b.-A*x)));for f in reverse(F);x.+=sol(f,b.-A*x);end;end;copyto!(z,x))
end
