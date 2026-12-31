# t2.jl <repo> <private root> <mixed mesh .jls> <C mesh .jls>: the solver's faces of both meshes, and the pressure solver on each (processor): iterations of conjugate gradients to 1e-8, one cycle per iteration
ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);include(joinpath(ARGS[1],"apps","airfoil_web","src","lowspeed_native_loader.jl"));using Serialization,Printf,LinearAlgebra
const P=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030")).native
for x in split(get(ENV,"OVER",""),";");x=="" && continue;Core.eval(P,Meta.parse("const "*x));end
function op(m)                                                                         # the two-point Laplacian, zero at the far field
    I=Int[];J=Int[];V=Float64[];for f in 1:m.nf;a=Int(m.own[f]);b=Int(m.nei[f]);k=m.fa[f];append!(I,(a,b,a,b));append!(J,(b,a,a,b));append!(V,(-k,-k,k,k));end
    for q in m.dirichlet;c=Int(m.bown[q]);push!(I,c);push!(J,c);push!(V,m.ba[q]);end;P.hcsr_coo(I,J,V,m.nc,m.nc)
end
function solve(name,m,mk)
    A=op(m);t0=time();h=mk(A);t1=time()-t0;cx=sum(length(L.col) for L in h.levels)/length(h.levels[1].col)
    b=[sinpi(7m.xc[c])*m.vol[c]+1e-3*m.vol[c]*cospi(m.yc[c]) for c in 1:m.nc];x=zeros(m.nc);r=copy(b);z=zero(r);P.mg_vcycle!(z,h,r);p=copy(z);rz=dot(r,z);n=0;r0=norm(r);t0=time()
    while norm(r)>1e-8r0 && n<200;Ap=P.hmatvec(A,p);a=rz/dot(p,Ap);x.+=a.*p;r.-=a.*Ap;P.mg_vcycle!(z,h,r);rn=dot(r,z);p.=z.+(rn/rz).*p;rz=rn;n+=1;end
    @printf("%-10s %6d cells, %d levels (%s), entries x %.2f, build %.1f s: %d iterations, %.0f ms each, %d launches a cycle\n",name,m.nc,length(h),join([L.n for L in h.levels],' '),cx,t1,n,1e3(time()-t0)/n,h.launches/(n+1))
    println("           colours ",join([length(L.colours) for L in h.levels],' '),"; ",h.coarse_kind)
end
function main()
    g=deserialize(ARGS[3]);c=P.hybrid_cblock(g.X,g.Y,g.nw);nb=length(g.X);t0=time();b=P.HybridBlocks("mixed",[c],g.xn[nb+1:end],g.yn[nb+1:end],g.c,g.far);m=P.build_faces(b);@printf("faces in %.1f s\n",time()-t0)
    q(v,p)=sort(v)[round(Int,p*length(v))];@printf("mixed: %d cells; angle median %.1f, 99 %% %.1f, worst %.1f; j lines %d (longest %d), i lines %d (longest %d)\n",m.nc,q(m.theta,.5),q(m.theta,.99),maximum(m.theta),length(m.jl_ptr)-1,maximum(diff(m.jl_ptr)),length(m.il_ptr)-1,maximum(diff(m.il_ptr)))
    println("line colours j ",length.(P._line_colours(m,m.jl_ptr,m.jl_cell))," i ",length.(P._line_colours(m,m.il_ptr,m.il_cell)))
    ln(m)=[Int.(m.jl_cell[m.jl_ptr[l]:m.jl_ptr[l+1]-1]) for l in 1:length(m.jl_ptr)-1]
    solve("mixed",m,A->P.build_general_mg(A,ln(m)))
    d=deserialize(ARGS[4]);bc=P.freeair_blocks(P.hybrid_cblock(d.X,d.Y,d.NIW));mc=P.build_faces(bc);solve("C mesh",mc,A->P.build_schaffer_mg(A,ln(mc),mc.NIW));solve("C, general",mc,A->P.build_general_mg(A,ln(mc)))
end
Base.invokelatest(main)
