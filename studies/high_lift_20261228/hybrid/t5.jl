# t5.jl <repo> <private root> <mesh .jls of case_*.jl>: the solver's faces of a mesh of several elements: quality, lines, the pressure solver
ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);include(joinpath(ARGS[1],"apps","airfoil_web","src","lowspeed_native_loader.jl"));using Serialization,Printf,LinearAlgebra
const P=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030")).native
struct ElementBlock;X::Matrix{Float64};Y::Matrix{Float64};nw::Int;Xs::Matrix{Float64};Ys::Matrix{Float64};end
include("mesh_in.jl")
function main()
    t0=time();b=read_mesh(ARGS[3]);m=P.build_faces(b);@printf("faces in %.1f s: %d cells, %d faces, %d wall faces, %d base faces\n",time()-t0,m.nc,m.nf,length(m.foil),length(m.base));q(v,p)=sort(v)[max(1,round(Int,p*length(v)))]
    @printf("angle between the line of the centres and the face's normal: median %.1f, 99 %% %.1f, worst %.1f\n",q(m.theta,.5),q(m.theta,.99),maximum(m.theta));for f in sortperm(m.theta;rev=true)[1:8];@printf("  %.0f deg at (%.4f, %.4f), blocks %d %d\n",m.theta[f],m.xf[f],m.yf[f],m.cblk[m.own[f]],m.cblk[m.nei[f]]);end
    g=[max(m.vol[m.own[f]],m.vol[m.nei[f]])/min(m.vol[m.own[f]],m.vol[m.nei[f]]) for f in 1:m.nf];@printf("size ratio of neighbours: 99 %% %.2f, worst %.2f\n",q(g,.99),maximum(g));for f in sortperm(g;rev=true)[1:5];@printf("  %.1f at (%.4f, %.4f), blocks %d %d\n",g[f],m.xf[f],m.yf[f],m.cblk[m.own[f]],m.cblk[m.nei[f]]);end
    println("lines j ",length(m.jl_ptr)-1," (longest ",maximum(diff(m.jl_ptr)),"), i ",length(m.il_ptr)-1," (longest ",maximum(diff(m.il_ptr)),"); colours j ",length(P._line_colours(m,m.jl_ptr,m.jl_cell))," i ",length(P._line_colours(m,m.il_ptr,m.il_cell)))
    s=P.FaceSystem(m);for f in 1:m.nf;a=Int(m.own[f]);c=Int(m.nei[f]);k=m.fa[f];s.upper[f]=-k;s.lower[f]=-k;s.diag[a]+=k;s.diag[c]+=k;end;for k in m.dirichlet;s.diag[Int(m.bown[k])]+=m.ba[k];end
    t0=time();h=P.build_pressure_mg(s,m);t1=time()-t0;A=P.facesys_hcsr(s,m);r=[sinpi(7m.xc[c])*m.vol[c] for c in 1:m.nc];x=zero(r);z=zero(r);P.mg_vcycle!(z,h,r);p=copy(z);rz=dot(r,z);n=0;r0=norm(r)
    while norm(r)>1e-8r0 && n<200;Ap=P.hmatvec(A,p);a=rz/dot(p,Ap);x.+=a.*p;r.-=a.*Ap;P.mg_vcycle!(z,h,r);rn=dot(r,z);p.=z.+(rn/rz).*p;rz=rn;n+=1;end;@printf("pressure solver: %d levels, built in %.1f s, %d iterations, %d launches a cycle\n",length(h.levels),t1,n,h.launches/(n+1))
end
Base.invokelatest(main)
