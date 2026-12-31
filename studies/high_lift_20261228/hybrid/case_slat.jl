# case_slat.jl <repo> <layout D|E|F> <out .jls> : GA(W)-1 with the 15 % slat (cases/gaw1_slat15/SOURCE.md), the mesh by the solver's own maker with its automatic settings; saves the solver's HybridBlocks and the outlines. env TURN: added to the slat's turn; FINE
filter!(p->p!="@v#.#",LOAD_PATH);include(joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav","PBCav.jl"));const P=PBCav;using DelimitedFiles,Serialization,Printf;ENV["FAIR"]="15"
include("case_gaw1.jl");@eval outline(x,y;tol,slack=ones(length(x)))=P.element_outline(x,y;tol,slack);include("slat_outlines.jl")
"The whole section, its flap retracted: Figure 3's table, with its thick trailing edge."
function whole();xu,zu=side("main_airfoil.csv","upper");xl,zl=side("main_airfoil.csv","lower");x=[reverse(xl);xu[2:end]];P.element_outline(x,[reverse(zl);zu[2:end]];tol=1e-4,slack=fair.(x,0.05));end
function main()
    L=Dict("D"=>(0.0,0.023,0.028),"E"=>(15.0,0.015,0.015),"F"=>(15.0,0.015,0.015))[ARGS[2]];s0=slat_outline();E=P.ElementMesh
    if ARGS[2]=="D";els=[whole()];else;m,f0=geometry();els=[m,P.in_slot(f0,P.trailing_edge(m),ARGS[2]=="E" ? 30.0 : 40.0,ARGS[2]=="E" ? 0.025 : 0.015,ARGS[2]=="E" ? 0.0 : 0.025)];end
    s=ahead_of(s0,els[1],L[1]+parse(Float64,get(ENV,"TURN","0")),L[2],L[3]);els=[[s];els];k=[E.frame(s,q)[2] for q in range(0,s.s[end];length=4001)];@printf("slat: length %.4f, edge %.5f thick, largest curvature %.0f, hollow %.1f\n",s.s[end],hypot((E.at(s,s.s[end]).-E.at(s,0.0))...),maximum(k),minimum(k))
    t=time();b=P.elements_mesh(els;label="gaw1_"*ARGS[2],fine=parse(Float64,get(ENV,"FINE","1")));m=P.build_faces(b);@printf("%d cells, %.1f s; largest face angle %.0f, smallest volume %.1e\n",m.nc,time()-t,maximum(m.theta),minimum(m.vol));for c in b.c;println("  ",c.label,": ",c.NIF," wall faces, ",c.NIW," x ",c.NS," behind the edge, ",c.NJ," rows");end
    @printf("  faces over 60 deg: %d, over 70: %d\n",count(>(60),m.theta),count(>(70),m.theta));for f in sortperm(m.theta;rev=true)[1:3];@printf("  %.0f deg at (%.4f, %.4f)\n",m.theta[f],m.xf[f],m.yf[f]);end;n=reduce(vcat,[[vec(permutedims(c.X));vec(permutedims(c.Xs))] for c in b.c]);v=reduce(vcat,[[vec(permutedims(c.Y));vec(permutedims(c.Ys))] for c in b.c])
serialize(ARGS[3],(;blocks=[(;c.X,c.Y,nw=c.NIW,c.Xs,c.Ys) for c in b.c],xn=[n;b.xn],yn=[v;b.yn],c=b.cells,far=b.far))          # the plain form of the study's meshes: read_mesh of mesh_in.jl gives the same HybridBlocks
end
Base.invokelatest(main)
