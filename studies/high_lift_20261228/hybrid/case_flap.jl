# case_flap.jl <repo> <case_gaw1.jl|case_gaw30.jl> <deflection> <gap> <overlap> <out .jls> : a slotted flap, the mesh by the solver's own maker with its automatic settings, saved in the plain form of the study's meshes (env FAIR as for the study's mesh)
filter!(p->p!="@v#.#",LOAD_PATH);include(joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav","PBCav.jl"));const P=PBCav;const EM=P.ElementMesh;include(joinpath(@__DIR__,ARGS[2]))
@eval outline(x,y;tol,slack=ones(length(x)))=EM.element_outline(x,y;tol,slack)
function main()
    m0,f0=geometry();d,g,o=parse.(Float64,ARGS[3:5]);els=[m0,EM.in_slot(f0,EM.trailing_edge(m0),d,g,o)];t=time();b=P.elements_mesh(els;label=first(splitext(basename(ARGS[6]))));m=P.build_faces(b)
    @printf("%s: %d cells, %.1f s; largest face angle %.0f, faces over 60 deg %d, over 70 %d, smallest volume %.1e\n",basename(ARGS[6]),m.nc,time()-t,maximum(m.theta),count(>(60),m.theta),count(>(70),m.theta),minimum(m.vol))
    for c in b.c;println("  ",c.label,": ",c.NIF," wall faces, ",c.NIW," x ",c.NS," behind the edge, ",c.NJ," rows");end;for f in sortperm(m.theta;rev=true)[1:3];@printf("  %.0f deg at (%.4f, %.4f)\n",m.theta[f],m.xf[f],m.yf[f]);end
    n=reduce(vcat,[[vec(permutedims(c.X));vec(permutedims(c.Xs))] for c in b.c]);v=reduce(vcat,[[vec(permutedims(c.Y));vec(permutedims(c.Ys))] for c in b.c])
    serialize(ARGS[6],(;blocks=[(;c.X,c.Y,nw=c.NIW,c.Xs,c.Ys) for c in b.c],xn=[n;b.xn],yn=[v;b.yn],c=b.cells,far=b.far))
end
Base.invokelatest(main)
