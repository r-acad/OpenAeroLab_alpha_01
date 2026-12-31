# same_mesh.jl <repo> <case_gaw1.jl|case_gaw30.jl> <deflection> <gap> <overlap> <study mesh .jls>: does the solver's mesh maker (mesh_elements.jl) give the study's mesh, node by node? (env FAIR as for the study's mesh)
include(joinpath(@__DIR__,ARGS[2]));const S_=joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav");include(joinpath(S_,"mesh_triangles.jl"));include(joinpath(S_,"mesh_elements.jl"));const EM=ElementMesh
@eval outline(x,y;tol,slack=ones(length(x)))=EM.element_outline(x,y;tol,slack)                      # the study's points, the solver's outline
function check()
    m,f0=geometry();d,g,o=parse.(Float64,ARGS[3:5]);f=EM.in_slot(f0,EM.trailing_edge(m),d,g,o);t=time();b,xn,yn,c,far=EM.elements_nodes([m,f]);@printf("%s: %d nodes, %d cells outside, %.1f s\n",ARGS[6],length(xn),length(c),time()-t)
    r=deserialize(ARGS[6]);w(a,b)=size(a)==size(b) ? (a==b ? "identical" : @sprintf("largest difference %.1e",maximum(abs.(a.-b)))) : "sizes $(size(a)) and $(size(b))"
    for k in 1:2;println("  block $k: ",w(b[k].X,r.blocks[k].X),", ",w(b[k].Y,r.blocks[k].Y),"; strip ",w(b[k].Xs,r.blocks[k].Xs),", ",w(b[k].Ys,r.blocks[k].Ys),"; wake columns ",b[k].nw==r.blocks[k].nw);end
    println("  nodes: ",w(xn,r.xn),", ",w(yn,r.yn),"; cells ",c==r.c,"; far edges ",far==r.far)
end
Base.invokelatest(check)
