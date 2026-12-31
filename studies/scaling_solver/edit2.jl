include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));f=joinpath(@__DIR__,"iteration_cost.jl")
rep(f,"    graph=(ms(()->P.cpl_apply!(cw.Y,x,cw,w,m,bc,cfg)),ms(()->P.cpl_precond!(z,cw.T2,cw,w,m,bc,cfg)))\n"=>"    gs=P._w7(cw)[:graphs];gt(k)=(g=only([v for (q,v) in gs if q[1]===k]);ms(()->CUDA.launch(g)));graph=(gt(:J),gt(:M))\n",
"    @printf(\"level %d,"=>"    let j=20;t=ms(()->P._cpl_cgs2!(cw,view(cw.Vb,:,j+1),j,BE),60);@printf(\"   orthogonalisation against %d vectors %.2f ms\\n\",j,t);end\n    @printf(\"level %d,")
