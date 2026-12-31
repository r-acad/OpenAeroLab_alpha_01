# edge.jl: the last tenth of the chord: thickness, slope of each side, for ac75g's section (point 1, no flap) and NACA 2412
push!(empty!(ARGS),"check","d=0.25");s=read(joinpath(@__DIR__,"scan.jl"),String);include_string(Main,replace(s,"\nmain()\n"=>"\n"),joinpath(@__DIR__,"scan.jl"))
let a=outline(vcat(zeros(NM),FLAP0)),n=naca4_airfoil(2412;n=801)
    for (m,x,y) in (("ac75g",a...),("2412",n.x,n.y));u,l=sides(x,y);println(m,"  max x ",maximum(x))
        for q in (.85,.9,.93,.95,.97,.98,.985,.99,.993,.996,.998,.999);h=2e-4;sl(e)=atand((lin(e...,q+h)-lin(e...,q-h))/2h);@printf("  x %.3f thickness %.5f slopes %+.2f %+.2f deg, angle between the sides %.2f\n",q,lin(u...,q)-lin(l...,q),sl(u),sl(l),sl(l)-sl(u));end;end
end
