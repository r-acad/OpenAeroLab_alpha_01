# p1.jl: point 1's lowest pressures by stretch of the wall, for three panellings and with the points of the file itself
push!(empty!(ARGS),"check","d=0.25");s=read(joinpath(@__DIR__,"scan.jl"),String);include_string(Main,replace(s,"\nmain()\n"=>"\n"),joinpath(@__DIR__,"scan.jl"))
let z=vcat(zeros(NM),FLAP0),o=outline(z),t=turn(o...,FLAP0[1],mid(o...))
    @printf("points %d, trailing edge gap %.2e\n",length(t[1]),t[2][1]-t[2][end])
    for n in (160,200,240,280);af=repanel_airfoil(Airfoil("a",t[1],t[2]);npan=n)
        for a in (2.0,2.24,2.5);r=solve(af,a,RE[1]);b=r.upper;I=[i for i in eachindex(b.xc) if 0<=b.xc[i]<=1];cp=1 .-b.ue[I].^2;i=argmin(cp)
            @printf("%d panels a %.2f CL %.4f conv %s low %.4f at %.4f | %s\n",n,a,r.cl,r.provenance.converged,cp[i],b.xc[I][i],join([@sprintf("%.4f:%.3f",b.xc[I][j],cp[j]) for j in max(1,i-3):min(length(I),i+3)]," "));flush(stdout);end;end
end
