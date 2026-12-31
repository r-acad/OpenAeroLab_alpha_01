# check.jl: the scan's geometry and pressures against what is on file for ac75g iteration 62: the six flapped sections, and Airfoil Lab's low-speed solver (Fine mesh) at the required lift and +-0.25 deg
push!(empty!(ARGS),"check","iters=0","d=0.25");include("scan.jl")
low62=((-.5096,-.4100-0,0),)
for k in PTS;P=readdlm(joinpath(@__DIR__,"../../ac75_third_opinion/sections/g62/p$k.dat");skipstart=1);x,y=Float64.(P[:,1]),Float64.(P[:,2]);y[1]<y[end]&&(reverse!(x);reverse!(y))
    o=outline(zeros(NM));t=turn(o...,FLAP0[k],mid(o...));l=argmin(t[1]);te=((t[1][1]+t[1][end])/2,(t[2][1]+t[2][end])/2);c=hypot(te[1]-t[1][l],te[2]-t[2][l]);a=-atand(te[2]-t[2][l],te[1]-t[1][l])
    X=@. ((t[1]-t[1][l])*cosd(a)-(t[2]-t[2][l])*sind(a))/c;Y=@. ((t[1]-t[1][l])*sind(a)+(t[2]-t[2][l])*cosd(a))/c;s1,s2=sides(X,Y),sides(x,y)
    q=range(.002,.995;length=400);@printf("p%d section: largest distance to the one on file %.1e chord (turn %.3f deg)\n",k,maximum(max(abs(lin(s1[j]...,v)-lin(s2[j]...,v))) for j in 1:2,v in q),a);end
