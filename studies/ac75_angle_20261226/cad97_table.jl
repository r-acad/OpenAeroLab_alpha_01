# cad97_table.jl: the six positions of option C made 3 % thinner for the drawing at 500 mm chord, with the flap angles of set s6c (sections/s6c/cases.txt, last column) and the angles at which the low-speed solver gives the required lifts
# (read2.jl s6c 0.25, 31 December): cad_s6t/hydrofoil_C97_positions.csv, and the flapped sections as points in the drawing's own axes. Check: each drawn position, pitched by the table, against the section the solver was given, at its angle.
empty!(ARGS);include("model.jl");using Printf;const CD=get(ENV,"CADDIR","cad_s6t")
const FL=Dict(parse(Int,split(l)[1])=>parse(Float64,split(l)[8]) for l in eachline("sections/s6c/cases.txt"));const RE=[8.18,9.57,10.27,8.89,10.27,10.43]
const T2=read(`$(Base.julia_cmd()) --startup-file=no read2.jl s6c 0.25`,String);const HIT=Dict(parse(Int,m[1])=>(parse(Float64,m[2]),parse.(Float64,(m[3],m[4],m[5]))...,m[6]) for m in eachmatch(r"s6c p(\d) required lift \S+ at (\S+) deg .*?margin -0\.25: (\S+) .*?  0: (\S+) .*?\+0\.25: (\S+) \([^)]*\)  (\w+)",T2))
@assert length(HIT)==6 && all(v->v[5]=="HOLDS",values(HIT))
const P=[parse.(Float64,split(l)) for l in eachline("spline/s6t.dat") if occursin(r"^\s*-?\d",l)];x,y=first.(P),last.(P);sum(y[1:argmin(x)])/argmin(x)>sum(y[argmin(x):end])/(length(x)-argmin(x)+1) || (reverse!(x);reverse!(y))
rot(X,Y,a)=(c=cosd(a);s=sind(a);(X.*c.+Y.*s,Y.*c.-X.*s))                      # nose up by a
function off(A,B);w=0.;for i in 1:7:length(A[1]);p=(A[1][i],A[2][i]);b=Inf;for j in 1:length(B[1])-1;v=(B[1][j+1]-B[1][j],B[2][j+1]-B[2][j]);d=(p[1]-B[1][j],p[2]-B[2][j]);t=clamp((d[1]*v[1]+d[2]*v[2])/(v[1]^2+v[2]^2),0,1);b=min(b,hypot(d[1]-t*v[1],d[2]-t*v[2]));end;w=max(w,b);end;w;end
open(CD*"/hydrofoil_C97_positions.csv","w") do io;println(io,"condition,required lift,Reynolds number (million),lowest allowed Cp,flap angle (deg; + down),angle of the nose-to-tail line (deg),pitch of the section as drawn (deg),margin to the lowest allowed Cp,margin 0.25 deg lower,margin 0.25 deg higher")
    for k in 1:6;X,Y=turn(x,y,FL[k],mid(x,y));l=argmin(X);tx=(X[1]+X[end])/2-X[l];ty=(Y[1]+Y[end])/2-Y[l];h=HIT[k];b=h[1]-atand(-ty,tx)
        @printf(io,"%d,%.2f,%.2f,%.2f,%.3f,%.3f,%.3f,%.4f,%.4f,%.4f\n",k,CL0[k],RE[k],-SIG0[k],FL[k],h[1],b,h[3],h[2],h[4])
        open(CD*"/position_$(k)_points.dat","w") do f;println(f,"condition $k, mm, axes of hydrofoil_C97_section.stp, upper trailing edge - nose - lower trailing edge");foreach(i->@printf(f,"%.6f %.6f\n",500X[i],500Y[i]),1:4:length(X));end
        S=[parse.(Float64,split(l)) for l in eachline("sections/s6c/p$k.dat") if occursin(r"^\s*-?\d",l)];len=hypot(tx,ty);D=rot((X.-X[l])./len,(Y.-Y[l])./len,b);Q=rot(first.(S),last.(S),h[1])
        q0=(first(D[1])+last(D[1]),first(D[2])+last(D[2]))./2 .-(first(Q[1])+last(Q[1]),first(Q[2])+last(Q[2]))./2                              # trailing edges laid on each other
        e=off((D[1].-q0[1],D[2].-q0[2]),Q);@printf("position %d: largest distance between the drawn, pitched section and the one the solver was given %.4f mm at 500 mm\n",k,500e);@assert 500e<.05
    end;end
print(read(CD*"/hydrofoil_C97_positions.csv",String));t(a,b)=(s=sides(x,y);maximum(lin(s[1]...,q)-lin(s[2]...,q) for q in range(a,b,2001)));@printf("largest thickness %.4f of the chord\n",t(.05,.95))
