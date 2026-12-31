# slat_outlines.jl: the outlines of GA(W)-1 with slat and flap for the solver's own mesh maker (P.ElementMesh); needs P and geometry() of case_gaw1.jl with the solver's element_outline
const GS=joinpath(@__DIR__,"..","cases","gaw1_slat15")
"Natural cubic spline through points (chord length t): point and direction at t."
function through(p);x=first.(p);y=last.(p);t=[0;cumsum(hypot.(diff(x),diff(y)))];o=P.ElementMesh.ElementOutline(t,P.ElementMesh._reinsch(t,x,0.0,ones(length(t)))[1],y,P.ElementMesh._reinsch(t,x,0.0,ones(length(t)))[2],P.ElementMesh._reinsch(t,y,0.0,ones(length(t)))[2],t,t);t,u->P.ElementMesh._at(o,u),u->(d=P.ElementMesh._at(o,u,1);l=hypot(d...);(d[1]/l,d[2]/l));end
"The slat in its retracted place. Its outer side and its hollow are splines through the table that meet in a sharp lower corner, which is rounded with the radius r; points crowd there, so that the final smooth outline keeps its shape."
function slat_outline(;r=0.0005)
    a=readdlm(joinpath(GS,"slat.csv"),',';header=true)[1];s(n)=(q=a[a[:,1].==n,:];[(Float64(q[i,2]),Float64(q[i,3])) for i in axes(q,1)]);up=s("upper");lo=s("lower");cv=s("cove");tip=lo[end]
    to,O,dO=through([reverse(lo);up[2:end]]);tc,C,dC=through([tip;cv]);f=dO(0.0);e=dC(0.0)                                  # both start at the corner
    w=acos(e[1]*f[1]+e[2]*f[2])/2;b=(e[1]+f[1],e[2]+f[2]);l=hypot(b...);c=(tip[1]+b[1]/l*r/sin(w),tip[2]+b[2]/l*r/sin(w));t=r/tan(w)
    p1=C(t);p2=O(t);a1=atan(p1[2]-c[2],p1[1]-c[1]);a2=atan(p2[2]-c[2],p2[1]-c[1]);da=mod(a2-a1+pi,2pi)-pi;arc=[(c[1]+r*cos(a1+da*k/10),c[2]+r*sin(a1+da*k/10)) for k in 0:10]
    st(L)=(v=[t+0.0002];while v[end]+1.35(v[end]-(length(v)>1 ? v[end-1] : t))<L;push!(v,v[end]+min(0.008,1.35(v[end]-(length(v)>1 ? v[end-1] : t))));end;L-v[end]<0.002 && pop!(v);[v;L])
    q1=reverse([C(u) for u in st(tc[end])]);q2=[O(u) for u in st(to[end])];q=[q1;arc;q2];sl=[fill(1.0,length(q1));fill(0.04,11);fill(1.0,length(q2))];P.element_outline(first.(q),last.(q);tol=5e-5,slack=sl)
end
"The slat turned nose down by `turn` degrees, its trailing edge `overlap` behind the foremost point of the next element, `gap` away from it on the upper side."
function ahead_of(o,next,turn,gap,overlap)
    E=P.ElementMesh;r=E.placed(o,-turn,0.0,0.0);S=r.s[end];te=E.at(r,0.0);q=E.polygon(next);x=minimum(first,q);dx=x+overlap-te[1];top=maximum(p[2] for p in q if abs(p[1]-(x+overlap))<0.01);d(y)=minimum(hypot(p[1]-x-overlap,p[2]-y) for p in q);lo=top;hi=top+3gap+0.1
    for _ in 1:60;m=(lo+hi)/2;d(m)>gap ? (hi=m) : (lo=m);end;E.placed(o,-turn,dx,(lo+hi)/2-te[2])
end
