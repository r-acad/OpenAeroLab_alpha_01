# cad97_check_iges.jl: the IGES file's entity 126 read by its own small reader and evaluated by de Boor's rule against the STEP file's curve (both files, 500 mm)
using Printf;const CD=get(ENV,"CADDIR","cad_s6t")
const L=readlines(CD*"/hydrofoil_C97_section.igs");const PD=join(rstrip(l[1:64]) for l in L if length(l)>=73 && l[73]=='P');const R=[split(r,',') for r in split(PD,';')]
const E=R[findfirst(r->strip(r[1])=="126",R)];v=[parse(Float64,replace(strip(s),'D'=>'E')) for s in E if tryparse(Float64,replace(strip(s),'D'=>'E'))!==nothing]
const K=Int(v[2]);const M=Int(v[3]);n0=8;const T=v[n0:n0+K+M+1];w=v[n0+K+M+2:n0+2K+M+2];q=v[n0+2K+M+3:n0+2K+M+2+3(K+1)];const Q=[(q[3i+1],q[3i+2]) for i in 0:K]
S=read(CD*"/hydrofoil_C97_section.stp",String);refs=[parse(Int,m[1]) for m in eachmatch(r"#(\d+)",match(r"B_SPLINE_CURVE_WITH_KNOTS\('[^']*',\d+,\(([^()]*)\)"s,S)[1])]
ps=[(m=match(Regex("#$(r)=CARTESIAN_POINT\\('[^']*',\\(([^()]*)\\)"),S);Tuple(parse.(Float64,split(m[1],','))[1:2])) for r in refs]
d=maximum(hypot(Q[i][1]-ps[i][1],Q[i][2]-ps[i][2]) for i in eachindex(ps));@printf("IGES: degree %d, %d control points, %d knots from %.3f to %.3f, weights %.1f to %.1f; largest difference of a control point from the STEP file %.2e mm\n",M,K+1,length(T),T[1],T[end],extrema(w)...,d)
@assert M==4 && K==74 && length(ps)==75 && d<1e-4 && all(==(1),w)
