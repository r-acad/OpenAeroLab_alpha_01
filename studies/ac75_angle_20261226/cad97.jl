# cad97.jl: option C made 3 % thinner (s6t as one exact curve; the user, 31 December) for CAD: STEP and IGES of the section without flap, chord 500 mm (the user, 27 December), by Airfoil Lab's own writer; the six positions as points and a table;
# and the check: the STEP file read back by its own small reader, evaluated by de Boor's rule, against the design's points. julia --project=<JXfoil> cad.jl
using JSON3,Printf,DelimitedFiles
const G=joinpath(@__DIR__,"../../../01_PUBLIC_PROJECT_REPOSITORY/apps/airfoil_web/src/geometry");include(joinpath(G,"nurbs_airfoil.jl"));include(joinpath(G,"nurbs_export.jl"))
const N=AirfoilNurbs;const S0=N.definition(JSON3.read(read(joinpath(@__DIR__,"spline/s6t.json"),String)));const S=S0 isa N.NurbsCurve ? S0 : first(S0)
const O=mkpath(joinpath(@__DIR__,get(ENV,"CADDIR","cad_s6t")));const NAME="hydrofoil_C97_section";const CH=500.
write(joinpath(O,NAME*".stp"),AirfoilNurbsExport.step_text(S;chord_mm=CH));write(joinpath(O,NAME*".igs"),AirfoilNurbsExport.iges_text(S;chord_mm=CH))
# --- read back
const T=read(joinpath(O,NAME*".stp"),String);const E=Dict(parse(Int,m[1])=>m[2] for m in eachmatch(r"#(\d+)=(.*?);\s*\n"s,T))
nums(s)=[parse(Float64,m.match) for m in eachmatch(r"[-+]?\d+\.\d*(?:[eE][-+]?\d+)?|[-+]?\d+(?![\d.])",s)]
const C=first(v for v in values(E) if occursin("B_SPLINE_CURVE_WITH_KNOTS",v));const PARTS=[m[1] for m in eachmatch(r"\(([^()]*)\)",C)]
const DEG=parse(Int,match(r"B_SPLINE_CURVE_WITH_KNOTS\('[^']*',(\d+)",C)[1]);const REFS=[parse(Int,m[1]) for m in eachmatch(r"#(\d+)",PARTS[1])]
const Q=reduce(vcat,[(q=nums(match(r"\(([^()]*)\)",split(E[r],"',")[2])[1]);[q[1] q[2]]) for r in REFS]);const MU=Int.(nums(PARTS[2]));const KN=nums(PARTS[3]);const U=reduce(vcat,[fill(k,m) for (k,m) in zip(KN,MU)])
function boor(u);k=clamp(searchsortedlast(U,u),DEG+1,length(U)-DEG-1);d=[Q[j,:] for j in k-DEG:k];for r in 1:DEG,j in DEG:-1:r;a=(u-U[j+k-DEG])/(U[j+1+k-r]-U[j+k-DEG]);d[j+1]=(1-a)*d[j]+a*d[j+1];end;d[end];end
const W=[boor(u) for u in range(U[1],U[end],20001)];const P=readdlm(joinpath(@__DIR__,"spline/s6t_points.dat");skipstart=1).*CH
near(p)=minimum(i->(a=W[i];b=W[i+1];v=b-a;t=clamp(sum((p-a).*v)/sum(abs2,v),0,1);hypot((a+t*v-p)...)),1:length(W)-1)
const DMAX=maximum(near(Float64.(P[i,:])) for i in axes(P,1));w=[abs(N.curve_point(S,u)[2]*CH-0) for u in (0.,1.)]
@printf("STEP read back: degree %d, %d control points, %d knots; largest distance of the design's %d points from the curve %.5f mm at a chord of %.0f mm; ends %s\n",DEG,size(Q,1),length(U),size(P,1),DMAX,CH,string(round.(W[1],digits=5))*" "*string(round.(W[end],digits=5)))
@assert DMAX<=.0051 && size(Q,1)==75 && DEG==4
