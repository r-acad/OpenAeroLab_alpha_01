# jx_drag.jl: JXfoil's drag at the lift of the new Fine mesh (turbulent from 0.01 chord, Re 3e6), beside the drag of each stored mesh
using JXfoil,Printf
F=Dict{Tuple{String,Float64},Vector{Any}}();for f in vcat("flow_1.out",filter(f->occursin(r"^flow_c\d+\.out$",f),readdir("."))),l in eachline(f);m=match(r"^CASE (\d+)\s+alpha\s+(\S+) (\S+)\s+level (\d) cells \d+ (\S+) .*CL (\S+) CD (\S+) CDp (\S+) CDf (\S+)",l);m===nothing && continue;push!(get!(F,(m[1],parse(Float64,m[2])),[]),(m[3],m[4],m[5],parse.(Float64,(m[6],m[7],m[8],m[9]))));end
for (s,al,a0) in (("2412",2.,1.9),("2412",8.,7.72),("0006",4.,3.956),("4412",10.,9.508))
    V=F[(s,al)];cl=[v[4][1] for v in V if v[1]=="new" && v[2]=="2"][end]
    for n in (160,240,320);af=naca4_airfoil(parse(Int,s);n=n+1);a=a0;r=nothing;for k in 1:6;r=solve_coupled_case_viscal(af,a;reynolds=3e6,ncrit=9.0,xtr_top=0.01,xtr_bot=0.01,viscal_max_iter=100);abs(r.cl-cl)<2e-5 && break;a+=(cl-r.cl)/0.108;end
        @printf("%s at %g deg, JXfoil %d panels: CL %.5f CD %.6f converged %s\n",s,al,n,r.cl,r.cd,r.provenance.converged);end
    for v in sort(V;by=v->(v[2],v[1]));v[1] in ("old","new","direct") && @printf("     %-7s level %s %-10s CL %.5f CD %.6f (%.6f + %.6f)\n",v[1],v[2],v[3],v[4]...);end
end
