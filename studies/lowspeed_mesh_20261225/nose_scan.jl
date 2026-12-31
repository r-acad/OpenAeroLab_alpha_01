# nose_scan.jl <repo> <sections> <alpha> <n_foil:le_ds,...>: the Standard level, smooth, for surface cells and nose intervals of the parent (le_ds as a share of the smallest nose radius, capped at 0.002 c)
include(joinpath(@__DIR__,"meshes.jl"))
"Smallest radius of the section's curve ahead of x = 0.05, from its points (circle through three points 0.0005 c of arc apart or more)."
function nose_radius(c)
    r=Inf;k0=argmin(c.x);s0=c.s[k0]
    for s in range(s0-.03,s0+.03;length=601);h=2.5e-4;a,b,d=c(s-h),c(s),c(s+h);ar=(b[1]-a[1])*(d[2]-a[2])-(b[2]-a[2])*(d[1]-a[1]);r=min(r,hypot((b.-a)...)*hypot((d.-b)...)*hypot((d.-a)...)/(2abs(ar)));end;r
end
for sec in split(ARGS[2],',');al=parse(Float64,ARGS[3])
    b0,k,call=setup(String(sec),al);c=PBCav.section_curve(PBCav.foil_path(call));R0=nose_radius(c);@printf("%s nose radius %.5f, TE interval %.2e, base cells per half %d\n",basename(sec),R0,k["PB_MESH_TE_DS"],k["PB_MESH_TE_BASE"])
    for v in split(ARGS[4],',');n,f=split(v,':');f=parse(Float64,f);le=f==0 ? 0. : min(.002,f*R0)
        try
            call2=PBCav.CMeshCall(;(p=>getfield(call,p) for p in fieldnames(PBCav.CMeshCall))...,n_foil=parse(Int,n),le_ds=le)
            b=PBCav.remap_columns(PBCav.cblocks(PBCav.generate_v1(call2);label="m"),PBCav.remap_spec(k)).blocks
            m,_=PBCav.refine_curve(b,c,1);row(@sprintf("%s %s %.5f",basename(sec),n,le),m)
        catch e;println(basename(sec)," ",v," FAILED ",first(sprint(showerror,e),300));end
    end
end
