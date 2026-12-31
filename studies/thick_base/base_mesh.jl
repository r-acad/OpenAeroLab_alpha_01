# The app's Standard C+H mesh on NACA 0012 opened linearly to thicker trailing edges: the mesh checks, and where along the wake cut the cell lengths jump most.
#   base_mesh.jl <repo> <gap,gap,...> [KNOB=value ...]     (processor only; the app's knobs of lowspeed_ch_backend.jl)
using KernelAbstractions,Printf
const S=joinpath(ARGS[1],"solvers","pbcav_s1030");include(joinpath(S,"src","pbcav","PBCav.jl"));const P=PBCav;const DN1=3e-5
const X=Dict(split(a,'=';limit=2)[1]=>String(split(a,'=';limit=2)[2]) for a in ARGS[3:end])
function foil(gap)
    f=joinpath(mktempdir(),"b.dat");xs=[0.5*(1-cospi(i/400)) for i in 0:400];y(x)=0.6*(0.2969*sqrt(x)-0.1260x-0.3516x^2+0.2843x^3-0.1036x^4)+(gap/2)*x
    open(f,"w") do io;println(io,"opened NACA 0012");foreach(x->println(io,x," ",y(x)),reverse(xs));foreach(x->println(io,x," ",-y(x)),xs[2:end]);end;f
end
"The largest ratios of neighbouring cell lengths on the first line along the wake."
function show_line(name,b)
    n=b.NIW;d=[hypot(b.X[i+1,1]-b.X[i,1],b.Y[i+1,1]-b.Y[i,1]) for i in 1:n];r=[max(d[i+1]/d[i],d[i]/d[i+1]) for i in 1:n-1];o=sortperm(r;rev=true)[1:3]
    println("  ",rpad(name,11),"wake line: ",join([@sprintf("%.4f at x %.4f (cell %d of %d, length %.2e)",r[i],b.X[i+1,1],i,n,d[i]) for i in o],"; "))
end
for gap in parse.(Float64,split(ARGS[2],','))
    nb=max(4,ceil(Int,gap/(3.9DN1)))
    k=merge(Dict("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>foil(gap),"PB_MESH"=>"192,128,3e-5,1.10,80,64","PB_MESH_LE_DS"=>"0","PB_MESH_TE_BASE"=>string(nb),"PB_MESH_TE_DS"=>@sprintf("%.12e",1.01*gap/(2nb)),
        "PB_MESH_TE_TOPOLOGY"=>"strip","PB_MESH_REMAP"=>"common","PB_MESH_REMAP_STRIP"=>"graded","PB_MESH_REMAP_KEEP"=>"2,24","PB_MESH_REMAP_LAW"=>"128,1.10,5","PB_MESH_REMAP_WAKE"=>"300,500","PB_MESH_LEVEL"=>"1",
        "PB_TURBULENCE"=>"sst","PB_ALPHA"=>"4","PB_RE"=>"3e6"),X)
    try
        kn,src=P.read_knobs(k);g=P.generate_v1(P.mesh_call(kn,src));b=P.cblocks(g;label="b");show_line("generated",b);q=P.remap_spec(kn);q===nothing || (b=P.remap_columns(b,q).blocks;show_line("re-spaced",b))
        b=P.freeair_blocks(P.subdivide(b,kn["PB_MESH_LEVEL"]));show_line("subdivided",b);m=P.build_faces(b;backend=CPU());a=P.mesh_audit(m);bad=[(g,round(v;digits=4),l) for (g,v,l,p) in P.mesh_audit_gates(a) if !p]
        @printf("gap %.4f: %d cells, %d base cells a half, the solver's own checks refuse: %s\n",gap,m.nc,nb,isempty(bad) ? "nothing" : bad)
    catch e;println("gap ",gap,": ",first(split(sprint(showerror,e),'\n'),3));end;flush(stdout)
end
