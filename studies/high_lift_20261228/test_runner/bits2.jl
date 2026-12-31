# same_bits.jl <repo> : SHA-256 of every state field after some marches with the default models; run it on two repositories and compare the lines (CPU, one solver version per process)
const SOLVER=joinpath(ARGS[1],"solvers","pbcav_s1030");include(joinpath(SOLVER,"src","pbcav","PBCav.jl"));using SHA,Printf;const P=PBCav
const FOIL=joinpath(SOLVER,"tools","naca0012_tmr_sharp_app1201.dat")
const BASE=Dict("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>FOIL,"PB_MESH"=>"128,56,8e-6,1.35,40,24","PB_MESH_TE_BASE"=>"0","PB_MESH_LE_DS"=>"0.001","PB_MARCH"=>"steady","PB_TURBULENCE"=>"sst","PB_RE"=>"6e6","PB_STEADY_TOL"=>"1e-6","PB_TURB_STEADY_TOL"=>"1e-7","PB_VORTEX"=>"point","PB_CPL_VISC_NONORTH"=>"jacobian")
for (name,al,n,kw) in filter(c->occursin(get(ENV,"ONLY",""),c[1]),[("sst 4 deg",4.0,60,Dict{String,String}()),("sst laminar noses",4.0,40,Dict("PB_SST_LAMINAR"=>"0.3,0.5")),("sst transition",2.0,parse(Int,get(ENV,"TRSTEPS","40")),Dict("PB_SST_NCRIT"=>"9")),("sst 15 deg",15.0,40,Dict{String,String}())])
    try
        k,s=P.read_knobs(merge(BASE,Dict("PB_ALPHA"=>string(al)),kw));b=P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k,s));label="test"));fs=P.FreeStream(;alpha=al);m=P.build_faces(b);bc=P.freeair_bcset(m,fs);cfg=P.freeair_config(k);w=P.pbwork(m,bc,cfg);st=P.allocate_state(m)
        G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);r=P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=900.0,max_steps=n,vortex=P.PointVortex(;relax=0.5,every=10,G),steady_tol=1e-6,turb_steady_tol=1e-7,work=w)
        @printf("%-18s %s %d steps CL %.15g CD %.15g %s\n",name,r.outcome,r.nstep,r.loads.CL,r.loads.CD,bytes2hex(sha256(reduce(vcat,[reinterpret(UInt8,vec(Array(P.lev(getfield(st,f),1)))) for f in (:rho,:ux,:uy,:p,:F,:Fb,:rk,:rw,:mut)])))[1:24])
    catch e;println(name,": ",sprint(showerror,e)[1:min(end,300)]);end;flush(stdout)
end
