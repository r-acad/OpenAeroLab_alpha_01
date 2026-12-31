# Shared by pb_server.jl and drive_pb.jl: the reference case's knobs and the mesh levels.
const FOIL=joinpath(PRIVATE,"validation","airfoil_mesh_solver_20261112","mesh","naca2412.dat")

"The knobs of the 12 Nov baseline (NACA 2412, finite trailing edge, C+H, Re 3e6, SST), CPU backend, as a Dict of strings."
function pb_knobs(;level=1,alpha=4.0,re=3e6,extra...)
    k=Dict{String,String}("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>FOIL,"PB_ALPHA"=>string(alpha),"PB_RE"=>string(re),
        "PB_MESH"=>"192,128,3e-5,1.10,80,64","PB_MESH_LEVEL"=>string(level),"PB_MESH_LE_DS"=>"0","PB_MESH_REMAP"=>"common",
        "PB_MESH_REMAP_KEEP"=>"2,24","PB_MESH_REMAP_LAW"=>"128,1.10,5","PB_MESH_REMAP_STRIP"=>"graded","PB_MESH_REMAP_WAKE"=>"300,500",
        "PB_MESH_TE_BASE"=>"22","PB_MESH_TE_DS"=>"5.7845454545454545e-5","PB_MESH_TE_TOPOLOGY"=>"strip",
        "PB_TURBULENCE"=>"sst","PB_SST_MUT_RATIO"=>"10.0","PB_SST_TU_INF"=>"0.01","PB_TURB_MUT_BASE"=>"committed",
        "PB_TURB_OMEGA_BOUND"=>"0.2","PB_TURB_STEP_RELAX"=>"0.5","PB_START"=>"ramp","PB_START_RAMP"=>"2,0.05",
        "PB_CPL_AU"=>"0.95","PB_CPL_MAXIT"=>"300","PB_CPL_RESTART"=>"60","PB_CPL_VISC_NONORTH"=>"jacobian",
        "PB_DT"=>"0.25","PB_MAX_STEPS"=>"10000","PB_N_OUTER_MAX"=>"40","PB_STEADY_TOL"=>"1.0e-6","PB_TURB_STEADY_TOL"=>"1.0e-7",
        "PB_VORTEX"=>"point","PB_VORTEX_EVERY"=>"10","PB_VORTEX_RELAX"=>"0.5","PB_WALL_CAP"=>"240.0","PB_CPU_LAUNCH"=>"balanced")
    for (a,b) in extra;k[String(a)]=string(b);end
    k
end

"The CPU meshes of several subdivision levels from one generation (the driver's construction, in its order)."
function pb_meshes(K,SRC;levels=(0,1))
    call=P.mesh_call(K,SRC);remap=P.remap_spec(K)
    gen=P.generate_v1(call)
    bg=P.cblocks(gen;label="pbcav")
    br=remap===nothing ? bg : P.remap_columns(bg,remap).blocks
    map(levels) do l
        b0=P.subdivide(br,l)
        b1=K["PB_DOMAIN"]===:freeair ? P.freeair_blocks(b0) : b0
        blocks,plan=P.apply_baffle(b1,K)
        P.build_faces(blocks;backend=KA.CPU(),baffle=plan)
    end
end
