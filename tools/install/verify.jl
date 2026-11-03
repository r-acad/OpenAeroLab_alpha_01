# Each environment is checked in its own process, matching solver worker isolation.
project=only(ARGS)
if project=="third_party/JXfoil"
    using HTTP, JSON3, JXfoil
    include(joinpath(@__DIR__,"..","..","apps","ludwig_web","src","server.jl"))
    for route in ("/", "/aero-lab", "/airfoil-lab", "/api/aero/server-info")
        response=LudwigWeb.app_handler(HTTP.Request("GET",route))
        response.status==200 || error("Workbench smoke check failed: $route ($(response.status))")
    end
elseif project=="tools/postprocess"
    using CairoMakie, GeometryBasics, JSON3
    fig=Figure(size=(160,100));ax=Axis(fig[1,1]);lines!(ax,[0,1],[0,1])
    scratch=joinpath(get(ENV,"LUDWIG_PRIVATE_ROOT",joinpath(@__DIR__,"..","..","..","02_PRIVATE_PROJECT_DEVELOPMENT")),"TEMP_DELETEABLE","setup")
    mkpath(scratch)
    mktempdir(scratch) do dir; save(joinpath(dir,"setup-check.png"),fig);end
elseif project=="src/octree_q19"
    # the CPU octree D3Q19 solver: CUDA-free; a periodic 8^3 box at rest stays at rest and keeps its mass exactly
    using OctreeQ19
    G=OctreeQ19
    spec=G.MeshSpec(domain=(8.0,8.0,8.0),periodic=(true,true,true),levels=1,dx_finest=1.0)
    mesh=G.generate(G.Tri[],spec)
    cfg=G.test_case_config(spec;nu_lattice=0.01,precision=Float32)
    st=G.State(mesh,cfg,Float32)
    G.initialise!(st,p->(1.0,0.0,0.0,0.0))
    for _ in 1:3; G.advance!(st); end
    G.total_mass(st)==8^3 || error("CPU octree D3Q19 smoke check failed: mass $(G.total_mass(st))")
    println("CPU octree D3Q19 functional (threads ",Threads.nthreads(),")")
elseif project=="solvers/pbcav_s1030/src/pbcav"
    using CUDA, KernelAbstractions, StaticArrays, Adapt, Atomix
    include(joinpath(@__DIR__,"..","..",project,"PBCav.jl"))
    println("CUDA functional: ",CUDA.functional())
    CUDA.functional() && (sum(CUDA.ones(Float32,16))==16 || error("CUDA device check failed"))
else
    using CUDA, KernelAbstractions, StaticArrays, WriteVTK, YAML, Plots, Adapt, Atomix
    println("CUDA functional: ",CUDA.functional())
    CUDA.functional() && (sum(CUDA.ones(Float32,16))==16 || error("CUDA device check failed"))
end
println("Verified ",project)
