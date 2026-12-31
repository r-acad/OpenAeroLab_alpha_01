# The run switches stored with the variant that was compiled with a real GPU run in it (loads the package; does not use the GPU).   stored_switches.jl <repo> <private root>
ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));t=time()
const L=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L.native
println(L.provenance.workload,", loaded in ",round(time()-t;digits=1)," s; PB_DOT ",P.PB_DOT[]," (:chunk)  PB_CPU_LAUNCH ",P.PB_CPU_LAUNCH[]," (:fixed)  PB_SYNC ",P.PB_SYNC[]," (:all)  PB_GRAPH ",P.PB_GRAPH[]," (nothing)")
smi=read(`nvidia-smi --query-compute-apps=pid --format=csv,noheader`,String);println("this process is on the GPU after loading: ",string(getpid()) in strip.(split(smi,'\n')))
