const ROOT=ARGS[1];const LOCK=ENV["AIRFOIL_GPU_LOCK_DIR"]=joinpath(mktempdir(),"lock");include(joinpath(ROOT,"apps","airfoil_web","src","backends","cfd_backend.jl"));const B=CFDBackend;const J=B.AirfoilJobControl
host=joinpath(mktempdir(),"host.jl");write(host,"""
println("HOST_READY");flush(stdout)
for line in eachline(stdin);mkpath(ENV["AIRFOIL_GPU_LOCK_DIR"]);write(joinpath(ENV["AIRFOIL_GPU_LOCK_DIR"],"owner.txt"),"Airfoil Lab low-speed CFD worker: test; pid \$(getpid()); started now");println("mine ",getpid());flush(stdout);exit(7);end
""")
withenv("AIRFOIL_LOWSPEED_HOST"=>host) do
    s=B.LowspeedSweep();snap=first(B._lowspeed_snapshot_check());println("the app's lock folder ",B.AirfoilGPULock.LOCK_DIR==LOCK);log=joinpath(dirname(host),"x.log")
    s=B.sweep_process!(s,snap);println("noted pid ",s.pid," owned ",typeof(s.owned));r=B._log_process(B._lowspeed_cmd(snap,"a.toml"),log,e->nothing,_->nothing,"lowspeed",0.0;sweep=(s,snap))
    println(r," ",read(log,String)," noted ",s.pid," left ",ispath(LOCK)," ",ispath(LOCK) ? read(joinpath(LOCK,"owner.txt"),String) : "")
end
