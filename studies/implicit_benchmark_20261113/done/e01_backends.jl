# E01: residual cost by backend and precision (speed-first choice of layout).
function lab_solver(nodes;backend=CUDA.CUDABackend(),T=Float64,mach=.3,alpha=4.,re=3e6,limiter=:venkat)
    met=CMeshMetrics.build_metrics(nodes.X,nodes.Y,nodes.NIW,nodes.NIF;trip_upper=0.,trip_lower=0.,scalar_type=T)
    cx,cy,cz,qw,_,_=build_d3q39_static(T)
    s=M.build_sol_ka(backend,met;drot=T(2),cxv=cx,cyv=cy,czv=cz,wv=qw,scalar_type=T)
    s.wall_flux=true;s.fullvisc=Int32(1)
    M.set_airfoil_muscl_ka!(s,nodes.X,nodes.Y;limiter)
    M.set_freestream_ka!(s,mach,alpha);s.nu_lam=hypot(s.uxi,s.uyi)/re
    M.set_sst_ka!(s);M.applyBC_ka!(s,Int32(2));M.prepare_dt_ka!(s,.45f0)
    M.sst_step_ka!(s;corrected_wall_metric=true)
    s
end
let nodes=LABSTATE[:nodes]
    println("threads ",Threads.nthreads())
    for (label,backend,T) in (("GPU Float32",CUDA.CUDABackend(),Float32),("CPU Float64",KA.CPU(),Float64),("CPU Float32",KA.CPU(),Float32))
        try
            t0=time();s2=lab_solver(nodes;backend,T);lab_sync(s2)
            println(label," build s ",round(time()-t0;digits=2))
            println(label," residual eval s ",lab_time(()->M._raw_residual_ka!(s2,Int32(2),Int32(1)),s2;n=5))
            println(label," sst step s ",lab_time(()->M.sst_step_ka!(s2;corrected_wall_metric=true),s2;n=5))
        catch err
            println(label," FAILED: ",first(sprint(showerror,err),400))
        end
        flush(stdout)
    end
    s=LABSTATE[:s]
    println("GPU Float64 sst step s ",lab_time(()->M.sst_step_ka!(s;corrected_wall_metric=true),s;n=5))
end
