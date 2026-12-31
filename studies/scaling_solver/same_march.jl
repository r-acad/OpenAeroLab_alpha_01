# The time march with one solver tree: the state's hash after 60 steps (sharp section, smoke mesh, processor).   SOLVER=<solvers/pbcav_s1030> same_march.jl <test file with case()>
using SHA
src=read(ARGS[1],String);src=replace(src,"\r\n"=>"\n");include_string(Main,src[1:last(findfirst("kw...)\n",src[first(findfirst("steady(c; wall_cap",src)):end]))+first(findfirst("steady(c; wall_cap",src))-1])
for kw in (Dict{String,String}(),Dict("PB_CPL_AU"=>"0.99","PB_CPL_RESTART"=>"120"))
    c=case(;drop=0,kw);r=P.freeair_run!(c.st,c.m,c.bc,c.cfg,c.fs;wall_cap=300.0,vortex=c.pv,max_steps=60,steady_tol=1e-6,turb_steady_tol=1e-7,work=c.w)
    println(SOLVER," ",r.outcome," ",r.nstep," CL ",r.loads.CL," CD ",r.loads.CD," state ",bytes2hex(sha256(reinterpret(UInt8,reduce(vcat,vec.(fields(c))))))[1:24])
    println("  ",first(P.freeair_config_line(c.cfg,c.fs,c.k),0),bytes2hex(sha256(P.freeair_config_line(c.cfg,c.fs,c.k)))[1:16])
end
