# Which path lengths can this Julia on this Windows write?   path_limit.jl <folder>
base=joinpath(ARGS[1],"path_limit_test");for n in (225,240,247,248,255,259,260,270,300)
    d=joinpath(base,"x"^20);while length(d)<n-24;d=joinpath(d,"y"^min(30,max(1,n-24-length(d)-1)));end
    r=try;mkpath(d);t,io=mktemp(d;cleanup=false);close(io);f=joinpath(d,"1234567890123456789.jls");mv(t,f;force=true);"ok, $(length(f)) characters";catch e;first(sprint(showerror,e),110);end;println(n,": ",r)
end;rm(base;recursive=true,force=true)
real=joinpath(ARGS[1],"airfoil_native_host_cache","scratchspaces","61eb1bfa-7361-4325-ad38-22787b887f55","disk_cache");println("installed folder ",length(joinpath(real,"1"^39,"1"^20*".jls"))," characters at most")
