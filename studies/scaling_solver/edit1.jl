include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));f=joinpath(@__DIR__,"iteration_cost.jl")
rep(f,"level==0 ? (b=P.coarsen_blocks(b)[1])"=>"level<0 ? (b=P.coarsen_blocks(b)[1])","<level,...> <steady 0|1>"=>"<level: -1 coarsened, 0, 1 refined> <steady 0|1>",
"using TOML,Printf,KernelAbstractions\n"=>"using TOML,Printf,KernelAbstractions,Profile\n",
"function case(level)\n"=>"""
"The share of the samples of this thread in which one of the named functions is on the stack (the innermost of them counts)."
function shares(names)
    d=Profile.fetch(include_meta=false);lk=Profile.getdict(d);n=Dict{String,Int}();tot=0;hit="";done=false
    for ip in d
        if ip==0;hit=="" || (tot+=1;n[hit]=get(n,hit,0)+1);hit="";continue;end
        hit in ("","(other)") || continue
        for fr in lk[ip];s=string(fr.func);s in names && (hit=s;break);(s=="_freeair_steady!" && hit=="") && (hit="(other)");end
    end
    tot,sort(collect(n);by=x->-x[2])
end
function case(level)
""",
"    r=P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=420.0,vortex=pv,max_steps=full ? 1000 : 12,work=w,tol...)\n"=>"""
    P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=420.0,vortex=pv,max_steps=6,work=w,tol...)              # everything compiled
    Profile.clear();Profile.init(n=10^7,delay=0.002)
    r=@profile P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=420.0,vortex=pv,max_steps=full ? 1000 : 40,work=w,tol...)
    tot,sh=shares(split("_cpl_fgmres! cpl_freeze! mg_update! mg_refresh! assemble_momentum! assemble_pressure! rhie_chow_flux! transport_mass! turbulence_step! komega_step! _komega_step_update! solve_komega! assemble_komega! eddy_viscosity! mut_update! steady_residual loads_gradients! pressure_gradients! _anderson_push! _anderson_apply! _steady_snapshot set_farfield! save_level! restore_level! surface_loads freeair_loads coupled_outer! commit! step_coupled! _record!"))
    println("   a step's time by function: ",join((@sprintf("%s %.0f%%",a,100b/tot) for (a,b) in sh),", "))
""")
