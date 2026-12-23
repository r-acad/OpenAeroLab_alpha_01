# Physical-time tunnel histories have one frame per requested target. Use full
# inventory volume, since Vvap in the movie counts only cells at beta ≥ 0.10.
function _tunnel_window(times,inventory,duration,frames;wall=nothing)
    unavailable(reason)=Dict{String,Any}("status"=>"insufficient","reason"=>reason)
    isfinite(duration) && duration>=12 && frames>=120 ||
        return unavailable("Use at least 12 chord times with 10 or more equally spaced frames per chord time.")
    rate=round(Int,frames/duration)
    rate>=10 && abs(rate*duration-frames)<=1e-6 ||
        return unavailable("Choose a whole number of frames per chord time, at least 10.")
    length(inventory)==length(times["t_ctu"])==frames ||
        return unavailable("Need a complete, aligned inventory and load history.")
    field(row,k)=tryparse(Float64,get(row,k,""))
    volumes=Float64[]
    mass_error=0.
    closure=0.
    for (i,row) in enumerate(inventory)
        t,m,err,c,v=map(k->field(row,k),("t_ctu","mass","mass_error","phase_volume_closure","vapor_volume_total"))
        all(x->x!==nothing && isfinite(x),(t,m,err,c,v)) && m>0 && v>=0 && c>=0 ||
            return unavailable("Inventory missing or invalid. Check the conservation ledger.")
        abs(t-i/rate)<=1e-6 && abs(times["t_ctu"][i]-t)<=5.1e-6 ||
            return unavailable("Frame times differ from inventory or requested clock.")
        mass_error=max(mass_error,abs(err)/m)
        closure=max(closure,c)
        push!(volumes,v)
    end
    n=4rate
    active=frames-n+1:frames
    function passes(v)
        [sum(@view v[k:k+rate-1])/rate for k in first(active):rate:last(active)]
    end
    vv=passes(volumes)
    mean_v=sum(vv)/4
    spread=mean_v>0 ? (maximum(vv)-minimum(vv))/mean_v : 0.
    cl=passes(times["Cl"])
    cd=passes(times["Cd"])
    all(isfinite,cl) && all(isfinite,cd) || return unavailable("Invalid force samples.")
    status=mass_error>1e-9 || closure>64eps(Float32) ? "conservation" :
        spread>.15 ? "changing" : mean_v==0 ? "no_vapor" : "within_band"
    out=Dict{String,Any}("status"=>status,"start"=>duration-4,"finish"=>duration,"frames"=>n,
        "cl_mean"=>sum(cl)/4,"cd_mean"=>sum(cd)/4,"pass_cl"=>cl,"pass_cd"=>cd,"volume"=>vv,
        "relative_spread"=>spread,"mass_error"=>mass_error,"closure"=>closure,
        "cl_shift"=>(cl[3]+cl[4]-cl[1]-cl[2])/2,"cd_shift"=>(cd[3]+cd[4]-cd[1]-cd[2])/2)
    if !isnothing(wall) && length(wall)==frames
        # The saved stations are cell samples nearest to nominal tap positions.
        taps=Vector{Vector{Float64}}()
        for key in sort(collect(keys(first(wall))))
            startswith(key,"cp_x") || continue
            x=tryparse(Float64,key[5:end])
            isnothing(x) && continue
            vals=Float64[]
            for i in active
                t=field(wall[i],"t_ctu")
                v=field(wall[i],key)
                all(y->y!==nothing && isfinite(y),(t,v)) && abs(t-times["t_ctu"][i])<=5.1e-6 || return out
                push!(vals,v)
            end
            push!(taps,[x,sum(vals)/n])
        end
        isempty(taps) || (out["upper_mean"]=taps)
    end
    out
end

function _tunnel_report(csv,times,duration,frames)
    inv=replace(csv,".csv"=>"_inventory.csv")
    wall=replace(csv,".csv"=>"_wallcp.csv")
    try
        _tunnel_window(times,isfile(inv) ? _csv_rows(inv) : [],duration,frames;
            wall=isfile(wall) ? _csv_rows(wall) : nothing)
    catch err
        err isa InterruptException && rethrow()
        @warn "Tunnel averaging unavailable" exception=err
        Dict{String,Any}("status"=>"insufficient","reason"=>"Check inventory format and clock coverage.")
    end
end
