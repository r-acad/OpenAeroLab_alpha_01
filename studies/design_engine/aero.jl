# Read-only reconstruction from the original KS archives.
include("../../apps/design_studio/engine.jl")
using .Studio, SHA, TOML, JSON3, Printf
const S=Studio
const K=joinpath(S.ROOT,"validation/ks_paper_20261114")
const digest=Dict{String,String}()
function lines(file)
    bytes=read(file)
    digest[replace(relpath(file,S.ROOT),'\\'=>'/')]=bytes2hex(sha256(bytes))
    filter(s->!isempty(s)&&!startswith(s,"#"),strip.(readlines(IOBuffer(bytes))))
end
function result(tag,level)
    dir=joinpath(K,"results",tag)
    sm=joinpath(dir,"summary.toml")
    lines(sm)
    a=TOML.parsefile(sm)
    c=a["conditions"]
    l=last(a["levels"])
    @assert l["coarsening"]==level && l["cells"]*level^2==c["cells"]
    h=lines(joinpath(dir,"history_L$level.csv"))
    @assert first(h)=="step,seconds,cfl,its,rho,mx,my,E,k,omega,dk,dw,mass,CL,CD"
    rows=map(h[2:end]) do s
        b=parse.(Float64,split(s,','))
        @assert length(b)==15
        (;step=Int(b[1]),mass=b[13],six=b[5:10],cl=b[14],cd=b[15])
    end
    laststate=(;cl=a["final_CL"],cd=a["final_CD"],mass=a["final_mass_imbalance"],six=a["final_six_residuals"])
    test=S.history(rows,laststate;steps=l["steps"],native=l["loads_stable"])
    # The sixth SA equation is inactive, so its cold-normalized value would be 0/0.
    flow=maximum(laststate.six[1:4]./l["cold_reference_six"][1:4])
    quality=test.qualified ? "Indicative" : "Uncertain"
    out=(;tag,test,quality,flow,steps=l["steps"],cells=l["cells"],laststate...,mach=c["Mach"],re=c["Re"],
        alpha=get(c,"alpha_flow_deg",c["alpha_deg"]),trip=c["trip"])
    (;out,c,settings=a["settings"],dir)
end
function pair(m,t)
    key=@sprintf("m%04d_cl%04d_L2",m,t)
    s,g=[result("od_rae_$(id)_"*key,2) for id in ("s","g")]
    @assert s.settings==g.settings && s.settings["turbulence"]=="sa"
    @assert s.c["foil_file"]=="" && s.c["foil"]=="rae2822_agard.dat"
    @assert endswith(replace(g.c["foil_file"],'\\'=>'/'),"/opt_g_rae/opt_g_rae_final.dat")
    @assert all(s.c[k]==g.c[k] for k in ("Re","NI","NJ","viscosity","far_chords","trip_upper","trip_lower","alpha_deg"))
    for v in (s,g)
        @assert v.c["Mach"]==m/1000 && v.c["cl_target"]==t/1000 && v.c["Re"]==6.5e6
        @assert v.c["trip"]==0 && isfinite(v.c["alpha_flow_deg"])
    end
    eligible=all(v->v.test.qualified && abs(v.cl-t/1000)<=.01t/1000,(s.out,g.out))
    benefit=100(1-g.out.cd/s.out.cd)
    println(key,"  S ",s.out.test.reason,"  G ",g.out.test.reason,"  qualified ",eligible,"  change % ",-benefit)
    (;key,mach=m/1000,cl=t/1000,stock=s.out,opt=g.out,eligible,benefit)
end
function tap(pts,x)
    first(pts)[1]<=x<=last(pts)[1] || return nothing
    i=findfirst(p->p[1]>=x,pts)
    pts[i][1]==x && return pts[i][2]
    a,b=pts[i-1],pts[i]
    a[2]+(x-a[1])/(b[1]-a[1])*(b[2]-a[2])
end
function benchmark(i)
    v=result("lmsf015_c$(i)_std",1)
    @assert v.c["foil"]=="rae2822_agard.dat" && v.out.trip==.03
    @assert (v.out.mach,v.out.re,v.out.alpha)==(i==9 ? (.734,6.5e6,2.79) : (.754,6.2e6,2.81))
    surface=lines(joinpath(v.dir,"surface.csv"))
    taps=lines(joinpath(i==9 ? joinpath(S.WEB,"data") : K,"references","rae2822_case$(i)_exp_full.csv"))
    @assert first(taps)=="surface,xc,Cp" && first(surface)=="x,y,cp,cf,yplus,surface"
    curves=Dict{String,Any}()
    records=NamedTuple[]
    for side in ("upper","lower")
        pts=sort([(parse(Float64,b[1]),parse(Float64,b[3])) for b in split.(surface[2:end],',') if b[6]==side])
        @assert length(pts)>50 && all(p->all(isfinite,p),pts)
        curves[side]=(;x=first.(pts),cp=last.(pts))
        for b in split.(taps[2:end],',')
            b[1]==side || continue
            x,cp=parse.(Float64,b[2:3])
            pred=tap(pts,x)
            push!(records,(;side,x,cp,pred,error=isnothing(pred) ? nothing : pred-cp))
        end
    end
    @assert length(records)==length(taps)-1
    errors=[abs(r.error) for r in records if !isnothing(r.error)]
    mae=sum(errors)/length(errors)
    peak=maximum(errors)
    println("Case $i ",v.out.test.reason," ",length(errors),"/",length(records)," covered. MAE ",mae," Max ",peak)
    (;case=i,v.out...,curves,records,covered=length(errors),mae,peak)
end
function build()
    @assert tap([(0.,1.),(.5,.2)],.25)≈.6 && isnothing(tap([(0.,1.),(.5,.2)],.6))
    pairs=[pair(m,t) for (m,t) in sort(vcat([(734,t) for t in (700,740,780,800,824,840,860,880)],
        [(m,824) for m in (700,710,720,726,742,750)]))]
    tests=benchmark.([9,10])
    println("Paired conditions eligible ",count(r->r.eligible,pairs),"/",length(pairs))
    out=joinpath(@__DIR__,only(ARGS)*".json")
    @assert !isfile(out) && occursin(r"^aero[a-z0-9]+$",only(ARGS))
    write(out,JSON3.write((;pairs,tests,digest)))
end
build()
