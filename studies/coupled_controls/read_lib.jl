# Functions of the readers of Stages B and C. They read finished files only. Included by read.jl and read_test.jl.
include("common.jl")
using Statistics
table(f)=(h=split(readline(f),',');rows=[parse.(Float64,split(l,',')) for l in readlines(f)[2:end]];(;h,rows))
col(t,k)=(i=only(findall(==(k),t.h));[r[i] for r in t.rows])
"All linear failures of a run: the result's tally, which covers the whole march; the per-step file may miss the last ones."
function linear_failures(dir)
    t=table(joinpath(dir,"rejection_history.csv"));r=TOML.parsefile(joinpath(dir,"result.toml"))
    m=match(r":linear_failed => (\d+)",r["rejections"]);n=m===nothing ? 0 : parse(Int,m[1])
    k=isempty(t.rows) ? 0 : Int(last(col(t,"linear_failed")))
    n>=k || error("the result's tally $n is below the step file's $k")
    n
end
function march(dir)
    r=TOML.parsefile(joinpath(dir,"result.toml"));t=table(joinpath(dir,"loads_history.csv"));dt=col(t,"dt")
    n=length(dt)
    (;r,n,time=n==0 ? 0.0 : last(col(t,"t")),wall=r["march_wall_seconds"],rate=(n==0 ? 0.0 : last(col(t,"t")))/r["march_wall_seconds"],
      dtmed=n<11 ? 0.0 : median(dt[11:end]),fails=linear_failures(dir),its=n==0 ? 0.0 : sum(col(t,"linear_its")))
end
function hl1rate()
    t=table(hl1("dense","loads_history.csv"));ts=col(t,"t")
    line=only(filter(l->startswith(l,"PB progress: step 1200 "),readlines(hl1("dense.out"))))
    w=parse(Float64,match(r"wall (\d+) s",line)[1])
    (last(ts)-ts[1200])/(TOML.parsefile(hl1("dense","result.toml"))["march_wall_seconds"]-w)
end
"PLAN.md section 4 on two march summaries: (verdict, unmet conditions)."
function stage_b(b,c)
    why=String[]
    c.rate>=3b.rate && c.rate>0 || push!(why,"rate")
    c.n>=25 || push!(why,"accepted steps")
    c.dtmed>=max(.02,3b.dtmed) || push!(why,"step size")
    fb=b.fails/max(b.n,1);fc=c.fails/max(c.n,1)
    fc<=.05 && (fc<fb || (c.fails==0 && b.fails==0)) || push!(why,"linear failures")
    fin(k)=get(c.r,k,nothing) isa Real && isfinite(c.r[k])
    all(fin,("cl","cd","cm")) && fin("flux_net") && fin("mass_step_err_max") && abs(c.r["flux_net"])<=1e-5 &&
        abs(c.r["mass_step_err_max"])<=1e-8 || push!(why,"finite loads or mass")
    isempty(why) ? "PASS" : "FAIL",why
end
"October's load-settling check (A2 registration, 10.2) on columns t, CL, CD: range and continued drift of the last 150 steps, relative."
function settled(t,cl,cd;N=150)
    n=length(t);n>=N+1 || return (;ok=false,steps=n)
    k=n-N+1:n;g=t[n]/(t[n]-t[n-N])
    range(x)=(maximum(x[k])-minimum(x[k]))/abs(x[n]);drift(x)=abs(x[n]-x[n-N])*g/abs(x[n])
    r=(;cl_range=range(cl),cl_drift=drift(cl),cd_range=range(cd),cd_drift=drift(cd))
    (;ok=max(r.cl_range,r.cl_drift)<=1e-4 && max(r.cd_range,r.cd_drift)<=3e-4,r...)
end
settled(dir::String)=(t=table(joinpath(dir,"loads_history.csv"));settled(col(t,"t"),col(t,"CL"),col(t,"CD")))
"The run's knob receipt as a table; a default prints its value followed by (default)."
receipt(r)=Dict(split(x,'=';limit=2)[1]=>replace(split(x,'=';limit=2)[2],"(default)"=>"") for x in split(r["knob_receipt"])[3:end])
const SAME=("commit","source_sha256","foil_sha256","alpha_deg","reynolds","tu","mut_ratio","dt","steady_tol","turb_steady_tol",
    "max_steps","n_outer_max","mesh","mesh_cells","mesh_x_sha256","mesh_y_sha256","rans_acceleration","rans_acceleration_method","threads")
"What differs from HL1's run of the same grid beyond the registered setting `s`, the march cap and the output folder."
function differences(r,ref,s,cap)
    bad=String[k for k in SAME if !haskey(r,k) || r[k]!=ref[k]]
    a=receipt(r);b=receipt(ref);want=knobs_of(s)
    for k in sort(collect(union(keys(a),keys(b))))
        k in ("PB_WALL_CAP","PB_OUT_DIR") || haskey(want,k) || get(a,k,nothing)==get(b,k,nothing) || push!(bad,k)
    end
    for (k,v) in want;haskey(a,k) && parse(Float64,a[k])==parse(Float64,v) || push!(bad,k);end
    r["wall_cap"]==cap || push!(bad,"wall_cap")
    bad
end
"Stop the reading if a job's run is not the registered one."
function registered_only(job,name)
    j=JOBS[job];r=TOML.parsefile(here2(name,"result.toml"))
    s=j.cand ? candidate() : first(SETTINGS)
    bad=differences(r,TOML.parsefile(hl1(j.case,"result.toml")),s,j.cap)
    isempty(bad) || error("$name is not the registered run: $bad")
    source=replace(r["warm_start_source"],'\\'=>'/')
    (j.warm ? endswith(source,"high_lift_drag/dense/state_checkpoint.jls") : isempty(source)) || error("$name start: $source")
    println(name," is the registered run: ",label(s),", cap ",j.cap," s, start ",isempty(source) ? "cold" : "HL1's checkpoint")
end
function read_b()
    nb=attempt("b_base");nc=attempt("b_cand");registered_only("b_base",nb);registered_only("b_cand",nc)
    b=march(here2(nb));c=march(here2(nc));h=hl1rate()
    for (n,x) in (("baseline",b),("candidate",c))
        println(n,": accepted ",x.n,", time ",x.time," in ",x.wall," s, rate ",x.rate,", median step after the first ten ",x.dtmed,", linear failures ",x.fails,
                ", iterations ",x.its,", residuals ",(x.r["steady_residual"],x.r["steady_k"],x.r["steady_w"]),", CL ",x.r["cl"],", CD ",x.r["cd"])
    end
    println("HL1 last steps rate ",h,"; baseline/HL1 ",b.rate/h,"; candidate/baseline ",c.rate/b.rate)
    v,why=stage_b(b,c)
    println("STAGE B ",v," ",why,b.rate>2h ? " HISTORY_DEPENDENT" : "")
    v=="PASS" && write(here2("b_pass.toml"),"rate_ratio = $(c.rate/b.rate)\nbaseline = \"$(sha(here2(nb,"result.toml")))\"\ncandidate = \"$(sha(here2(nc,"result.toml")))\"\n")
    v
end
