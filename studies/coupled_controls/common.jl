using TOML,SHA
const S2=@__DIR__
const HL1=normpath(joinpath(S2,"..","high_lift_drag"))
const PUB=normpath(joinpath(S2,"..","..","..","01_PUBLIC_PROJECT_REPOSITORY"))
const LABSRC=joinpath(PUB,"apps","airfoil_web","src")
here2(t...)=joinpath(S2,t...)
hl1(t...)=joinpath(HL1,t...)
sha(f)=bytes2hex(open(sha256,f))
"HL1's sealed inputs: digests copied from its manifests, checked against the files and against the manifests."
const SEALED=Dict(
    "lab/state_checkpoint.jls"=>"6af494483e9557661d257e1b2ad1bb9ecf518862e6bf57861767ddcab5c43f9b",
    "dense/state_checkpoint.jls"=>"45df19393bd647eb14797197999f58dbd0b53e0ec9f354941d0c40cc00e72b87",
    "lab.toml"=>"321578085a6fde49872e5e0e6ce5a6760d582879705c1d149c126786b129b842",
    "dense.toml"=>"fcadc6e6438a681eb9d25d4c7194791184476dc6db9b247942901fe470e83ae2")
const MANIFEST=Dict("lab/state_checkpoint.jls"=>"lab_raw","dense/state_checkpoint.jls"=>"dense_raw",
    "lab.toml"=>"registered","dense.toml"=>"registered")
function check_sealed(names=collect(keys(SEALED)))
    for n in names
        sha(hl1(n))==SEALED[n] || error("HL1 input changed: $n")
        any(==(SEALED[n]*" *"*n),readlines(hl1(MANIFEST[n]*".sha256"))) || error("HL1 manifest does not list $n")
    end
    println("sealed HL1 inputs verified: ",join(sort(names),", "))
end
"Verify registered.sha256 of this study against the digest given at launch, then every file it lists."
function check_registered(digest)
    p=here2("registered.sha256")
    sha(p)==digest || error("registration digest differs")
    n=0
    for line in eachline(p)
        d,f=split(line," *";limit=2)
        sha(normpath(joinpath(S2,f)))==d || error("registered file changed: $f")
        n+=1
    end
    println("registration verified: $n files, $digest")
end
"(au, restart, sweeps, vcycles) of every setting; the first is HL1's baseline."
const SETTINGS=[(0.8,30,1,1),(0.9,30,1,1),(0.95,30,1,1),(0.99,30,1,1),(0.8,60,1,1),(0.95,60,1,1),(0.99,60,1,1),
                (0.99,120,1,1),(0.99,30,2,1),(0.99,30,1,2)]
label(s)="au$(s[1])_r$(s[2])_s$(s[3])_v$(s[4])"
knobs_of(s)=Dict("PB_CPL_AU"=>string(s[1]),"PB_CPL_RESTART"=>string(s[2]),"PB_CPL_SWEEPS"=>string(s[3]),
                 "PB_CPL_VCYCLES"=>string(s[4]))
"""PLAN.md section 3's rule. `rows`: (case,dt,setting,converged,seconds) of the frozen systems. `step(setting,dt)`: true when
a real solver step of that size on the main case had no failed linear solve (called only where the rule needs it, and for
the baseline at every size). Returns (candidate or nothing, message, ranking)."""
function choose(rows,step;main="dense",guard="lab")
    base=first(SETTINGS)
    pick(c,s)=sort([r for r in rows if r.case==c && r.setting==s];by=r->r.dt)
    dts=[r.dt for r in pick(main,base)]
    reach(s)=(d=0.0;for r in pick(main,s);r.converged || break;d=r.dt;end;d)
    cost(s,d)=sum(r.seconds for r in pick(main,s) if r.dt<=d)
    guardok(s)=all(!b.converged || r.converged for (b,r) in zip(pick(guard,base),pick(guard,s)))
    bstep=Dict(d=>step(base,d) for d in dts)                      # a record at every size
    bd=0.0;for d in dts;(reach(base)>=d && bstep[d]) || break;bd=d;end
    ranking=NamedTuple[]
    for d in reverse(dts)
        d>=bd || break
        for s in sort([s for s in SETTINGS if s!=base && guardok(s) && reach(s)>=d];by=s->cost(s,d))
            d==bd && cost(s,d)>cost(base,d)/1.5 && continue
            ok=step(s,d);push!(ranking,(;setting=s,dt=d,ok))
            ok && return s,"candidate at step $d, baseline reaches $bd",ranking
        end
    end
    nothing,bd>=.0625 ? "stall not reproduced by Stage A" : "no candidate",ranking
end
"The registered marches."
const JOBS=Dict(
    "b_base"=>(case="dense",warm=true,cap=240.0,cand=false),"b_cand"=>(case="dense",warm=true,cap=240.0,cand=true),
    "c_lab"=>(case="lab",warm=false,cap=4850.0,cand=true),"c_dense"=>(case="dense",warm=false,cap=15000.0,cand=true))
"The newest finished attempt of a job or of Stage A (the relaunch when there is one)."
attempt(j,f="result.toml")=(d=[n for n in (j*"_r2",j) if isfile(here2(n,f))];isempty(d) ? error("$j has no $f") : first(d))
"A relaunch (second name `_r2`) needs its log entry first."
relaunch_logged(name)=!endswith(name,"_r2") || occursin("RELAUNCH $name",read(here2("STUDY_LOG.md"),String)) || error("a relaunch needs its log entry first")
save_candidate(dir,c)=write(joinpath(dir,"candidate.toml"),"setting = [$(join(c,", "))]\n")
load_candidate(dir)=(c=TOML.parsefile(joinpath(dir,"candidate.toml"))["setting"];(Float64(c[1]),Int(c[2]),Int(c[3]),Int(c[4])))
"Section 3's rule applied to the two tables that Stage A wrote in `dir`."
function choose_from(dir;main="dense",guard="lab")
    cells(f)=(l=readlines(joinpath(dir,f));h=split(l[1],',');[Dict(zip(h,split(x,','))) for x in l[2:end]])
    set(r)=(parse(Float64,r["au"]),parse(Int,r["restart"]),parse(Int,r["sweeps"]),parse(Int,r["vcycles"]))
    rows=[(;case=r["case"],dt=parse(Float64,r["dt"]),setting=set(r),converged=r["converged"]=="true",seconds=parse(Float64,r["seconds"]))
          for r in cells("probe.csv") if r["control"]=="true"]
    steps=Dict((r["case"],set(r),parse(Float64,r["dt"]))=>r["linear_ok"]=="true" for r in cells("steps.csv"))
    choose(rows,(s,d)->steps[(main,s,d)];main,guard)
end
"The registered candidate: the rule applied again to Stage A's tables, which must agree with the file Stage A wrote."
function candidate()
    dir=here2(attempt("probe","candidate.toml"));c,msg,_=choose_from(dir)
    c===nothing && error("Stage A gave no candidate: $msg")
    c==load_candidate(dir) || error("candidate.toml differs from the rule's choice")
    println("candidate ",label(c),", ",msg)
    c
end
"HL1's Lab case on the app's 3,840-cell smoke mesh, for software checks."
function smokeconf()
    c=TOML.parsefile(hl1("lab.toml"));c["mesh"]="64,40,1e-3,1.30,40,16";c["le_ds"]=0.0
    delete!(c["knobs"],"PB_MESH_REMAP");delete!(c["knobs"],"PB_MESH_REMAP_LAW")
    c
end
