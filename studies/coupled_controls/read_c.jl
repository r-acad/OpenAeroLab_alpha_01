# Stage C, with HL1's own admission (cfd_admit), grid check and metric. Included after them by read.jl and read_test.jl.
# Returns "PASS" or "FAIL" for the Lab control, "SCORED" or "EXCLUDED" for the refined grid.
function read_c(grid,dir,log)
    t=TOML.parsefile(joinpath(dir,"result.toml"));ref=TOML.parsefile(hl1("lab","result.toml"))
    flags=copy(cfd_admit(t,dir).flags)
    isempty(t["warm_start_source"]) || push!(flags,"not a cold start")
    meshkeys(t,log)==check_grids()[only(findall(==(grid),grids))] || push!(flags,"grid differs from HL1's preflight")
    println(basename(dir)," ",t["outcome"]," steps ",t["steps"]," march ",t["march_wall_seconds"]," s, residuals ",
            (t["steady_residual"],t["steady_k"],t["steady_w"]),isempty(flags) ? "" : ", DIAGNOSTIC ONLY",", CL ",t["cl"]," CD ",t["cd"],
            " CDp ",t["cd_pressure"]," CDf ",t["cd_friction"],", yplus median ",t["yplus_median"]," max ",t["yplus_max"],
            ", linear failures ",linear_failures(dir))
    println("admission flags ",flags,"; October's settling check ",settled(dir))
    if grid=="lab"
        isempty(flags) || (println("LAB CONTROL FAIL, not admitted");return "FAIL")
        dcl=t["cl"]-ref["cl"];dcd=t["cd"]-ref["cd"]
        ok=abs(dcl)<=1e-5 && abs(dcd)<=1e-6;q=t["march_wall_seconds"]/ref["march_wall_seconds"]
        println("against HL1 Lab: dCL ",dcl,", dCD ",dcd,", march time ratio ",q,ok && q<=1/1.25 ? ", fast enough to propose as a default" : "")
        println("LAB CONTROL ",ok ? "PASS" : "FAIL")
        return ok ? "PASS" : "FAIL"
    end
    isempty(flags) || (println("REFINED EXCLUDED, no score");return "EXCLUDED")
    foreach(println,compare(scored(ref),scored(t)))
    println("REFINED SCORED")
    "SCORED"
end
"A result with HL1's scores on the three grit curves, in the form HL1's `difference` takes."
scored(t)=(;cl=t["cl"],cd=t["cd"],cdp=t["cd_pressure"],cdf=t["cd_friction"],
    scores=(data=curves(ladfile);Dict(g=>compareforce(data[g],14.0,t["cl"],t["cd"]) for g in grits)))
"Lab to refined at 14 deg by HL1's metric, one block of lines per grit curve."
function compare(a,b)
    out=String[]
    for g in grits
        for (n,x) in (("Lab    ",a),("refined",b))
            s=x.scores[g];push!(out,"$n grit $g: dCL $(s.dcl), drag at angle $(s.pct) %, at equal lift $(s.matched) %, $(s.decision)")
        end
        d=difference(a,b,g)
        push!(out,"change  grit $g: CD $(d.change) %, dCL $(d.dcl), dCD $(d.dcd), dCDp $(d.dp), dCDf $(d.df), error at angle $(d.at_angle_pp) pp, "*
                  "at equal lift $(d.at_lift_pp) pp, HL1 flag (2 percent or changed decision) $(d.flag)")
    end
    out
end
"The registered reading of one Stage C job."
function read_stage_c(grid)
    job=grid=="lab" ? "c_lab" : "c_dense";name=attempt(job);registered_only(job,name)
    v=read_c(grid,here2(name),here2(name*".out"))
    v=="PASS" && write(here2("lab_pass.toml"),"result = \"$(sha(here2(name,"result.toml")))\"\n")
    v
end
