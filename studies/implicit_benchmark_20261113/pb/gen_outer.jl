src=readlines(ARGS[1])
i0=findfirst(l->startswith(l,"function coupled_outer!("),src)
i1=i0+findfirst(==("end"),src[i0+1:end])
body=src[i0:i1]
old="        R = max(resmom/cfg.mom_tol, theta/cfg.theta_tol)"
k=findfirst(==(old),body);k===nothing&&error("acceptance line not found")
body[k]="        R = max(resmom/(LAB_ACCEPT[]*cfg.mom_tol), theta/cfg.theta_tol)   # LAB: the momentum acceptance threshold is LAB_ACCEPT x the linear goal"
old2="                why = _komega_step_update!(w, m, st, bc, cfg, titer, tres)"
k2=findfirst(==(old2),body);k2===nothing&&error("k-omega update line not found")
body[k2]="                dts = st.dt; isnan(LAB_DT_TURB[]) || (st.dt = LAB_DT_TURB[])   # LAB: k-omega has its own step
                why = _komega_step_update!(w, m, st, bc, cfg, titer, tres); st.dt = dts"
head=["# Prototype (private): coupled_outer! of the public linsolve_coupled.jl (commit 9cdb9d2, lines $(i0)-$(i1)) copied verbatim with TWO changes, the first",
"# marked LAB: the momentum part of the step's acceptance test is measured against LAB_ACCEPT x mom_tol instead of mom_tol.",
"# mom_tol keeps its other role (the row scaling and so the goal of the linear solve). LAB_ACCEPT = 1 is the public function.",
"# Replaces the public method IN THE LAB PROCESS ONLY (a method overwrite). Regenerate if the public function changes.",
"# SECOND CHANGE, marked LAB: the k-omega update of an accepted step runs with st.dt = LAB_DT_TURB (NaN: st.dt, the public step).",
"const LAB_ACCEPT=Ref(1.0)","const LAB_DT_TURB=Ref(NaN)",""]
write(ARGS[2],join(vcat(head,body),"\n")*"\n")
println("wrote ",ARGS[2],": ",length(body)," lines copied")
