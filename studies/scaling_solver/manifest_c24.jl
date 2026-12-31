# Renews the solver's file list for the changes of 24 Dec 2026 (edit_c24.jl):  manifest_c24.jl <repo>. Only the files this change touched may differ from the list.
using SHA,TOML
const R=ARGS[1];const D=joinpath(R,"solvers","pbcav_s1030");h(p)=bytes2hex(open(sha256,p));const MINE=["src/pbcav/"*f for f in ("assemble_komega.jl","freeair.jl","knobs.jl","linsolve_coupled.jl","pimple.jl","steady_march.jl")]
man=joinpath(R,"apps","airfoil_web","manifests","lowspeed_snapshot_manifest_s1030.toml");old=TOML.parsefile(man);t=read(man,String)
for (f,x) in old["sha256"];p=joinpath(D,f);isfile(p) || (println("not installed: ",f);continue);n=h(p);n==x && continue;f in MINE || error("$f differs and is not part of this change");global t=replace(t,"\"$f\" = \"$x\""=>"\"$f\" = \"$n\"");println("renewed ",f);end
if !occursin("mesh-factor-20261224",old["revision"])
    t=replace(t,r"(?m)^(revision = \"[^\"\r\n]*)\""=>s"\1+mesh-factor-20261224\"");t=replace(t,r"(?m)^(local_changes = \"[^\"\r\n]*)\""=>s"\1 2026-12-24: opt-in PB_CPL_AU=mesh, the coupled preconditioner's factor from the cell count; a relative goal of 1e-5 for the steady mode's coupled solves; opt-in PB_SST_LAMINAR, a laminar layer ahead of given stations; the time march is unchanged.\"")
end
write(man,t);n=TOML.parsefile(man);bad=[f for (f,x) in n["sha256"] if isfile(joinpath(D,f)) && h(joinpath(D,f))!=x];println(isempty(bad) ? "manifest matches every installed file" : bad);println(last(n["revision"],80))
