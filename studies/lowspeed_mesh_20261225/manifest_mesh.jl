# Renews the solver's file list for the smooth mesh refinement:  manifest_mesh.jl <repo>. Only the files this change touched may differ from the list.
using SHA,TOML
const R=ARGS[1];const D=joinpath(R,"solvers","pbcav_s1030");h(p)=bytes2hex(open(sha256,p));const MINE=["src/cmesh/cmesh_gen.jl","src/pbcav/PBCav.jl","src/pbcav/knobs.jl","tools/pbcav_driver.jl"];const NEW="src/pbcav/mesh_refine_curve.jl"
man=joinpath(R,"apps","airfoil_web","manifests","lowspeed_snapshot_manifest_s1030.toml");old=TOML.parsefile(man);t=read(man,String)
for (f,x) in old["sha256"];p=joinpath(D,f);isfile(p) || (println("not installed: ",f);continue);n=h(p);n==x && continue;f in MINE || f==NEW || error("$f differs and is not part of this change");global t=replace(t,"\"$f\" = \"$x\""=>"\"$f\" = \"$n\"");println("renewed ",f);end
haskey(old["sha256"],NEW) || (t=replace(t,r"(?m)^(\"src/pbcav/mesh_remap)"=>SubstitutionString("\"$NEW\" = \"$(h(joinpath(D,NEW)))\"\r\n\\1");count=1))
if !occursin("smooth-refinement-20261225",old["revision"])
    t=replace(t,r"(?m)^(revision = \"[^\"\r\n]*)\""=>s"\1+smooth-refinement-20261225\"");t=replace(t,r"(?m)^(local_changes = \"[^\"\r\n]*)\""=>s"\1 2026-12-25: opt-in PB_MESH_REFINE=curve, new mesh levels on the section's own curve (mesh_refine_curve.jl); the strip's check allows for the rounding of its coordinates; meshes without the option are unchanged.\"")
end
write(man,t);n=TOML.parsefile(man);bad=[f for (f,x) in n["sha256"] if isfile(joinpath(D,f)) && h(joinpath(D,f))!=x];println(isempty(bad) ? "manifest matches every installed file" : bad);println(haskey(n["sha256"],NEW)," ",last(n["revision"],80))
