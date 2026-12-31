# Renews the solver's file list for the split line solver:  manifest_split.jl <repo>. Only the files this change touched may differ from the list.
using SHA,TOML
const R=ARGS[1];const D=joinpath(R,"solvers","pbcav_s1030");h(p)=bytes2hex(open(sha256,p));const MINE=["src/pbcav/"*f for f in ("linsolve_lines.jl","linsolve_mg.jl","pimple.jl","knobs.jl","linsolve_coupled.jl","mesh_remap.jl","steady_march.jl","assemble_komega.jl","src/gpu_precompile_workload.jl","src/PBCavNativeCache.jl")]
man=joinpath(R,"apps","airfoil_web","manifests","lowspeed_snapshot_manifest_s1030.toml");old=TOML.parsefile(man);t=read(man,String)
for (f,x) in old["sha256"];p=joinpath(D,f);isfile(p) || (println("not installed: ",f);continue);n=h(p);n==x && continue;f in MINE || error("$f differs and is not part of this change");global t=replace(t,"\"$f\" = \"$x\""=>"\"$f\" = \"$n\"");println("renewed ",f);end
if !occursin("line-split-20261223",old["revision"])
    t=replace(t,r"(?m)^(revision = \"[^\"\r\n]*)\""=>s"\1+line-split-20261223\"");t=replace(t,r"(?m)^(local_changes = \"[^\"\r\n]*)\""=>s"\1 2026-12-23: opt-in line solver pcr_split, long lines cut into interleaved parts; the other line solvers are unchanged; coarsest pressure line up to 2,048 cells (was 700); the start of meshes above 400,000 cells passes through two coarser meshes.\"")
end
write(man,t);n=TOML.parsefile(man);bad=[f for (f,x) in n["sha256"] if isfile(joinpath(D,f)) && h(joinpath(D,f))!=x];println(isempty(bad) ? "manifest matches every installed file" : bad);println(last(n["revision"],80))
