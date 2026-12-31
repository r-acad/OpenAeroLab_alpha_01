# manifest_el.jl <repo> <revision tag> <sentence>: renews the solver's file list: changed files, new files under src/pbcav, removed ones; prints each
using SHA,TOML
const R=ARGS[1];const D=joinpath(R,"solvers","pbcav_s1030");h(p)=bytes2hex(open(sha256,p));man=joinpath(R,"apps","airfoil_web","manifests","lowspeed_snapshot_manifest_s1030.toml");old=TOML.parsefile(man);t=read(man,String);nl=occursin("\r\n",t) ? "\r\n" : "\n"
i=findfirst("[sha256]",t);head=t[1:last(i)];list=Dict{String,String}(old["sha256"])
for f in readdir(joinpath(D,"src","pbcav"));endswith(f,".jl") && !startswith(f,"test_") && !haskey(list,"src/pbcav/"*f) && (println("new ",f);list["src/pbcav/"*f]="");end
for f in collect(keys(list));p=joinpath(D,f);if !isfile(p);(occursin("/test/",f) || startswith(basename(f),"test_")) || (println("gone ",f);delete!(list,f));continue;end;n=h(p);n==list[f] || (list[f]=="" || println("renewed ",f);list[f]=n);end
if !occursin(ARGS[2],old["revision"]);head=replace(head,r"(?m)^(revision = \"[^\"\r\n]*)\""=>SubstitutionString("\\1+$(ARGS[2])\""));head=replace(head,r"(?m)^(local_changes = \"[^\"\r\n]*)\""=>SubstitutionString("\\1 $(ARGS[3])\""));end
write(man,head*nl*join(("\"$f\" = \"$(list[f])\"" for f in sort!(collect(keys(list)))),nl)*nl);n=TOML.parsefile(man);bad=[f for (f,x) in n["sha256"] if isfile(joinpath(D,f)) && h(joinpath(D,f))!=x];println(isempty(bad) ? "manifest matches every installed file" : bad," ",last(n["revision"],70))
