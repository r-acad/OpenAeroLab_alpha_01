# The candidate's steady-mode test as the public test (header and solver path of the repository).   julia install_test.jl <repo>
s=replace(read(joinpath(@__DIR__,"pbcav_steady_march.jl"),String),"\r\n"=>"\n")
a="# The steady mode of the free-air run (steady_march.jl; PB_MARCH=steady). Installed, this file belongs in tools/tests.\nconst SOLVER = get(ENV, \"SOLVER\", normpath(joinpath(@__DIR__, \"pbcav\")))\n"
b="# The steady mode of the free-air run (steady_march.jl; PB_MARCH=steady). CPU, about six minutes with 8 threads.\n#   julia --startup-file=no --threads=8 --project=solvers/pbcav_s1030/src/pbcav tools/tests/pbcav_steady_march.jl\nconst SOLVER = get(ENV, \"SOLVER\", normpath(joinpath(@__DIR__, \"..\", \"..\", \"solvers\", \"pbcav_s1030\")))\n"
length(findall(a,s))==1 || error("header not found");p=joinpath(ARGS[1],"tools","tests","pbcav_steady_march.jl");crlf=occursin("\r\n",read(p,String));s=replace(s,a=>b)
write(p,crlf ? replace(s,"\n"=>"\r\n") : s);println("installed ",p)
