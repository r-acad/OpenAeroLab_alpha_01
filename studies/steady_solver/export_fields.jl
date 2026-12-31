# The final fields of finished benchmark runs as plain arrays on the C block, for plot_fields.jl.
#   julia --project=pbcav/src/pbcav export_fields.jl <new tag> <case> steady <output file> <finished tag> ...     (OUTROOT as for bench.jl)
const TAGS=ARGS[5:end];const DEST=ARGS[4];const ROOT=ENV["OUTROOT"];deleteat!(ARGS,4:length(ARGS))
include("setup.jl")
m=P.build_faces(BL;backend=CPU());d=Dict{String,Any}("X"=>BL.X,"Y"=>BL.Y,"NIW"=>BL.NIW,"NIF"=>BL.NIF,"mu"=>1/K["PB_RE"],"runs"=>Any[])
for t in TAGS
    s=open(deserialize,joinpath(ROOT,t,"state.jls"));r=TOML.parsefile(joinpath(ROOT,t,"summary.toml"));r["cells"]==m.nc || error("$t: other mesh")
    at(f)=[P.lev(s[f],2)[P.cell_index(m,0,i,j)] for i in 1:BL.NI,j in 1:BL.NJ]
    push!(d["runs"],Dict("tag"=>t,"alpha"=>r["alpha"],"CL"=>r["CL"],"CD"=>r["CD"],"outcome"=>r["outcome"],"wall"=>r["wall_with_levels"],"u"=>at("ux"),"v"=>at("uy"),"p"=>at("p"),"mut"=>at("mut")))
end
open(io->serialize(io,d),DEST,"w");println("written ",DEST," ",filesize(DEST))
