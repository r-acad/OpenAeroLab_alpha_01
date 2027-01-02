# dump_rows.jl <repository with the option> <section.dat> <folder> : Fine's mesh as it is and with the rows of b7w, as the files draw_rows.jl reads
const R, FOIL, OUT = ARGS; include(joinpath(R, "solvers", "pbcav_s1030", "src", "pbcav", "PBCav.jl")); const P = PBCav
fine = Dict("PB_MESH"=>"640,134,1e-6,1.20,80,128", "PB_MESH_LE_DS"=>"1e-4", "PB_MESH_TE_BASE"=>"0", "PB_MESH_TE_DS"=>"5e-4", "PB_MESH_REMAP"=>"common", "PB_MESH_REMAP_LAW"=>"142,0,0",
            "PB_DOMAIN"=>"freeair", "PB_FOIL"=>FOIL, "PB_ALPHA"=>"4", "PB_RE"=>"4e6")
mkpath(OUT)
for (name, zones) in (("today", ""), ("b7w", "1.12;0.05,1.07;10,1.2"))
    K, src = P.read_knobs(merge(fine, Dict("PB_MESH_REMAP_ZONES"=>zones))); raw = P.cblocks(P.generate_v1(P.mesh_call(K, src)); label="draw"); b = P.remap_columns(raw, P.remap_spec(K)).blocks
    open(io -> (write(io, Int64[size(b.X)..., b.NIW, b.NIF]); write(io, b.X); write(io, b.Y)), joinpath(OUT, name * ".bin"), "w"); println(name, " ", size(b.X), " cells ", b.NI*b.NJ)
end
