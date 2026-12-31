# Follow the Lab DAT import, resolution and worker preparation exactly, including its header.
function roundtrip(foil,scratch)
    A=AirfoilWeb
    B=A.CFDBackend
    J=A.AirfoilJXBackend
    source=J.import_dat(read(foil,String),"naca0012-sharp.dat")["airfoil"]
    mktempdir(scratch) do dir
        src=joinpath(dir,"airfoil.dat")
        A._save_geometry(J.resolve_airfoil(source).airfoil,src)
        flow=B._lowspeed_resolve_flow(source,src,Dict{String,Any}())
        @assert flow["lowspeed_topology"]=="sharp"
        file,meta=B._lowspeed_geometry(Dict("airfoil"=>source),src,dir,dirname(dirname(foil)))
        @assert meta["transform"]=="none"
        ref=B.CMeshGen.read_airfoil_dat(foil)
        built=B.CMeshGen.read_airfoil_dat(file)
        @assert built.x==ref.x && built.y==ref.y && length(ref.x)==1201
        bytes2hex(sha256(read(file)))
    end
end
