# Included into the warm worker's solver module before each job: the march file again when it has changed since it was loaded (development only).
let f=joinpath(@__DIR__,"pbcav","src","pbcav","steady_march.jl"),t=mtime(f)
    if t>get(Main.LOADED,f,Main.T_LOAD);Base.include(@__MODULE__,f);Main.LOADED[f]=t;println("steady_march.jl reloaded");end
end
