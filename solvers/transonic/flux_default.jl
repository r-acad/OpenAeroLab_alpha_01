# The face flux of the programs in this folder. The solver in src/ reads it from the environment once, when it is loaded, and its own
# default is the older half-range flux, which smears boundary layers at low speed (NACA 0012, Mach 0.15: drag about a fifth too high).
# The app has used `lowmach_shear` since November 2026 with the floors below; since 1 January 2027 these programs do the same.
# Call `flux_default!(number of mesh levels)` before the solver is included. What the user has named is never changed:
#   LUDWIG_KINETIC_FLUX                 a name of cmesh_flux_core.jl, or half_range (the same as empty) for the older flux
#   LUDWIG_KINETIC_SHEAR_FLOOR          floor on the finest mesh (0.15)
#   LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS   one floor per mesh level; coarse meshes settle in fewer steps with 0.3
function flux_default!(levels::Integer=1)
    if get(ENV, "LUDWIG_KINETIC_FLUX", "") == "half_range"; ENV["LUDWIG_KINETIC_FLUX"] = ""; end
    haskey(ENV, "LUDWIG_KINETIC_FLUX") && return ENV["LUDWIG_KINETIC_FLUX"]
    ENV["LUDWIG_KINETIC_FLUX"] = "lowmach_shear"; floor_ = get!(ENV, "LUDWIG_KINETIC_SHEAR_FLOOR", "0.15")
    levels > 1 && get!(ENV, "LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS", join([fill(max(0.3, parse(Float64, floor_)), levels - 1); parse(Float64, floor_)], ','))
    ENV["LUDWIG_KINETIC_FLUX"]
end

"What a run stores of its flux (summary.toml, settings): the name and the floor of the finest mesh."
flux_record(M) = Dict{String,Any}("flux" => M.kinetic_flux_name(), "shear_floor" => Float64(M._kinetic_shear_floor()))

"Say so when a stored run and this program do not use the same flux: its state is then a start, not a solution."
function flux_compare(M, settings, dir)
    here = flux_record(M)
    if !haskey(settings, "flux")
        println("note: $dir does not say which face flux it ran with (runs before January 2027); this program uses $(here["flux"]), floor $(here["shear_floor"])")
    elseif settings["flux"] != here["flux"] || (here["flux"] != "half_range" && settings["shear_floor"] != here["shear_floor"])
        @warn "$dir ran with the face flux $(settings["flux"]), floor $(settings["shear_floor"]); this program uses $(here["flux"]), floor $(here["shear_floor"]), so the stored state is not its solution. To match it, start with LUDWIG_KINETIC_FLUX=$(settings["flux"]) LUDWIG_KINETIC_SHEAR_FLOOR=$(settings["shear_floor"])"
    end
end
