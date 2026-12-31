using Test
priv=normpath(@__DIR__,"../..")
root="installed" in ARGS ? normpath(priv,"../01_PUBLIC_PROJECT_REPOSITORY") : joinpath(priv,"TEMP_DELETEABLE/section_evidence/candidate")
sets=Dict("water"=>["cmesh_species_ch_freestream","airfoil_mass_diagnostics"],
    "flow"=>["pbcav_rans_controls","pbcav_farfield_outflow","pbcav_sst_inner","pbcav_coupled_fgmres"],
    "air"=>["transonic_fixed_mesh_bc","ch_transonic_features","cmesh_kinetic_flux_variants","cmesh_sst_a1","cmesh_sst_limiter_band","cmesh_sa_comp"],
    "lab"=>["airfoil_newton_method","airfoil_experimental_admission","airfoil_workflow_component","web_markup","section_design","solver_fidelity","section_evidence"])
failed=String[]
for name in get(sets,ARGS[1],[ARGS[1]])
    mod=Module(gensym(),true,true)
    Core.eval(mod,:(include(p)=Base.include(@__MODULE__,p)))
    println("CHECK ",name)
    flush(stdout)
    try
        withenv("LUDWIG_PRIVATE_ROOT"=>priv) do
            Base.include(mod,joinpath(root,"tools","tests",name*".jl"))
        end
    catch err
        push!(failed,name)
        showerror(stderr,err,catch_backtrace())
        println(stderr)
    end
    flush(stdout); flush(stderr)
end
isempty(failed)||error("Failed: "*join(failed,", "))
println("REGRESSION OK")
