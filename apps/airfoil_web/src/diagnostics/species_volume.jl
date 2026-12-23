# Reuse the same admitted pressure inversion as the tunnel inventory. Limit
# host transfers to physical cells at the saved force cadence. Ghost values
# and reference composition are not current vapor fractions.
module SpeciesVolume
include(joinpath(@__DIR__,"..","..","..","..","tools","cmesh_species_diagnostics.jl"))

function block(q)
    s=q.solver
    t=q.tem
    t.eos==1 && t.wallis==1 && t.vaploc==1 && t.lq>=0 && t.ncg==0 ||
        throw(ArgumentError("Volume diagnostics need the local-pressure Species model"))
    ni,nj,g=Int(s.NI),Int(s.NJ),Int(s.g)
    pressure=Array(view(q.pressure,g+1:g+ni,g+1:g+nj))
    U=q.conserved.U
    rho=Array(view(U,:,:,1))
    vapor=Array(view(U,:,:,4))
    cells=Array(s.vol)
    size(pressure)==size(rho)==size(vapor)==size(cells)==(ni,nj) ||
        throw(DimensionMismatch("Species cell volumes"))
    volume=0.
    closure=0.
    peak=0.
    for i in eachindex(cells)
        v=cells[i]
        isfinite(v) && v>0 || throw(ArgumentError("Invalid Species cell volume"))
        state=_cmesh_species_phase_volumes(rho[i],vapor[i],pressure[i],t.p_v,t.a2l,t.rho_l_sat,t.rho_v_sat,t.psm,t.lq)
        volume+=state.beta*v
        closure=max(closure,abs(state.phase_volume_sum-1))
        peak=max(peak,state.beta)
    end
    (;volume,closure,peak)
end
function inventory(c)
    a=block(c)
    isnothing(c.strip) && return a
    b=block(c.strip)
    (;volume=a.volume+b.volume,closure=max(a.closure,b.closure),peak=max(a.peak,b.peak))
end
end
