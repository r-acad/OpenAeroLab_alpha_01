# The marched airfoil mesher is public since 14 Nov 2026: src/cmesh/cmesh_marched.jl (CMeshGen.marched_airfoil_mesh).
# This file keeps the private drivers' name for it. The prototype it was written from is mesh_regular_prototype_frozen.jl.
regular_transonic_mesh(af;kwargs...)=CMeshGen.marched_airfoil_mesh(af;kwargs...)
