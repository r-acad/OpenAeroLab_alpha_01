#!/bin/bash
# NACA 0012 at 0 degrees, Re 6 million: the older cavitation solver, on an NVIDIA card, from the repository's folder.
# The settings are those of 1 October 2026; the recipe has not been tried with the present version. The run took 82 minutes.
# Coarser wall cells: TOPO_MESH=256,110,1.33e-5,1.20,80,64 and 256,104,2.74e-5,1.20,80,64.
export TOPO_FOIL=Validation/hydrofoil_and_cavitation/naca0012_older_solver/setup/naca0012_sharp.dat TOPO_SPECIES=1 TOPO_SPECIES_RECON=1 TOPO_GLOBALDT=1 TOPO_SPECIES_ADMISSION=deferred TOPO_SPECIES_FLUX=ausm TOPO_SPECIES_EOS=single TOPO_OUTLET_PRESSURE=ambient
export TOPO_A2L=1.4 TOPO_RATIO=100 TOPO_RK_INCREMENTAL=1 TOPO_CAV=4 TOPO_CAV_WARM=4 TOPO_CPROD=300 TOPO_CDEST=5 TOPO_SPECIES_CLOCK_MARGIN=0.9 CAV_MOVIE_MAKIE=0 CAV_MOVIE_TG=0
export TOPO_MESH=256,128,2.0e-6,1.20,80,64 TOPO_MESH_LE_DS=1.5e-3 TOPO_CHANNEL_H=20 TOPO_CHANNEL_XMIN=-20 TOPO_CHANNEL_XMAX=10.5 TOPO_ALPHA=0 TOPO_MACH=0.15 TOPO_RE=6e6
export TOPO_SST=1 TOPO_SST_TU_INF=5.164e-4 TOPO_SST_MUT_RATIO=0.009 TOPO_SPECIES_IMEX=1 TOPO_CFL=0.45 TOPO_SPECIES_CFL_MAX=0.9 TOPO_INIT=panel CAV_MOVIE_OUT_DIR=my_results
julia --startup-file=no -O3 --threads=1 --project=src tools/cmesh_cav_movie.jl 12 8 0 80   # cavitation number, chord times, none, pictures
