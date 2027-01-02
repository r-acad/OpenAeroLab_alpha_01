#!/bin/bash
# NACA 0012 at Re 1000: the older cavitation solver, on an NVIDIA card, from the repository's folder.
# The settings are those of 14 September 2026; the recipe has not been tried with the present version. 20 passages of the stream took about 3 hours.
# For 20 degrees: TOPO_ALPHA=20 and TOPO_MESH=256,96,5e-4,1.20,160. To go on from a finished run: CAV_MOVIE_RESTART=<its last checkpoint>.
export TOPO_FOIL=Validation/hydrofoil_and_cavitation/naca0012_re1000_wake/setup/naca0012.dat TOPO_SPECIES=1 TOPO_SPECIES_RECON=1 TOPO_GLOBALDT=1 TOPO_SPECIES_ADMISSION=deferred TOPO_SPECIES_FLUX=ausm TOPO_SPECIES_EOS=single TOPO_OUTLET_PRESSURE=ambient
export TOPO_A2L=1.4 TOPO_RATIO=100 TOPO_RK_INCREMENTAL=1 TOPO_CAV=4 TOPO_CAV_WARM=4 TOPO_CPROD=300 TOPO_CDEST=5 TOPO_SPECIES_CLOCK_MARGIN=0.9 CAV_MOVIE_MAKIE=0 CAV_MOVIE_TG=0
export TOPO_MESH=256,96,1e-3,1.20,80 TOPO_CHANNEL_H=8 TOPO_CHANNEL_XMIN=-8 TOPO_CHANNEL_XMAX=18 TOPO_ALPHA=10 TOPO_MACH=0.2 TOPO_RE=1000 TOPO_SST=0 TOPO_CFL=0.30 CAV_MOVIE_OUT_DIR=my_results
julia --startup-file=no -O3 --threads=1 --project=src tools/cmesh_cav_movie.jl 6 40 0 400   # cavitation number, chord times, none, pictures
