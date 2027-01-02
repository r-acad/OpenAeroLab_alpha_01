#!/bin/bash
# NACA 66(mod)-312 at 8 degrees, cavitation number 1.25, Re 0.8 million, tunnel 1.28 chords high: the older cavitation solver, on an NVIDIA card, from the repository's folder.
# The settings are those of 27 September 2026; the recipe has not been tried with the present version. The run took 6.2 hours.
# The run used the table of 2003 of the same authors; the file here is their table of 2004, scaled to chord 1 (the run did not scale: its section was 1.9 % longer).
export TOPO_FOIL=Validation/hydrofoil_and_cavitation/naca66mod312_older_solver/setup/naca66mod312.dat TOPO_SPECIES=1 TOPO_SPECIES_RECON=1 TOPO_GLOBALDT=1 TOPO_SPECIES_ADMISSION=deferred TOPO_SPECIES_FLUX=ausm TOPO_SPECIES_EOS=single TOPO_OUTLET_PRESSURE=ambient
export TOPO_A2L=1.4 TOPO_RATIO=100 TOPO_RK_INCREMENTAL=1 TOPO_CAV=4 TOPO_CAV_WARM=4 TOPO_CPROD=300 TOPO_CDEST=5 TOPO_SPECIES_CLOCK_MARGIN=0.9 CAV_MOVIE_MAKIE=0 CAV_MOVIE_TG=0
export TOPO_MESH=256,96,2.0e-4,1.20,80 TOPO_CHANNEL_H=1.28 TOPO_CHANNEL_XMIN=-1.3333333333333333 TOPO_CHANNEL_XMAX=5 TOPO_ALPHA=8 TOPO_MACH=0.2 TOPO_RE=8e5
export TOPO_SST=1 TOPO_CFL=0.30 TOPO_INIT=uniform TOPO_SPECIES_LEDGER=1 CAV_MOVIE_OUT_DIR=my_results
julia --startup-file=no -O3 --threads=1 --project=src tools/cmesh_cav_movie.jl 1.25 10 0 100   # cavitation number, chord times, none, pictures
