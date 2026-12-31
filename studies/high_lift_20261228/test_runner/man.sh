#!/bin/bash
# renew the manifest of the branch el1 from the committed one
cd <workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE/el1
julia --startup-file=no ../../validation/high_lift_20261228/hybrid/manifest_el.jl $(cygpath -m $PWD) multi-element-20261229 "2026-12-29: sections of several elements (slats and slotted flaps): wall blocks with wake strips, free four-sided cells between them, a general pressure multigrid for such meshes, sweeps of the angle; Spalart-Allmaras as an option (PB_TURBULENCE = sa). Meshes and results of single sections with the SST model are unchanged."
