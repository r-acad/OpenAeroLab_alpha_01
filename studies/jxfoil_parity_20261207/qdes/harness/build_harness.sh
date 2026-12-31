#!/bin/bash
# Builds the QDES test harness of stage 7: XFOIL's headless objects with xqdes.f replaced by the copy that has the three added
# keyboard commands (make_harness.jl). Output (disposable, rebuilt by this script): TEMP_DELETEABLE/jxfoil_parity/qdes_build/xfoil_qdes.exe
#   bash build_harness.sh
P="$(cd "$(dirname "$0")/../../../.." && pwd)"           # the private tree
X="$P/Xfoil_code_2026_10_18_BASELINE/SCRATCH"; B="$P/TEMP_DELETEABLE/jxfoil_parity/qdes_build"
export PATH="<home>/perl/c/bin:$PATH"
mkdir -p "$B" && cd "$B" || exit 1
julia --startup-file=no "$P/validation/jxfoil_parity_20261207/qdes/harness/make_harness.jl" "$X/original_xfoil/src/xqdes.f" xqdes_h.f || exit 1
F="-O2 -std=legacy -ffixed-line-length-none -fallow-argument-mismatch -fno-range-check"
gfortran $F -I"$X/original_xfoil/src" -c xqdes_h.f -o xqdes_h.o || exit 1
gfortran -o xfoil_qdes.exe xqdes_h.o $(ls "$X"/build/obj/*_x.o | grep -v xqdes_x.o) "$X/build/libPlt_headless.a" || exit 1
ls -la xfoil_qdes.exe
