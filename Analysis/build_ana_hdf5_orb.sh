#!/usr/bin/env bash
# Build Analysis/ana_hdf5_orb.out (orbital-resolved time-displaced analysis).
# NOT upstream ALF; lives on DecoratedGrapheneClaude so Analysis/Makefile is untouched.
#
# Prerequisites, from the ALF root:
#     source configure.sh GNU noMPI HDF5      # or: Intel MPI HDF5 on the cluster
#     make ana                                # builds ana_mod.o & friends we link against
# then:
#     bash Analysis/build_ana_hdf5_orb.sh
set -euo pipefail
cd "$(dirname "$0")"

: "${ALF_FC:?run 'source configure.sh ... HDF5' first}"
: "${ALF_FLAGS_ANA:?run 'source configure.sh ... HDF5' first}"
case "$ALF_FLAGS_ANA" in *DHDF5*) ;; *) echo "configure.sh was not run with HDF5" >&2; exit 1;; esac
for o in Predefined_Latt_mod.o ana_mod.o maxent_wrapper_mod.o; do
    [[ -f $o ]] || { echo "missing $o -- run 'make ana' in the ALF root first" >&2; exit 1; }
done

# shellcheck disable=SC2086
$ALF_FC -c -o ana_orb_mod.o  $ALF_FLAGS_ANA ana_orb_mod.F90
# shellcheck disable=SC2086
$ALF_FC -c -o ana_hdf5_orb.o $ALF_FLAGS_ANA ana_hdf5_orb.F90
# shellcheck disable=SC2086
$ALF_FC -o ana_hdf5_orb.out Predefined_Latt_mod.o ana_mod.o maxent_wrapper_mod.o \
        ana_orb_mod.o ana_hdf5_orb.o $ALF_LIB
echo "built $(pwd)/ana_hdf5_orb.out"
