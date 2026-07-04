#!/bin/bash
# DecoratedGraphene DQMC timing benchmark.
#
# Runs a small, fixed number of sweeps (finite-T, Ltau=0, static observables
# only) across a grid of lattice size (L1), hybridization (Ham_Vhyb) and
# interaction (Ham_U), at two inverse temperatures, to (a) sanity-check
# sign-freeness across the parameter range and (b) measure how wall-clock
# cost scales with L1 and beta, for extrapolating to production run sizes.
#
# Bipartiteness check (prerequisite for the sign-free argument to apply):
# verified computationally (BFS 2-coloring of the periodic A-B honeycomb
# graph) for L1 = 2..8, including odd sizes -- the honeycomb loops always
# close with an even bond count (2*L1) regardless of parity, so odd L1 is
# fine here (unlike the projector case, which additionally needs Ndim even
# for exact half filling).
#
# Usage: run from anywhere; writes one subdirectory per (beta,L1,V,U)
# combination under $OUTDIR, and a combined timing CSV.
#
# Requires ALF.out already built (source configure.sh GNU noMPI HDF5 &&
# make program) and Scripts_and_Parameters_files/Start/seeds as a template.

set -e

ALF_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ALF="$ALF_ROOT/Prog/ALF.out"
SEEDS="$ALF_ROOT/Scripts_and_Parameters_files/Start/seeds"
OUTDIR="${1:-./dg_timing_bench}"

NSWEEP=20
NBIN=1
DTAU=0.1d0

mkdir -p "$OUTDIR"
CSV="$OUTDIR/timing_combined.csv"
echo "beta,L1,V,U,CPU_time_s,wall_s" > "$CSV"

for BETA in 2.0 5.0; do
  for L1 in 2 3 4 5 6; do
    for V in 0.5 4.0; do
      for U in 1.0 3.0; do
        DIR="$OUTDIR/beta${BETA}_L${L1}_V${V}_U${U}"
        mkdir -p "$DIR"
        cd "$DIR"
        cp "$SEEDS" .
        cat > parameters <<EOF
&VAR_ham_name
ham_name = "DecoratedGraphene"
/

&VAR_lattice
L1    = $L1
Model = ""
/

&VAR_Model_Generic
Theta = 10.d0
/

&VAR_QMC
Nwrap   = 10
NSweep  = $NSWEEP
NBin    = $NBIN
Ltau    = 0
LOBS_ST = 0
LOBS_EN = 0
CPU_MAX = 0.0
/

&VAR_DecoratedGraphene
Ham_T    = 1.d0
Ham_Vhyb = $V
Ham_U    = $U
Ham_Pert = 0.1d0
Dtau     = $DTAU
Beta     = ${BETA}d0
/
EOF
        START=$(date +%s.%N)
        "$ALF" > out.log 2>&1
        END=$(date +%s.%N)
        WALL=$(echo "$END - $START" | bc)
        CPU=$(grep "CPU Time" info | tail -1 | awk -F: '{print $2}' | xargs)
        echo "$BETA,$L1,$V,$U,$CPU,$WALL" >> "$CSV"
        echo "beta=$BETA L1=$L1 V=$V U=$U -> CPU=${CPU}s wall=${WALL}s"
        cd - > /dev/null
      done
    done
  done
done

echo "Combined timing data written to $CSV"
