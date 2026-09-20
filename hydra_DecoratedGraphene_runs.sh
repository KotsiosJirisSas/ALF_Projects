#!/bin/bash
###############################################################################
# DecoratedGraphene DQMC run launcher (hydra)
#
# Usage:  bash hydra_DecoratedGraphene_runs.sh [options]
#
#   -m, --mode finite|projector   Finite-T (default) or projective T=0.
#                                 PROJECTOR HAS A KNOWN SIGN PROBLEM for this
#                                 model -- see the warning it prints.
#   -r, --ranks N                 Force MPI ranks per run (default: from Beta).
#   -t, --ltau 0|1                Time-displaced Green functions. 1 = charge gap.
#   -l, --label NAME              Master-directory label (default: auto).
#   -n, --dry-run                 Build the run tree, print submissions, submit
#                                 nothing. ALWAYS do this first.
#   -h, --help
#
# What it does:
#   1. copies Scripts_and_Parameters_files/Start_DecoratedGraphene/ into one
#      subdirectory per point of the parameter grid
#   2. rewrites each 'parameters' namelist IN THE CORRECT GROUP and verifies
#      every substitution landed
#   3. submits each run with addqueue
#
# Edit the grid in section 4. Everything else should stay put.
###############################################################################
set -euo pipefail

# -------- 1. Paths ---------------------------------------------------------
# ALF_DIR defaults to wherever this script lives, so a fresh clone needs no edit.
ALF_DIR="${ALF_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
TEMPLATE_DIR="${TEMPLATE_DIR:-$ALF_DIR/Scripts_and_Parameters_files/Start_DecoratedGraphene}"
ALF_BIN="$ALF_DIR/Prog/ALF.out"
MEMORY=0.5                      # GB per rank; DQMC here is <1 GB (Green ~9 MB at Ndim=768)

# -------- 2. Options -------------------------------------------------------
MODE="finite"
RANKS_OVERRIDE=""
LTAU=""
LABEL=""
DRY_RUN=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    -m|--mode)    MODE="$2";           shift 2 ;;
    -r|--ranks)   RANKS_OVERRIDE="$2"; shift 2 ;;
    -t|--ltau)    LTAU="$2";           shift 2 ;;
    -l|--label)   LABEL="$2";          shift 2 ;;
    -n|--dry-run) DRY_RUN=1;           shift   ;;
    -h|--help)    sed -n '2,28p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "Unknown option: $1  (try --help)" >&2; exit 1 ;;
  esac
done

case "$MODE" in
  finite)    PROJECTOR=".F." ;;
  projector) PROJECTOR=".T." ;;
  *) echo "Error: --mode must be 'finite' or 'projector'" >&2; exit 1 ;;
esac

# -------- 3. Default parameters --------------------------------------------
# Namelist group each one lives in -- DO NOT move entries between these two
# arrays. Beta and Dtau are in VAR_DecoratedGraphene for this model, NOT in
# VAR_Model_Generic, and L2/Lattice_type are not read at all (lattice is L1xL1).
# L1 MUST BE DIVISIBLE BY 3: otherwise the k-mesh contains no Dirac point, and
# the charge gap at small V is overestimated by ~3.5x (L1=4: 1.164 vs L1=6:
# 0.332 at U=1.6, V=0.5). L1=8 is still ~2x off -- it is divisibility, not size.
# 6 and 12 are also even, which the projector would need. Equal-time quantities
# are unaffected. See Prog/Hamiltonians/DecoratedGraphene_meanfield.py section 4.
#
# U = 1.6 (the paper's value) is the PRIMARY target, not U = 4: at U = 4 the
# honeycomb sector is already above its own U_c ~ 3.8, so both ends of the V
# axis are gapped by ordinary Mott physics whatever the flat band does, and the
# charge-gap test passes for the wrong reason. At U = 1.6 nothing gaps the A-B
# sector except flat-band magnetism, so the test is sharp.
#
# Beta = 20, NOT 5: T_MF ~ 0.25-0.3 at U = 1.6 and the true crossover T* is a
# factor 2-4 below that, so Beta = 5 (T = 0.2) sits in the local-moment
# paramagnet -- the regime where DMFT is at its BEST -- and would reproduce the
# DMFT picture for purely thermal reasons. At U = 4, Beta = 5 is fine (T_MF ~
# 0.85), which is why the existing U = 4 runs stand as a reference.
declare -A param_defaults=(
    [L1]="6"                # VAR_lattice          Ndim = 3*L1^2; keep 3 | L1
    [Ham_T]="1.d0"          # VAR_DecoratedGraphene  A-B hopping
    [Ham_Vhyb]="1.4d0"      # VAR_DecoratedGraphene  A-X hybridization: THE control axis
    [Ham_U]="1.6d0"         # VAR_DecoratedGraphene  Hubbard U on A, B and X alike
    [Ham_Pert]="0.1d0"      # VAR_DecoratedGraphene  trial-wavefunction only (projector)
    [Dtau]="0.1d0"          # VAR_DecoratedGraphene
    [Beta]="20.d0"          # VAR_DecoratedGraphene  see the note above
    [Theta]="10.d0"         # VAR_Model_Generic    projector only
    [NSweep]="128"          # VAR_QMC              per rank, before rank scaling
    [NBin]="256"            # VAR_QMC
    [Ltau]="0"              # VAR_QMC              1 = charge gap (expensive)
)
declare -A param_group=(
    [L1]="VAR_lattice"
    [Ham_T]="VAR_DecoratedGraphene"   [Ham_Vhyb]="VAR_DecoratedGraphene"
    [Ham_U]="VAR_DecoratedGraphene"   [Ham_Pert]="VAR_DecoratedGraphene"
    [Dtau]="VAR_DecoratedGraphene"    [Beta]="VAR_DecoratedGraphene"
    [Theta]="VAR_Model_Generic"
    [NSweep]="VAR_QMC"  [NBin]="VAR_QMC"  [Ltau]="VAR_QMC"
)
[[ -n "$LTAU" ]] && param_defaults[Ltau]="$LTAU"

# -------- 4. Parameter sweep  <<< EDIT HERE >>> ----------------------------
# Any 1-3 names from param_defaults. The V sweep is the physics axis: D_A,D_B,D_X
# vs Ham_Vhyb at fixed U locates V*, the X->B moment swap. Do that before Ltau=1.
#
# The grid is deliberately dense in 1.2-1.7 and sparse outside. The
# non-interacting flat-band weights put the crossing at V* = 1.422 (essentially
# L1-independent), HF puts it at 1.448 for U=1.6 and 1.542 for U=4, and the
# U=4 DQMC measured ~1.4 -- so the whole discrimination happens inside that
# window, and it is also where the Ltau=1 charge gap will need resolving.
varying_params=("Ham_Vhyb")
param_values_var_1=("0.6d0" "1.0d0" "1.2d0" "1.4d0" "1.5d0" "1.6d0" "2.0d0" "2.6d0")
param_values_var_2=()
param_values_var_3=()

# MPI ranks per Beta. Bins are AVERAGED over ranks (observables_mod.F90:425),
# so ranks buy statistics per bin, not more bins, and NSweep is divided below.
declare -A mpi_runners_for_beta=(
    ["5.d0"]=8    ["8.d0"]=16   ["10.d0"]=16  ["12.d0"]=16
    ["15.d0"]=32  ["20.d0"]=32  ["25.d0"]=32  ["30.d0"]=32
)
DEFAULT_RANKS=16

# -------- 5. Sanity checks -------------------------------------------------
[[ -x "$ALF_BIN" ]] || { echo "Error: $ALF_BIN missing. Build it:" >&2
                         echo "  source configure.sh Intel MPI HDF5 && make clean && make program" >&2
                         exit 1; }
[[ -d "$TEMPLATE_DIR" ]] || { echo "Error: template dir $TEMPLATE_DIR not found" >&2; exit 1; }
[[ -f "$TEMPLATE_DIR/parameters" && -f "$TEMPLATE_DIR/seeds" ]] || {
    echo "Error: template needs both 'parameters' and 'seeds'" >&2; exit 1; }

# L1 divisible by 3, so the k-mesh contains the Dirac points. Without them the
# charge gap at small V is ~3.5x too large and the error is silent -- the run
# completes and the numbers look plausible. Warn rather than abort, since
# equal-time quantities are unaffected and a deliberate L1=4 comparison is fair.
check_L1_mesh() {
    local l1_list=("$@")
    local bad=()
    for l in "${l1_list[@]}"; do (( l % 3 != 0 )) && bad+=("$l"); done
    if (( ${#bad[@]} )); then
        echo "WARNING: L1 = ${bad[*]} not divisible by 3 -- no Dirac point in the" >&2
        echo "         k-mesh. Equal-time observables are fine, but the Ltau=1"    >&2
        echo "         charge gap is badly overestimated at small V. Use 6 or 12." >&2
    fi
}
if [[ " ${varying_params[*]} " == *" L1 "* ]]; then
    idx=1; for p in "${varying_params[@]}"; do
        [[ "$p" == "L1" ]] && break; ((idx++)); done
    declare -n l1vals="param_values_var_${idx}"
    check_L1_mesh "${l1vals[@]}"
else
    check_L1_mesh "${param_defaults[L1]}"
fi

# Grid consistency: one non-empty value list per varying parameter, and every
# name must exist in param_defaults (a typo here would otherwise sweep nothing).
n_lists=0
[[ ${#param_values_var_1[@]} -gt 0 ]] && n_lists=1
[[ ${#param_values_var_2[@]} -gt 0 ]] && n_lists=2
[[ ${#param_values_var_3[@]} -gt 0 ]] && n_lists=3
(( n_lists == ${#varying_params[@]} )) || {
  echo "Error: ${#varying_params[@]} varying_params but $n_lists value list(s) filled." >&2
  echo "       varying_params=(${varying_params[*]})" >&2
  exit 1; }
for p in "${varying_params[@]}"; do
  [[ -v param_defaults[$p] ]] || { echo "Error: unknown varying parameter '$p'" >&2; exit 1; }
done

L1_val="${param_defaults[L1]}"
if [[ "$MODE" == "projector" ]]; then
  cat >&2 <<'WARN'
=============================== WARNING ===============================
 Projector mode has a MEASURED sign problem for this model:
   L1=4, U=4, Theta=5 -> <sign> = 0.11, -0.03, 0.075, -0.01
   identical finite-T run      -> <sign> = 1, 1, 1, 1 (exact)
 Cause is structural (half-filled trial state must pick N/2 of N exactly
 degenerate zero modes, incompatible with PHS); Ham_Pert does not fix it.
 See Ham_Trial in Hamiltonian_DecoratedGraphene_smod.F90. Physics runs
 should use --mode finite. Continuing in 5 s; Ctrl-C to abort.
=======================================================================
WARN
  sleep 5
  # Ham_Set aborts unless Ndim = 3*L1^2 is even, i.e. L1 even.
  if [[ " ${varying_params[*]} " == *" L1 "* ]]; then
    for v in "${param_values_var_1[@]}"; do
      (( v % 2 == 0 )) || { echo "Error: projector needs even L1; got $v" >&2; exit 1; }
    done
  else
    (( L1_val % 2 == 0 )) || { echo "Error: projector needs even L1; got $L1_val" >&2; exit 1; }
  fi
fi

# -------- 6. Namelist editing ----------------------------------------------
# Replaces NAME inside &GROUP ... / only, then verifies the value is really
# there. A silently-missed substitution = a wasted cluster-day.
set_param() {
  local group="$1" name="$2" value="$3" file="$4"
  sed -i "/^&${group}/,/^\//{s|^\([[:space:]]*${name}[[:space:]]*=\)[^!]*|\1 ${value}  |}" "$file"
  awk -v g="&$group" -v n="$name" -v v="$value" '
    $0 ~ "^"g {inside=1; next}
    inside && /^\// {inside=0}
    inside && $1 == n && index($0, v) {found=1}
    END {exit !found}' "$file" ||
    { echo "Error: failed to set $name = $value in &$group of $file" >&2; exit 1; }
}

# -------- 7. Master directory ----------------------------------------------
stamp="$(date +%Y%m%d_%H%M)"
if [[ -n "$LABEL" ]]; then
  master_dir="runs_${LABEL}"
else
  master_dir="runs_${MODE}_L${L1_val}_U${param_defaults[Ham_U]//./p}_${stamp}"
fi
mkdir -p "$master_dir"

n2=${#param_values_var_2[@]}; (( n2 == 0 )) && n2=1
n3=${#param_values_var_3[@]}; (( n3 == 0 )) && n3=1
total_runs=$(( ${#param_values_var_1[@]} * n2 * n3 ))

{ echo "# DecoratedGraphene run set"
  echo "date        : $(date)"
  echo "mode        : $MODE (Projector = $PROJECTOR)"
  echo "git commit  : $(cd "$ALF_DIR" && git rev-parse --short HEAD 2>/dev/null || echo unknown)"
  echo "template    : $TEMPLATE_DIR"
  echo "varying     : ${varying_params[*]}"
  echo "grid        : ${param_values_var_1[*]} | ${param_values_var_2[*]:-} | ${param_values_var_3[*]:-}"
  echo "defaults    :"
  for k in "${!param_defaults[@]}"; do echo "    $k = ${param_defaults[$k]}"; done
} > "$master_dir/RUNSET.txt"

# -------- 8. Build and submit ----------------------------------------------
[[ $DRY_RUN -eq 0 ]] && command -v module >/dev/null 2>&1 && module initadd mpi || true

submitted=0
for val1 in "${param_values_var_1[@]}"; do
 for val2 in "${param_values_var_2[@]:-__none__}"; do
  for val3 in "${param_values_var_3[@]:-__none__}"; do
      var_values=("$val1" "$val2" "$val3")

      run_dir="$master_dir/run"
      for i in "${!varying_params[@]}"; do
        run_dir+="_${varying_params[$i]}_${var_values[$i]//./p}"
      done
      mkdir -p "$run_dir"
      cp -r "$TEMPLATE_DIR"/* "$run_dir"/
      namelist_file="$run_dir/parameters"

      set_param VAR_ham_name ham_name '"DecoratedGraphene"' "$namelist_file"
      set_param VAR_lattice  Model    '"DecoratedGraphene"' "$namelist_file"
      set_param VAR_Model_Generic Projector "$PROJECTOR"    "$namelist_file"

      # Defaults, overridden where this point of the grid varies them.
      beta_val="${param_defaults[Beta]}"
      for pname in "${!param_defaults[@]}"; do
        pval="${param_defaults[$pname]}"
        for i in "${!varying_params[@]}"; do
          [[ "$pname" == "${varying_params[$i]}" ]] && { pval="${var_values[$i]}"; break; }
        done
        [[ "$pname" == "Beta" ]] && beta_val="$pval"
        set_param "${param_group[$pname]}" "$pname" "$pval" "$namelist_file"
      done

      # Ranks, then scale NSweep so total statistics stay fixed as ranks grow.
      if [[ -n "$RANKS_OVERRIDE" ]]; then
        mpi_runners="$RANKS_OVERRIDE"
      else
        mpi_runners="${mpi_runners_for_beta[$beta_val]:-$DEFAULT_RANKS}"
      fi
      seeds_available=$(wc -l < "$run_dir/seeds")
      (( mpi_runners <= seeds_available )) || {
        echo "Error: $mpi_runners ranks but only $seeds_available seeds in $run_dir/seeds" >&2
        exit 1; }

      adjusted_sweeps=$(( ${param_defaults[NSweep]} / mpi_runners ))
      (( adjusted_sweeps < 1 )) && adjusted_sweeps=1
      set_param VAR_QMC NSweep "$adjusted_sweeps" "$namelist_file"

      echo "[$((submitted+1))/$total_runs] $run_dir"
      echo "    ranks=$mpi_runners  NSweep=$adjusted_sweeps/rank  NBin=${param_defaults[NBin]}  Beta=$beta_val  Ltau=${param_defaults[Ltau]}"
      if [[ $DRY_RUN -eq 1 ]]; then
        echo "    DRY RUN: addqueue -n $mpi_runners -m $MEMORY -c \"DG $MODE\" $ALF_BIN"
      else
        ( cd "$run_dir" && addqueue -n "$mpi_runners" -m "$MEMORY" -c "DG $MODE" "$ALF_BIN" )
      fi
      submitted=$(( submitted + 1 ))
  done
 done
done

echo
if [[ $DRY_RUN -eq 1 ]]; then
  echo "DRY RUN: prepared $submitted run directories under $master_dir/, submitted nothing."
  echo "Inspect one with:  diff $TEMPLATE_DIR/parameters $master_dir/run_*/parameters | head -40"
else
  echo "Submitted $submitted runs under $master_dir/."
fi
echo "Run set recorded in $master_dir/RUNSET.txt"
