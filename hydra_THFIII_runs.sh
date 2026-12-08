#!/bin/bash
###############################################################################
# THFIII (Model III) DQMC run launcher (hydra): independent walkers via ALF's PARALLEL_PARAMS
# Adapted from hydra_THF31_runs.sh (same walker logic; THFIII orbitals, parameters and grid).
#
# Usage:  bash hydra_THFIII_runs.sh [options]
#
#   -w, --walkers N        Force walkers (= MPI ranks) per run (default: table).
#   -t, --ltau 0|1         Time-displaced observables (Green, SpinZ, Den, SigmaG).
#   -l, --label NAME       Master-directory label (default: date stamp).
#   -o, --only "NAMES"     Only these grid points: run-directory names, space or comma
#                          separated, e.g. "run_L_8_Ham_U_0pd0_Beta_12pd0 run_L_6_Ham_U_0pd0_Beta_4pd0"
#                          (for resubmitting crashed points under a new --label; fresh seeds).
#   -n, --dry-run          Build the run tree, print submissions, submit nothing.
#                          ALWAYS do this first.
#   -h, --help
#
# Default grid: runs A (Ham_U = 0) and B (Ham_U = Ham_Up = 3) of the notes at lambda = 2
#   (t_s = t_d = 1, t_p = 0.5, gap 1), L = 6, 8, 10, Beta = 1, 2, 4, 6, 8, 10, 12,
#   Dtau = 0.1, Ltau = 1; NSweep = 32, 256 usable bins, walkers per (L, Beta) <= 64 (section 4).
#
# Statistics per grid point (edit section 3):
#   NSweep     sweeps per bin, per walker -- NOT divided by the walkers
#   NBIN_USE   usable bins wanted after pooling the walkers
#   N_SKIP     warm-up bins discarded PER WALKER
#   -> each walker runs NBin = ceil(NBIN_USE / W) + N_SKIP bins of NSweep sweeps;
#      usable bins = W * (NBin - N_SKIP) >= NBIN_USE.
#
# Why PARALLEL_PARAMS and not the plain MPI build:
#   plain MPI averages every bin over the ranks before writing it
#   (observables_mod.F90, MPI_REDUCE), so W ranks give NBin bins, not W*NBin.
#   With PARALLEL_PARAMS (-DMPI -DTEMPERING -DPARALLEL_PARAMS) and
#   mpi_per_parameter_set = 1 in the top-level 'parameters', rank g is an
#   independent walker that reads Temp_g/parameters and writes
#   Temp_g/{info,data.h5,confout_0.h5}. No exchange moves are made.
#
# Seeds: rank 0 reads the top-level 'seeds' and hands line j (1-based) to rank
#   W - j. Every run directory gets W fresh, distinct, nonzero seeds (seed 0 is
#   silently replaced by a fixed value in ALF). Copying one seeds file into
#   several SERIAL runs would make them identical chains: never do that.
#   Temp_g/seeds holds rank g's seed, for running walkers with the serial
#   build instead (fallback, and local tests).
#
# Build once (on the THFIIIClaude branch, worktree ~/Projects/ALF_THFIII):
#   source configure.sh Intel PP HDF5 && make clean && make program
#   cp Prog/ALF.out Prog/ALF_PP.out
#
# Analysis: THF_AND_DMFT/code/alf_analysis.py  ->  load(RUN_DIR) pools the
#   walkers (n_skip per walker, refuses identical walkers).
# Restart:  bash RUN_DIR/restart.sh, then resubmit (adds NBin bins per walker).
###############################################################################
set -euo pipefail

# -------- 1. Paths ---------------------------------------------------------
ALF_DIR="${ALF_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
TEMPLATE_DIR="${TEMPLATE_DIR:-$ALF_DIR/Scripts_and_Parameters_files/Start_THFIII}"
ALF_BIN="${ALF_BIN:-$ALF_DIR/Prog/ALF_PP.out}"
# Memory per rank: UDV stabilisation storage Nstm * 32 * Ndim^2 bytes with
# Nstm = Beta/(Dtau*Nwrap) and Ndim = 6*L1*L2 (THFIII: 6 orbitals per cell).
MEMORY_FLOOR=0.5                # GB per rank, minimum

# -------- 2. Options -------------------------------------------------------
WALKERS_OVERRIDE=""
LTAU=""
LABEL=""
ONLY=""
DRY_RUN=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    -w|--walkers) WALKERS_OVERRIDE="$2"; shift 2 ;;
    -t|--ltau)    LTAU="$2";             shift 2 ;;
    -l|--label)   LABEL="$2";            shift 2 ;;
    -o|--only)    ONLY=" ${2//,/ } ";    shift 2 ;;
    -n|--dry-run) DRY_RUN=1;             shift   ;;
    -h|--help)    sed -n '2,50p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "Unknown option: $1  (try --help)" >&2; exit 1 ;;
  esac
done

# -------- 3. Default parameters --------------------------------------------
# L sets L1 = L2. Namelist group of each entry in param_group; DO NOT move.
declare -A param_defaults=(
    [L]="8"                 # VAR_lattice          L1 = L2 = L (even: X, M on the grid), Ndim = 6 L^2
    [Ham_Ts]="1.d0"         # VAR_THFIII           s@1a - s@2c hopping t_s
    [Ham_Tp]="0.5d0"        # VAR_THFIII           p@1a - s@2c hopping t_p (lambda = t/t_p = 2)
    [Ham_Td]="1.d0"         # VAR_THFIII           d@1b - s@2c hopping t_d
    [Ham_chem]="0.d0"       # VAR_THFIII           0 = half filling (sign-free)
    [Ham_U]="0.d0"          # VAR_THFIII           on-site U on s, d, c_x, c_y
    [Ham_Up]="3.d0"         # VAR_THFIII           on-site U_p on p_x, p_y
    [Dtau]="0.1d0"          # VAR_THFIII           Dtau*U_p = 0.3; check 0.05 at the coldest Beta
    [Beta]="4.d0"           # VAR_THFIII
    [Nwrap]="10"            # VAR_QMC
    [NSweep]="32"           # VAR_QMC              sweeps per bin, per walker (from the autocorrelation pilot)
    [Ltau]="1"              # VAR_QMC              1 = Green_tau, SigmaG_tau (needed for Sigma)
)
declare -A param_group=(
    [Ham_Ts]="VAR_THFIII"  [Ham_Tp]="VAR_THFIII"  [Ham_Td]="VAR_THFIII"
    [Ham_chem]="VAR_THFIII" [Ham_U]="VAR_THFIII"  [Ham_Up]="VAR_THFIII"
    [Dtau]="VAR_THFIII"    [Beta]="VAR_THFIII"
    [Nwrap]="VAR_QMC"      [NSweep]="VAR_QMC"     [Ltau]="VAR_QMC"
)
[[ -n "$LTAU" ]] && param_defaults[Ltau]="$LTAU"
# Autocorrelation pilots (lambda=2, runs A U=0/Up=3 and B U=Up=3; L=4 beta=8,12 x 1000 sweeps;
# L=6 beta=8 x 400 sweeps): tau_int <= 1.75 sweeps for Kin, Green(k), S^2, S_sub/S_unif, N_sub,
# no growth L=4 -> 6; warm-up < ~20 sweeps. NSweep=32 ~ 18 tau_int, N_SKIP=1 bin covers warm-up.
# Rare heavy-tailed spikes in Pot/S_sub (imaginary-field decoupling): check walker spread.
NBIN_USE=256                # usable bins per grid point, all walkers pooled
N_SKIP=1                    # warm-up bins discarded per walker

# -------- 4. Parameter sweep  <<< EDIT HERE >>> ----------------------------
# Any 1-3 names from param_defaults.
varying_params=("L" "Ham_U" "Beta")
param_values_var_1=("6" "8" "10")
param_values_var_2=("0.d0" "3.d0")                       # run A, run B
param_values_var_3=("1.d0" "2.d0" "4.d0" "6.d0" "8.d0" "10.d0" "12.d0")

# Walkers (= ranks) per (L, Beta), chosen so that all points finish together, capped at 64.
# Cost model (laptop core, Ltau=1, calibrated at L=6, Beta=8): t_sweep ~ 20 s * (Beta/8) * (L/6)^6.
# The slowest point, L=10 Beta=12 (~5.7 h/bin), with W=64 runs 4+1 bins ~ 29 h; every other point gets
# the fewest walkers with (ceil(NBIN_USE/W) + N_SKIP) * NSweep * t_sweep <= 29 h.
# Total for both U sets: 578 ranks, ~16k core-h (13.7k without warm-up). Rescale with hydra's speed.
declare -A walkers_for_LB=(
    ["6,1.d0"]=1   ["6,2.d0"]=1   ["6,4.d0"]=1   ["6,6.d0"]=2   ["6,8.d0"]=2   ["6,10.d0"]=3  ["6,12.d0"]=3
    ["8,1.d0"]=2   ["8,2.d0"]=3   ["8,4.d0"]=5   ["8,6.d0"]=7   ["8,8.d0"]=10  ["8,10.d0"]=13 ["8,12.d0"]=15
    ["10,1.d0"]=5  ["10,2.d0"]=9  ["10,4.d0"]=19 ["10,6.d0"]=29 ["10,8.d0"]=43 ["10,10.d0"]=52 ["10,12.d0"]=64
)
DEFAULT_WALKERS=16

# -------- 5. Sanity checks -------------------------------------------------
if [[ ! -x "$ALF_BIN" ]]; then
  echo "Error: $ALF_BIN missing. Build it on the THFIIIClaude branch:" >&2
  echo "  source configure.sh Intel PP HDF5 && make clean && make program && cp Prog/ALF.out Prog/ALF_PP.out" >&2
  [[ $DRY_RUN -eq 1 ]] && echo "  (dry run: continuing)" >&2 || exit 1
fi
[[ -f "$TEMPLATE_DIR/parameters" ]] || { echo "Error: $TEMPLATE_DIR/parameters not found" >&2; exit 1; }
grep -q '^&VAR_THFIII' "$TEMPLATE_DIR/parameters" || {
  echo "Error: template has no &VAR_THFIII group" >&2; exit 1; }
grep -q '^&VAR_TEMP' "$TEMPLATE_DIR/parameters" && {
  echo "Error: template already has &VAR_TEMP; remove it (this script appends its own)" >&2; exit 1; }
(( NBIN_USE >= 2 && N_SKIP >= 0 )) || { echo "Error: NBIN_USE/N_SKIP" >&2; exit 1; }

n_lists=0
[[ ${#param_values_var_1[@]} -gt 0 ]] && n_lists=1
[[ ${#param_values_var_2[@]} -gt 0 ]] && n_lists=2
[[ ${#param_values_var_3[@]} -gt 0 ]] && n_lists=3
(( n_lists == ${#varying_params[@]} )) || {
  echo "Error: ${#varying_params[@]} varying_params but $n_lists value list(s) filled." >&2; exit 1; }
for p in "${varying_params[@]}"; do
  [[ -v param_defaults[$p] ]] || { echo "Error: unknown varying parameter '$p'" >&2; exit 1; }
done

# -------- 6. Helpers -------------------------------------------------------
# Replace NAME inside &GROUP ... / only, then verify it landed.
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

# n distinct seeds in [1, 2^31 - 1] from /dev/urandom, one per line.
gen_seeds() {
  local n="$1" out="$2" s
  local -A seen=()
  : > "$out"
  while (( ${#seen[@]} < n )); do
    s=$(( $(od -An -N4 -tu4 /dev/urandom) & 0x7FFFFFFF ))
    (( s == 0 )) && continue
    [[ -v seen[$s] ]] && continue
    seen[$s]=1
    echo "$s" >> "$out"
  done
}

num() { echo "$1" | sed 's/[dD]/e/' | awk '{print $1 + 0}'; }   # Fortran 2.5d0 -> 2.5

# -------- 7. Master directory ----------------------------------------------
stamp="$(date +%Y%m%d_%H%M)"
master_dir="runs_THFIII_${LABEL:-$stamp}"
mkdir -p "$master_dir"
n2=${#param_values_var_2[@]}; (( n2 == 0 )) && n2=1
n3=${#param_values_var_3[@]}; (( n3 == 0 )) && n3=1
total_runs=$(( ${#param_values_var_1[@]} * n2 * n3 ))
[[ -n "$ONLY" ]] && total_runs=$(wc -w <<< "$ONLY")
{ echo "# THFIII run set (PARALLEL_PARAMS walkers)"
  echo "date        : $(date)"
  echo "git commit  : $(cd "$ALF_DIR" && git rev-parse --short HEAD 2>/dev/null || echo unknown)"
  echo "executable  : $ALF_BIN"
  echo "template    : $TEMPLATE_DIR"
  echo "varying     : ${varying_params[*]}"
  echo "grid        : ${param_values_var_1[*]} | ${param_values_var_2[*]:-} | ${param_values_var_3[*]:-}"
  [[ -n "$ONLY" ]] && echo "only        :$ONLY"
  echo "statistics  : NBIN_USE = $NBIN_USE usable bins, N_SKIP = $N_SKIP per walker"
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
      if [[ -n "$ONLY" && "$ONLY" != *" ${run_dir##*/} "* ]]; then
        continue
      fi
      if [[ -e "$run_dir" ]]; then
        echo "Error: $run_dir exists (use a new --label)" >&2; exit 1
      fi
      mkdir -p "$run_dir"
      namelist_file="$run_dir/parameters"
      cp "$TEMPLATE_DIR/parameters" "$namelist_file"
      set_param VAR_ham_name ham_name '"THFIII"' "$namelist_file"
      set_param VAR_lattice  Model    '"THFIII"' "$namelist_file"
      set_param VAR_THFIII   Projector '.F.'     "$namelist_file"

      # Defaults, overridden where this grid point varies them.
      declare -A val=()
      for pname in "${!param_defaults[@]}"; do
        pval="${param_defaults[$pname]}"
        for i in "${!varying_params[@]}"; do
          [[ "$pname" == "${varying_params[$i]}" ]] && { pval="${var_values[$i]}"; break; }
        done
        val[$pname]="$pval"
        if [[ "$pname" == "L" ]]; then
          set_param VAR_lattice L1 "$pval" "$namelist_file"
          set_param VAR_lattice L2 "$pval" "$namelist_file"
        else
          set_param "${param_group[$pname]}" "$pname" "$pval" "$namelist_file"
        fi
      done

      # Walkers; NSweep stays per walker, the bins are split between walkers.
      if [[ -n "$WALKERS_OVERRIDE" ]]; then
        W="$WALKERS_OVERRIDE"
      else
        W="${walkers_for_LB[${val[L]},${val[Beta]}]:-$DEFAULT_WALKERS}"
      fi
      nbin_w=$(( (NBIN_USE + W - 1) / W + N_SKIP ))
      set_param VAR_QMC    NBin   "$nbin_w" "$namelist_file"
      set_param VAR_QMC    CPU_MAX "0.0"    "$namelist_file"
      set_param VAR_errors n_skip "$N_SKIP" "$namelist_file"
      usable=$(( W * (nbin_w - N_SKIP) ))

      # Walkers: identical Temp_g/parameters; top-level adds &VAR_TEMP.
      for (( g = 0; g < W; g++ )); do
        mkdir -p "$run_dir/Temp_$g"
        cp "$namelist_file" "$run_dir/Temp_$g/parameters"
      done
      cat >> "$namelist_file" <<'EOF'

&VAR_TEMP                  !! PARALLEL_PARAMS: one independent walker per rank, Temp_<rank>/
N_exchange_steps      = 0
N_Tempering_frequency = 1000000
mpi_per_parameter_set = 1
Tempering_calc_det    = .T.
/
EOF
      # Seeds: line j -> rank W - j; Temp_g/seeds = rank g's seed (serial fallback).
      gen_seeds "$W" "$run_dir/seeds"
      mapfile -t S < "$run_dir/seeds"
      seeds_json=""
      for (( g = 0; g < W; g++ )); do
        sg="${S[$(( W - 1 - g ))]}"
        echo "$sg" > "$run_dir/Temp_$g/seeds"
        seeds_json+="${seeds_json:+, }$sg"
      done
      # walkers.json: read by alf_walkers.py status
      cat > "$run_dir/walkers.json" <<EOF
{"ham": "THFIII", "L1": ${val[L]}, "L2": ${val[L]}, "beta": $(num "${val[Beta]}"), "dtau": $(num "${val[Dtau]}"),
 "n_walkers": $W, "nbin": $nbin_w, "nsweep": ${val[NSweep]}, "ltau": ${val[Ltau]}, "n_skip": $N_SKIP,
 "model": {"ts": $(num "${val[Ham_Ts]}"), "tp": $(num "${val[Ham_Tp]}"), "td": $(num "${val[Ham_Td]}"),
           "U": $(num "${val[Ham_U]}"), "Up": $(num "${val[Ham_Up]}"), "chem": $(num "${val[Ham_chem]}")},
 "seeds": [$seeds_json]}
EOF
      # BLAS kernel pin (REQUIRED on hydra: the Sapphire Rapids OpenBLAS
      # kernel returns wrong complex GEMM/QR; see hydra_DecoratedGraphene_runs.sh).
      cat > "$run_dir/job.sh" <<EOF
#!/bin/bash
export OPENBLAS_CORETYPE=Haswell
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
exec $ALF_BIN
EOF
      cat > "$run_dir/restart.sh" <<'EOF'
#!/bin/bash
# confout -> confin in every walker (fields + RNG state); resubmit afterwards.
cd "$(dirname "$0")"
[[ -e RUNNING ]] && { echo "RUNNING present: job still running or crashed (remove it if crashed)"; exit 1; }
for d in Temp_*; do
  [[ -e "$d/confout_0.h5" ]] || { echo "$d/confout_0.h5 missing"; exit 1; }
  mv "$d/confout_0.h5" "$d/confin_0.h5"
done
echo "restart ready: resubmit with  addqueue -n $(ls -d Temp_* | wc -l) -m <mem> ./job.sh"
EOF
      chmod +x "$run_dir/job.sh" "$run_dir/restart.sh"

      # Memory per rank from this run's parameters.
      mem_gb=$(awk -v b="$(num "${val[Beta]}")" -v dt="$(num "${val[Dtau]}")" -v nw="${val[Nwrap]}" \
                   -v l="${val[L]}" -v lt="${val[Ltau]}" -v floor="$MEMORY_FLOOR" 'BEGIN{
          nstm = b/(dt*nw); ndim = 6*l*l
          gb   = (0.064 + 32*nstm*ndim*ndim/1e9) * 1.5      # 50% headroom
          if (lt == 1) gb *= 1.4                            # time-displaced storage
          if (gb < floor) gb = floor
          printf "%.1f", gb }')

      echo "[$((submitted+1))/$total_runs] $run_dir"
      echo "    walkers=$W  NSweep=${val[NSweep]}/bin  NBin=$nbin_w/walker (skip $N_SKIP)  usable bins=$usable  Beta=${val[Beta]}  L=${val[L]}  Ltau=${val[Ltau]}  mem=${mem_gb}GB/rank"
      if [[ $DRY_RUN -eq 1 ]]; then
        echo "    DRY RUN: addqueue -n $W -m $mem_gb -c \"THFIII\" ./job.sh"
      else
        ( cd "$run_dir" && addqueue -n "$W" -m "$mem_gb" -c "THFIII" ./job.sh )
      fi
      submitted=$(( submitted + 1 ))
      unset val
  done
 done
done

echo
if [[ $DRY_RUN -eq 1 ]]; then
  echo "DRY RUN: prepared $submitted run directories under $master_dir/, submitted nothing."
  echo "Inspect one with:  diff $TEMPLATE_DIR/parameters $master_dir/run_*/Temp_0/parameters | head -40"
else
  echo "Submitted $submitted runs under $master_dir/."
fi
echo "Run set recorded in $master_dir/RUNSET.txt"
