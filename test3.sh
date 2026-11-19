#!/bin/bash
# ---- EDIT THESE TWO LINES ----
ALF="${ALF_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
NRANKS=64
# ------------------------------

mkjob () {   # mkjob <dir> <L1> <NSweep> <NBin> <CPU_MAX_hours>
  rm -rf "$1"; mkdir -p "$1"; cd "$1"
  cp "$ALF/Scripts_and_Parameters_files/Start_DecoratedGraphene/seeds" seeds
  cat > parameters <<PAR
&VAR_ham_name
ham_name = "DecoratedGraphene"
/
&VAR_lattice
Model = "DecoratedGraphene"
L1    = $2
/
&VAR_Model_Generic
Projector = .F.
Theta = 10.d0
Checkerboard = .F.
Symm = .F.
/
&VAR_DecoratedGraphene
Ham_T = 1.d0
Ham_Vhyb = 0.2d0
Ham_U = 1.4d0
Ham_Pert = 0.1d0
Dtau = 0.1d0
Beta = 20.d0
/
&VAR_QMC
Nwrap = 5
NSweep = $3
NBin = $4
Ltau = 0
LOBS_ST = 0
LOBS_EN = 0
CPU_MAX = $5
Propose_S0 = .F.
Global_moves = .F.
N_Global = 1
Global_tau_moves = .F.
N_Global_tau = 1
Sequential = .T.
Nt_sequential_start = 0
Nt_sequential_end = -1
Langevin = .F.
Delta_t_Langevin_HMC = 0.1
Max_Force = 5.0
HMC = .F.
N_HMC_sweeps = 1
Leapfrog_steps = 0
Amplitude = 1.d0
/
&VAR_errors
n_skip = 1
N_rebin = 1
N_Cov = 0
Extended_Zone = .F.
N_BZ_Zones = 1
/
PAR
  printf '#!/bin/bash\nexport OMP_NUM_THREADS=1\nexport MKL_NUM_THREADS=1\nexec %s/Prog/ALF.out\n' "$ALF" > job.sh
  chmod +x job.sh
  addqueue -n $NRANKS -m 1 -c "DG $1" ./job.sh
  cd ..
}

#      dir            L1  NSweep NBin  CPU_MAX
mkjob  L6_expo_hi      6    100   20     1.5     #  comparisons
mkjob  L10_expo_lo    10     20    3     1.5     #   60 sweeps, ~27 min,  3.1e5 comparisons
mkjob  L10_expo_hi    10     20   12     3.0     #  comparisons