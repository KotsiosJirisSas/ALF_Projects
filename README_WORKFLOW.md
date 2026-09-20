# Personal workspace notes — ALF, DecoratedGraphene / MottoMotto

My own scaffolding: where the code lives, how it moves between machines, how to
build and run it, and a compressed statement of the physics. Not upstream ALF
documentation.

Companion documents, kept deliberately separate:

- `Prog/Hamiltonians/README_DecoratedGraphene.md` — how to read a run's
  `data.h5`: dataset layout, verified normalisations, sanity checks, the
  prioritised analysis plan. **That is the file to open when data comes back.**
- `Prog/Hamiltonians/Hamiltonian_DecoratedGraphene_smod.F90` — the model itself.
  The `Ham_Trial` docstring carries the projector sign-problem post-mortem.

---

## 1. Machines and repositories

| | laptop (WSL, `OXTPWELAP7`) | cluster |
|---|---|---|
| role | model development, short test runs | production V-sweeps |
| toolchain | GNU, noMPI, HDF5 | Intel, MPI, HDF5 |
| configure | `source configure.sh GNU noMPI HDF5` | `source configure.sh Intel MPI HDF5` |

Remotes — **note they are named differently on each machine**, because the
laptop clone came from upstream and the cluster clone came from my own repo:

| machine | remote name | URL | use |
|---|---|---|---|
| laptop | `origin` | `github.com/ALF-QMC/ALF` | pull upstream updates. **Never push.** |
| laptop | `fork` | `github.com/KotsiosJirisSas/ALF_Projects` | my work goes here |
| cluster | `origin` | `github.com/KotsiosJirisSas/ALF_Projects` | pull my branches |

`ALF_Projects` is a standalone repository, not a GitHub fork, so its `master`
(`f81b5cbc`) is **unrelated history** to upstream `master` (`fd528975`). Never
merge or pull `ALF_Projects/master` into a working branch — it would drag a
foreign root history in. Upstream syncing is `git pull origin master` on the
laptop only.

Branches, one pair per model:

| branch | lives | who writes it |
|---|---|---|
| `DecoratedGraphene` | laptop, `ALF_Projects`, cluster | me — the reviewed line |
| `DecoratedGrapheneClaude` | **laptop only** | Claude; I merge or cherry-pick from it |
| `MottoMotto` / `MottoMottoClaude` | laptop | kagome model, same discipline |

---

## 2. How changes move

```
DecoratedGrapheneClaude   (laptop only — Claude's edits land here)
        |  git merge --ff-only   /   git cherry-pick <sha>      <- my review gate
        v
DecoratedGraphene         (laptop)
        |  git push
        v
origin/DecoratedGraphene  (github.com/KotsiosJirisSas/ALF_Projects)
        |  git pull
        v
DecoratedGraphene         (cluster)  ->  configure + make  ->  run
```

Laptop, promoting Claude's work and publishing it:

```bash
git checkout DecoratedGraphene
git merge --ff-only DecoratedGrapheneClaude     # everything
git cherry-pick <sha>                           # or one self-contained commit
git push                                        # tracks fork/DecoratedGraphene

# close the loop so Claude's next commits build on my fixes:
git checkout DecoratedGrapheneClaude && git merge --ff-only DecoratedGraphene
```

Cluster, first time on a fresh clone — **a clone gives only `master`**; every
other branch arrives as a remote-tracking ref, not a local branch:

```bash
git branch -a                      # look for remotes/origin/DecoratedGraphene
git checkout DecoratedGraphene     # auto-creates the local tracking branch
git log --oneline -1               # confirm the expected commit
```

If `git branch -a` does not show it, the clone was `--single-branch`/`--depth`:

```bash
git config remote.origin.fetch '+refs/heads/*:refs/remotes/origin/*'
git fetch origin                   # --unshallow if it was a depth clone
```

Rules that keep this from tangling:

- **The cluster is pull-only for code.** Editing the Hamiltonian or parameters
  there makes the branch diverge and the next `git pull` refuses to
  fast-forward. If I do fix something there, commit and push from the cluster,
  then pull back to the laptop *before* touching the file again here.
- **Never push to upstream `ALF-QMC/ALF`.**
- **Simulation output never goes through git** — parameters, `seeds`,
  `confin`/`confout`, `data.h5` are all untracked. Results come back by
  `rsync`/`scp`. Committing HDF5 bins would bloat the repo permanently.
- **Claude's branch is unbacked** — unmerged commits exist on one disk only.
  Merge promptly, or `git push fork DecoratedGrapheneClaude` as a backup (that
  does not weaken the review gate; the gate is what I merge into
  `DecoratedGraphene`).

### Authentication

SSH, one key **per machine** — never copy a private key between machines, and
never use agent forwarding (`~/.ssh/config` already sets `ForwardAgent no`):

```bash
ssh-keygen -t ed25519 -C "konstantinos.vasiliou@trinity.ox.ac.uk"
cat ~/.ssh/id_ed25519.pub        # paste at github.com/settings/keys
                                 # key type: Authentication Key, not Signing Key
ssh -T git@github.com            # "Hi <user>!..."; exit status 1 is normal
```

`Permission denied (publickey)` after that means GitHub does not have the public
key, not that anything local is broken. Verify with `ssh -v -T git@github.com`
(look for `Offering public key`) and compare `ssh-keygen -lf ~/.ssh/id_ed25519.pub`
against the fingerprint GitHub lists. The remote URL must be the `git@github.com:`
form for the key to be used at all; an `https://` remote wants a token instead.
Laptop key: `SHA256:UByx+U1QubLhCk0kx32NNjo/6S0yNRNbpXGkdqIJFdc`.

---

## 3. Building

```bash
source configure.sh GNU noMPI HDF5        # laptop
make clean && make program
```

```bash
module load <intel> <impi>                # cluster, names are site-specific
source configure.sh Intel MPI HDF5
make clean && make program                # add `make ana` to analyse there
```

- `source configure.sh` **changes the shell's cwd** — use absolute paths afterwards.
- **HDF5 is self-built per compiler** into `HDF5/<compiler_version>/`; ALF never
  links a system HDF5. The laptop has `GCC_version_15.2.0`, which is useless to
  `ifort`, so the first Intel configure offers to download and build HDF5 —
  needs network from the login node and a few minutes. If downloads are blocked,
  build once elsewhere and point `ALF_HDF5_DIR` at it (configure then looks in
  `$ALF_HDF5_DIR/<compiler_version>`).
- **`make clean` is mandatory if the tree was copied rather than cloned** — GNU
  `.mod` files are unreadable by `ifort` and the errors are misleading.

Nothing machine-specific is tracked. Regenerated everywhere by configure+make:
`environment`, `HDF5/`, all `*.o`/`*.mod`/`*.a`, `Prog/Hamiltonians_case.h`,
`Prog/Hamiltonians_interface.h`, `Hamiltonian_*_read_write_parameters.F90`,
`.deps.mk`, `testsuite/tests/`.

**What actually carries the physics across machines is two things:**
`Prog/Hamiltonians/Hamiltonian_DecoratedGraphene_smod.F90` and the model's entry
in `Prog/Hamiltonians.list`. If a pull leaves the cluster unable to find the
model, check the list entry first.

Testsuite (laptop; `cmake` lives in a venv at `~/.local/bin`):

```bash
export PATH="$HOME/.local/bin:$PATH"
source configure.sh GNU noMPI HDF5
make ana                                  # REQUIRED first — Analysis.tests needs
                                          # the Analysis modules and the testsuite
                                          # will not build them itself
mkdir -p testsuite/tests && cd testsuite/tests && cmake .. && make && make test
```

---

## 4. Running

**Launcher: `hydra_DecoratedGraphene_runs.sh`** (repo root) — copies the
template, rewrites one `parameters` per grid point, submits with `addqueue`.

```bash
bash hydra_DecoratedGraphene_runs.sh --dry-run          # ALWAYS first
bash hydra_DecoratedGraphene_runs.sh                    # finite-T (default)
bash hydra_DecoratedGraphene_runs.sh -m projector       # warns; sign-broken
bash hydra_DecoratedGraphene_runs.sh -t 1 -l gap_scan   # Ltau=1, labelled
```

Edit the sweep grid in section 4 of the script (`varying_params` plus the
matching value lists; 1-3 parameters). `ALF_DIR` defaults to the script's own
location, so a fresh clone needs no edit. Each run set records what it swept in
`<master_dir>/RUNSET.txt`, including the git commit it was launched from.

**Template: `Scripts_and_Parameters_files/Start_DecoratedGraphene/`** — *not*
the stock `Start/`. Fortran namelist input rejects any name the group being read
does not declare, and this model reads only `Model, L1` from `VAR_lattice` and
only `Projector, Theta, Checkerboard, Symm` from `VAR_Model_Generic`. The stock
file aborts with `Cannot match namelist object name l2` (verified). **Beta and
Dtau live in `&VAR_DecoratedGraphene` for this model**, not in
`&VAR_Model_Generic`; a `sed` that hits the wrong group silently runs the wrong
temperature. L2 and Lattice_type are not read at all (lattice is always L1xL1);
`N_SUN = 2`, `N_FL = 1` are hard-set in `Ham_Set`.


Namelist `Scripts_and_Parameters_files/Start/parameters`:

| group | knobs |
|---|---|
| `&VAR_ham_name` | `ham_name` |
| `&VAR_lattice` | `L1`, `L2`, `Model` |
| `&VAR_DecoratedGraphene` | `Ham_T`, `Ham_Vhyb`, `Ham_U`, `Ham_Pert` |
| `&VAR_Model_Generic` | `Beta`, `Dtau` |
| `&VAR_QMC` | `NSweep`, `NBin`, `Ltau` |

MPI notes: the Hamiltonian source needs no change — parallelism is entirely in
the engine. Rank 0 reads `seeds` and distributes, so **that file needs at least
as many seeds as MPI ranks**. MPI parallelises measurement bins, *not*
thermalisation: each Markov chain warms up serially, so the thermalisation floor
is a wall-clock floor no rank count can beat. ALF's idiom is many single-core
ranks — DQMC's cost is BLAS2 rank-1 updates, which thread poorly.

Cost (benchmarked, 1 laptop core, GNU/OpenBLAS, `Ltau=0`, `N_FL=1`):
**cost/sweep ~ Ndim^3 * beta = L1^6 * beta** (measured exponent 2.96).
L1=4,b5: 0.042 s. L1=6,b5: 0.41 s. L1=8,b5: 2.24 s.
Extrapolated: 8x8 b20 ~9 s/sweep; 12x12 b20 ~1.7 min; 16x16 b20 ~9.5 min/core
laptop, ~2.4 min/core on cluster Intel+MKL. 16x16 b20 thermalisation floor
~200 sweeps => ~8 h cluster whatever the rank count; full run ~1 cluster-day.
Memory is trivial (<1 GB). Do the beta~L ladder at L1 = 8, 10, 12 before
committing a cluster-day to the 16x16 anchor.

---

## 5. The model

arXiv:2503.03700, "Hybridization control of flat bands". Triangular Bravais
lattice `a1 = (0,1)`, `a2 = (sqrt3/2, -1/2)`; honeycomb sublattices A at
`(0,0)` and B at `(a1+a2)/3`, plus impurity orbital X sitting on the same site
as A (zero displacement). **Orbital index: 0 = A, 1 = B, 2 = X.**

```
H_kin = -t sum_{i,sigma,delta} (c^dag_{A,i,sigma} c_{B,i+delta,sigma} + h.c.)
        -V sum_{i,sigma}       (c^dag_{A,i,sigma} c_{X,i,sigma}       + h.c.)
H_int =  U sum_{i, alpha in {A,B,X}} n_{alpha,i,up} n_{alpha,i,dn}
```

Both `t` and `V` are real and spin-diagonal. X couples **only** to A — never to
B, never to another cell.

**Flat band.** Because X talks only to A, the 3x3 Bloch matrix has an exact
zero-energy eigenstate at every k for any V: a compact-support molecular band,
the same flat-band physics as kagome but by decoration rather than frustration.
The zero mode is `(0, -V, t f(k))` — **no weight on A**, which is the single fact
that most of the awkwardness below follows from. V controls how the flat band's
Wannier weight splits between B and X; the Wannier centre stays pinned at B
unless the gap closes.

**Sign problem — finite-T: none, exactly.** The kinetic term is real and
spin-independent, so a spin-symmetric HS decoupling of U gives
`M_dn(s) = M_up(s)*` configuration by configuration, hence
`M = |M_up|^2 >= 0` by the standard SU(2) block-diagonalisation. Zhang's
`T^2 = -1` theorem is *not* needed here — that is the kagome argument, forced
there by the imaginary (3pi/2-flux) hopping which breaks `M_dn = M_up*`.
Half filling plus bipartiteness adds PHS on top, and PHS is **not** optional:
with the density-channel decoupling `g` is imaginary, so `M` is complex and
SU(2) buys only the *square* `det(M)^2` — it takes PHS to force `det(M)` real
and hence the square positive. Doping therefore reintroduces the sign problem,
exactly as it does for the doped repulsive Hubbard model generally. (Untested
here: `Ham_Chem` is not implemented — see the `T_Loc` note in `Ham_Hop`. This
corrects an earlier claim in this file that doping kept sign-freeness.)

**Sign problem — projector: broken, and provably so at this filling.** Measured
L1=4, U=4, Theta=5: finite-T `<sign>` = 1 exactly; projector `<sign>` ~ 0.1 and
fluctuating in sign, with or without `Ham_Pert`; the U=0 projector control is
exactly sign-free.

A real (hence, once squared, positive) projector weight requires the PH image of
the occupied subspace to be its orthogonal complement:

    P^dag J P = 0,    J = diag(eta_i),   eta = +1 on A,  -1 on B and X

i.e. the occupied subspace must be *isotropic* for the quadratic form `J`. `J`
is forced to be exactly this: the HS factor `exp(g s (n - 1/2))` is diagonal, so
`J` must commute with every diagonal matrix and is therefore diagonal itself,
and `J T J = -T` on the hoppings then fixes its signs up to a global phase. The
form `J` has signature `(N_A, N_B) = (L^2, 2L^2)`, and a form of signature
`(p,q)` admits isotropic subspaces of dimension at most `min(p,q)`. Half filling
needs

    dim P = 3 L^2 / 2   >   L^2 = max isotropic dimension

so **no Slater determinant of any kind satisfies the condition.** Not a
perturbative statement, not a statement about clever trial Hamiltonians — a
dimension count, with a factor 3/2 of slack in the wrong direction.

Two corollaries worth keeping:

- The obstruction *is* the sublattice imbalance `N_B - N_A = L^2` — the same
  number that gives Lieb's `S = N_cell/2`. **The projector sign problem here is
  the dual of the ferrimagnetism**: the imbalance guaranteeing the ordered
  moment is the imbalance forbidding a PH-compatible half-filled trial
  determinant. Neither can be removed without the other.
- Balanced bipartite lattices (plain honeycomb, square) have `N_A = N_B = N`,
  need `dim P = N`, and have max isotropic dimension `min(N,N) = N` — *exactly
  saturated*. That is why the projector works there at all, and why it is fussy
  about degeneracies at `E_F`: the trial state must be precisely a maximal
  isotropic subspace, with no slack to spare.

Consistent with this, every constructive attempt fails — now for a reason rather
than by accident:

- a boundary twist does not lift the flat band at all (it only shifts the
  k-grid; the band is pinned at zero at every k), and generic twist makes H_K
  complex, destroying `M_dn = M_up*`;
- an on-site term on A does nothing — `psi_A = 0`;
- *any* on-site term is PH-**even** (`J` is diagonal, so it commutes with every
  diagonal matrix) and so breaks `J H_T J = -H_T` outright. A **staggered**
  on-site term restores that only in combination with a translation, and the HS
  field breaks translation symmetry configuration by configuration — which makes
  the ensemble average real without making any individual weight real. That is a
  phase problem, not sign-freeness;
- a trial Hamiltonian built at `Ham_Vhyb = 0` is doubly doomed: X decouples, so
  every occupied X orbital is its own PH partner and `J` maps it to itself
  rather than to an empty orbital.

**=> run finite-T only, permanently.** This closes the question. The "untried
route" previously recorded here — constructing a determinant whose occupied
subspace maps onto its complement under PH — is precisely what the dimension
count rules out. Reaching T = 0 means the `Beta ~ L^2` ladder of section 6, not
the projector.

**ALF implementation.** `N_FL = 1`, `N_SUN = 2` — spin carried as an SU(N)
colour, ~2.5x faster than the old `N_FL = 2`. Hopping is built through the
predefined `Hopping_Matrix`. Incidental: bond disorder on A-B/A-X bonds is
PHS-preserving, so it would not spoil finite-T sign-freeness if ever wanted.

---

## 6. The physics programme

**Lieb's theorem** fixes the total spin at `S = N_cell/2` for *any* U, V > 0
(bipartite, sublattice imbalance 1 per cell, flat band half-filled at E_F). So
the total moment is quantised and V-independent; what moves with V is **where it
sits** — X at small V, B at large V. That real-space migration *is* the paper's
"real-space switching of local moments". The order is q=0 ferrimagnetic, A
anti-aligned to B and X — **not** cell-doubling Neel.

**The DMFT critique.** DMFT gives X-Mott insulator -> intermediate METAL ->
B-Mott insulator, the metal forced because the two insulators are topologically
distinct (Wannier centre switches), so no adiabatic connection without a gap
closing. But a flat band at E_F polarises for arbitrarily small U, which
single-site paramagnetic-biased DMFT should underweight — expect DQMC to replace
that metal with a ferrimagnetic insulator. **The question DQMC decides:** does
the topological metal vanish entirely, or survive as a single gap-closing QCP at
V* where majority and minority flat bands cross?

Measurement order (details, normalisations and shapes in
`README_DecoratedGraphene.md`):

1. **`D_A, D_B, D_X` vs V at fixed U** — equal-time, cheap, decisive. At half
   filling `<n_alpha> = 1` exactly on all three orbitals by site-by-site PHS, so
   `Den` carries no information and the migration is invisible there; read it
   from the per-orbital double occupancy. `<n> = 1` also collapses
   `<S.S>_aa = (3/4)(<n_a> - 2 D_a)`, so moment and double occupancy are the
   same measurement. Lowest D owns the moment; the crossing locates V*.
2. **Orbital-resolved `S(q=0)`** — the 3x3 sign pattern (`S_AB, S_AX < 0`,
   `S_BX > 0`) confirms Lieb ferrimagnetism by inspection; the diagonal says
   where the ordered moment sits. Mermin-Wagner forbids finite-T LRO in 2D, so
   this is a T=0 statement: beta~L ladder, extrapolate in 1/L.
3. **Charge gap from tau-Green (`Ltau = 1`)** — the expensive one, and the
   actual payoff. Steps 1-2 locate V* cheaply so fine V-resolution is only
   needed near it.

Hazards: the flat band sits exactly at E_F, which is a finite-size k-grid
hazard; V=0 is singular (X decouples into free moments).
