# Running the extended py_alf analysis (`py_alf_analysis_orb.py`)

Not upstream ALF. A drop-in replacement for `py_alf.analysis.analysis`: it runs
that function unchanged (so `res.pkl` and `res/` contain everything they usually
do), then adds orbital-resolved `*_tau` output and, if asked, the Matsubara
Green function with zero/pole diagnostics. Full conventions are in the module
docstring.

## Run it

Use the pyALF venv (`~/venvs/pyalf`).

From Python, called just like py_alf's `analysis`:

```python
import sys; sys.path.insert(0, '/path/to/ALF/Analysis')
from py_alf_analysis_orb import analysis

res = analysis(run_dir)                                   # = py_alf + orbital-resolved tau
res = analysis(run_dir, matsubara='G')                    # + G(k, i w_n) and its jackknife samples
res = analysis(run_dir, matsubara='full', n_matsubara=16) # + zero/pole diagnostics
```

All of py_alf's arguments (`symmetry`, `custom_obs`, `do_tau`, `always`) work
as before.

**Binning.** By default, skipping and rebinning come from `RUN_DIR/parameters`,
as in py_alf: `&VAR_errors` (`n_skip`, `N_rebin`), or a per-observable
namelist such as `&Green_tau`, which takes precedence. To set them in the
call instead, for every observable (py_alf's part included):

```python
res = analysis(run_dir, always=True, matsubara='full', N_skip=2, N_rebin=4)
```

The values are written into `parameters` only for the duration of the call,
and the file is restored afterwards. The values used are printed and stored as
`res['N_skip_used']` and `res['N_rebin_used']`. The number of jackknife samples
is (N_bins - skipped)/N_rebin. If that isn't a whole number, py_alf drops
the extra bins at the start. Keep about 20 or more samples for ratios like Delta2.
Command-line equivalent: `--nskip 2 --nrebin 4`.

The switch for the Matsubara part is `matsubara`:

| `matsubara` | adds |
|---|---|
| `None` (default) | nothing (only the orbital-resolved tau output; turn that off with `orb=False`) |
| `'G'` | G_ab(k, i w_n) mean and error, plus **all jackknife samples** in `res/Green_tau_matsubara.h5` |
| `'full'` | everything in `'G'`, plus null-vector orbital weights, g0, Sigma0, Delta2, eigenvalues and singular values |

From the shell:

```bash
python Analysis/py_alf_analysis_orb.py RUN_DIR [RUN_DIR ...] --matsubara full --nmats 16
python Analysis/py_alf_analysis_orb.py --help
```

Needs `Ltau = 1` runs (the analysis needs `Green_tau` in `data.h5`).

## What it prints first (read this)

- **Sum rule** G(k,0) + G(k,beta) = 1. If the measured value is not 1, every
  bin is rescaled and the factor is printed. Data from the DecoratedGraphene
  model before the `ObserT` counter fix show the factor 1/(Ltrot+2).
- **Hermiticity and particle-hole relation**, given as relative violation and as
  significance in sigma. At U = 0 these are about 1e-14. With noise expect a few
  sigma at most, across thousands of entries. Much more than that means
  something is wrong (filling, model, or orbital order).
- **Warning if w_n * dtau > 0.5**: the tau grid can't resolve those
  frequencies, so trust only lower n. At beta = 40 and dtau = 0.1, n <= 15 is fine.

## Outputs

`res.pkl` (load with pickle or `py_alf.analysis.load_res`):

- `Green_tauW[a, b, n, k]` (complex), with `Green_tauW_err` (Re error + 1j*Im error), `Green_tauW_omega`, `Green_tauW_norm`
- `'full'` level also adds `Green_tauW_<name>` and `_err` for `wB2`, `wX2`, `g0`, `Sigma0`, `Delta2` (shape `[n, k]`), and for `eigH` and `svG` (shape `[3, n, k]`)

Text files in `res/Green_tau_matsubara/<kx>_<ky>/`:

- `Gw_<a>_<b>`: columns n, w_n, Re, err, Im, err (orbitals counted from 1: 1=A, 2=B, 3=X)
- `derived` (`'full'` only): columns n, w_n, wB2, err, wX2, err, Delta2, err, Im g0, err, Re g0, err, eigH0..2 with errors

Orbitals are 0=A, 1=B, 2=X in arrays. G uses the standard sign,
G(i w_n) = -int_0^beta e^{i w_n tau} <c(k,tau) c^dag(k,0)>.

## How to read the diagnostics

- `wB2`, `wX2` (n = 0): the B/X weight of the null vector of the Hermitian part. That
  is, the orbital character of the flat-band channel at each k. At U = 0 they equal
  V^2/(V^2+|xi|^2) and |xi|^2/(V^2+|xi|^2). At K, wB2 = 1 by C3 symmetry.
- `Delta2(n, k)` = Re[i w_n Sigma0]: **tends to a constant D^2 > 0 as w_n -> 0 = a zero**
  (gap D in that channel, i.e. Mott/Stoner splitting). **Tends to 0 = a pole** (metal).
  This only separates the two when pi*T << D, so use beta*t >= 40, and check
  the result is stable between beta values.
- The zero eigenvalue of the Hermitian part is enforced by symmetry at every
  w_n. It is not a diagnostic.

## Computing your own quantities, with correct errors

`matsubara='G'` is enough for this. Apply your function to each jackknife sample:

```python
from py_alf_analysis_orb import load_matsubara, jack_apply
M = load_matsubara(run_dir)            # dict: jack, mean, err, omega, k, norm, beta
# M['jack'][sample, a, b, n, k]

def my_quantity(G):                     # G[a, b, n, k] for one sample
    return np.linalg.eigvalsh(0.5*(G + G.conj().swapaxes(0, 1))[..., 0, :].transpose(2, 0, 1))

mean, err = jack_apply(my_quantity, M['jack'])
```

Don't compute nonlinear quantities from `M['mean']` and propagate errors by
hand: the jackknife samples exist for exactly this.

## Caveats

- `symmetry=` (py_alf k-point symmetrization) is applied only to the derived
  gauge-invariant scalars, never to raw Matsubara matrices. A pure k-permutation
  is wrong for elements involving B, which sits off the C3 centre. The
  orbital-resolved `*_tau` output still passes `symmetry` to the raw matrices,
  as py_alf does, so don't use `symmetry` there for off-diagonal elements.
- `'full'` assumes N_orb = 3 with A the only orbital on the + sublattice (this model).
