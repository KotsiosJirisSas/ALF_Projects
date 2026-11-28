#!/usr/bin/env python3
"""Orbital-resolved wrapper around py_alf's default analysis.

NOT part of upstream ALF / pyALF (added on DecoratedGrapheneClaude).
How to run it: see Analysis/README_py_alf_analysis_orb.md.

Drop-in replacement for ``py_alf.analysis.analysis``: same arguments, same
``res.pkl`` / ``res/`` output, plus

1. orbital-resolved time-displaced observables (``orb=True``, default);
2. optionally (``matsubara='G'`` or ``'full'``) the Matsubara Green function
   G_ab(k, i w_n) built per jackknife sample, and quantities derived from it
   that locate Green-function zeros and poles and their orbital character.

----------------------------------------------------------------------------
1. Orbital-resolved time-displaced observables
----------------------------------------------------------------------------
py_alf.ana.ana_tau traces the time-displaced correlators over the orbitals
before the jackknife (``J_obs[n].trace(axis1=0, axis2=1)``), so ``<obs>K`` /
``<obs>R`` of every ``*_tau`` observable are Tr_orb only, although data.h5
holds the full (a, b) matrix.  We repeat py_alf's time-displaced analysis
WITHOUT the trace (same ReadObs -> skip / rebin / background / jackknife,
same ``symmetry``) and add, for each ``<obs>`` ending in ``_tau``:

   ``<obs>K_orb``      complex, shape (N_orb, N_orb, N_tau, N_k)
   ``<obs>K_orb_err``  complex: Re = error of Re part, Im = error of Im part
   ``<obs>R_orb``, ``<obs>R_orb_err``   same, real space (N_r last)

plus text files ``res/<obs>/<kx>_<ky>/dat_<a>_<b>`` and
``res/<obs>/R0_<a>_<b>`` with columns tau, Re, err, Im, err
(a, b counted from 1).

Index convention (ALF's):  ``X[a, b, tau, k] = < O_a(k, tau) O_b(-k, 0) >``,
e.g. Green: ``< c_a(k, tau) c_b^dag(k, 0) >`` with a the orbital at time tau.
data.h5 stores the two orbital axes in the reverse order
(``obser[bin, b, a, tau, k]``), and py_alf passes that order straight
through, so py_alf's own matrices (e.g. ``Green_eqK[i, j]``) are
``X[j, i]`` in this convention.  The ``_orb`` arrays here are transposed back.

CAVEAT on ``symmetry``: py_alf's ``symmetrize`` only permutes k points.  For
an orbital matrix that is exact only for orbitals sitting ON the symmetry
centre; elements involving an orbital off the centre (B for a C3 about A)
pick up k-dependent phases that a pure permutation ignores.  The Matsubara
part below therefore never symmetrizes raw matrices, only gauge-invariant
scalars.

----------------------------------------------------------------------------
2. Matsubara Green function  (matsubara='G' or 'full')
----------------------------------------------------------------------------
For each jackknife sample of ``Green_tau`` (stored ALF convention
G_ALF(k, tau) = < c(k, tau) c^dag(k, 0) >, tau in [0, beta]):

a) NORMALISATION.  The exact sum rule G_ALF(k, 0) + G_ALF(k, beta) = 1 holds
   configuration by configuration, so every bin must satisfy it.  A constant
   deviation means a measurement-counter problem (the DecoratedGraphene ObserT
   incremented Obs_tau%N on every time slice -> all _tau observables divided by
   Ltrot+2).  With ``fix_norm=True`` (default) each bin is divided by its
   measured sum-rule value; the factor is printed and stored.

b) EXACT SYMMETRIES, imposed per bin (each is exact in expectation; the
   violation is printed first, as relative size and in units of the jackknife
   error, so noise shows up as a few sigma at most):
   - Hermiticity  G_ab(k, tau) = conj G_ba(k, tau)  (spectral representation);
   - particle-hole (``sublattice`` = (+1,-1,-1) for A,B,X): half filling +
     bipartite + real hopping give, in ALF's Fourier gauge,
        G_ab(k, tau) = e_a e_b G_ab(k, beta - tau).
     ``sublattice=None`` disables this one.
   Together they make the B/X block of the Hermitian part and Re(g0) below
   vanish identically, as they must.

c) TRANSFORM (standard sign convention, G = -<T c c^dag>):
        G_ab(k, i w_n) = - int_0^beta dtau e^{i w_n tau} G_ALF_ab(k, tau),
   w_n = (2n+1) pi / beta, n = 0 .. n_matsubara-1.  Trapezoid rule with the
   Euler-Maclaurin endpoint correction (error O(dtau^4) instead of O(dtau^2)).

   Stored (matsubara='G' and 'full'):
     res.pkl: ``<obs>W`` (N_orb, N_orb, N_w, N_k) complex mean,
              ``<obs>W_err`` (Re/Im errors packed as complex),
              ``<obs>W_omega``, ``<obs>W_norm`` (sum-rule factor per bin)
     ``res/<obs>_matsubara.h5``: the same plus ``jack`` = ALL jackknife
              samples (N_bins, N_orb, N_orb, N_w, N_k), the k list, omega,
              beta.  Use ``load_matsubara`` + ``jack_apply`` to compute your
              own nonlinear quantities with correct jackknife errors.
     text: ``res/<obs>_matsubara/<kx>_<ky>/Gw_<a>_<b>``:
              n, w_n, Re, err, Im, err

d) DERIVED QUANTITIES (matsubara='full'), per sample, per (w_n, k):
   With PHS the Hermitian part  H = (G + G^dag)/2 = -int cos(w tau) G_ALF
   contains ONLY the inter-sublattice elements (A-B, A-X) at every w_n, so
        H = [[0, M], [M^dag, 0]],   M = (H_AB, H_AX)  (1x2),
   which has a symmetry-enforced null vector at every w_n, whatever the
   physics.  Its zero eigenvalue is therefore NOT a zero/pole diagnostic.
   What is informative:
     * the null vector  w = (0, H_AX, -H_AB)/norm  -> its orbital weights
       ``wB2`` = |w_B|^2, ``wX2`` = |w_X|^2 (gauge invariant; at U=0 the
       flat-band weights V^2/(V^2+|xi|^2) and |xi|^2/(V^2+|xi|^2));
     * the propagator in that channel  ``g0`` = w^dag G w  (purely imaginary
       with PHS), its self-energy ``Sigma0`` = i w_n - 1/g0, and
            ``Delta2`` = Re[ i w_n Sigma0 ].
       Flat-band POLE (metal):   g0 = -i/w_n          -> Delta2 = 0
       Split band, ZERO (gap D): g0 = -i w/(w^2+D^2)  -> Delta2 = D^2  (all n)
       i.e. Delta2(w_n -> 0) is the residue of the divergent self-energy, the
       k-resolved analogue of Hubbard-I's U^2/4.
     * ``eigH``: sorted eigenvalues of H (expect -|M|, 0, +|M|);
       ``svG``: sorted singular values of the full G(k, i w_n).
   Scalars are jackknifed and, if ``symmetry`` is given, symmetrised over k
   AFTER computation.  Stored in res.pkl as ``<obs>W_<name>`` (+ ``_err``)
   and as text ``res/<obs>_matsubara/<kx>_<ky>/derived``.
   Model assumption: N_orb = 3 with orbital 0 the only member of the + sublattice.

Usage:
    python py_alf_analysis_orb.py RUN_DIR [RUN_DIR ...] [--matsubara {G,full}]
    # or, exactly like py_alf.analysis.analysis:
    from py_alf_analysis_orb import analysis
    res = analysis(run_dir, matsubara='full', n_matsubara=16)
"""
import argparse
import os
import pickle
import sys

import h5py
import numpy as np
from py_alf.analysis import analysis as _py_alf_analysis
from py_alf.ana import ReadObs, error, symmetrize
from py_alf.exceptions import TooFewBinsError


# ---------------------------------------------------------------------------
# 1. orbital-resolved time-displaced observables
# ---------------------------------------------------------------------------
def read_tau_orb(directory, obs_name):
    """Jackknife bins of a time-displaced observable in ALF order [a, b].

    Returns J (N_bins, N_orb, N_orb, N_tau, N_k), dtau, latt.
    """
    J_obs, _, J_sign, _, _, dtau, latt = ReadObs(directory, obs_name).all()
    if len(J_obs) < 2:
        raise TooFewBinsError()
    # J_obs: (bins, b, a, tau, k) as stored -> (bins, a, b, tau, k)
    J = np.array([J_obs[n] / J_sign[n] for n in range(len(J_sign))])
    return J.transpose(0, 2, 1, 3, 4), dtau, latt


def ana_tau_orb(directory, obs_name, sym=None):
    """py_alf.ana.ana_tau without the orbital trace.

    Returns mean and error arrays (complex) in k and r space, shape
    (N_orb, N_orb, N_tau, N), ALF index order [a, b].
    """
    J, dtau, latt = read_tau_orb(directory, obs_name)
    if sym is not None:
        J = symmetrize(latt, sym, J)          # acts on the last (k) axis

    m_K, e_K = _mean_err(J)
    m_R, e_R = _mean_err(latt.fourier_K_to_R(J))
    return m_K, e_K, m_R, e_R, dtau, latt


def _mean_err(X):
    """Jackknife mean and error of complex samples (first axis = samples)."""
    m_r, e_r, m_i, e_i = error(X, imag=True)
    return m_r + 1j*m_i, e_r + 1j*e_i


def _kdir(directory, sub, k):
    d = os.path.join(directory, 'res', sub, '{:.2f}_{:.2f}'.format(*k))
    os.makedirs(d, exist_ok=True)
    return d


def write_res_tau_orb(directory, obs_name, m_k, e_k, m_r, e_r, dtau, latt):
    """Text output next to py_alf's res/<obs>/<k>/dat files."""
    N_orb, _, N_tau, _ = m_k.shape
    taus = np.linspace(0., (N_tau-1)*dtau, num=N_tau)
    fmt = ['%14.7f'] + 4*['%16.8f']
    hdr = 'tau  Re  err(Re)  Im  err(Im)'
    for n in range(latt.N):
        d = _kdir(directory, obs_name, latt.k[n])
        for a in range(N_orb):
            for b in range(N_orb):
                np.savetxt(os.path.join(d, f'dat_{a+1}_{b+1}'),
                           np.column_stack([taus,
                                            m_k[a, b, :, n].real, e_k[a, b, :, n].real,
                                            m_k[a, b, :, n].imag, e_k[a, b, :, n].imag]),
                           fmt=fmt, header=hdr)
    n0 = latt.invlistr[0, 0]
    for a in range(N_orb):
        for b in range(N_orb):
            np.savetxt(os.path.join(directory, 'res', obs_name, f'R0_{a+1}_{b+1}'),
                       np.column_stack([taus,
                                        m_r[a, b, :, n0].real, e_r[a, b, :, n0].real,
                                        m_r[a, b, :, n0].imag, e_r[a, b, :, n0].imag]),
                       fmt=fmt, header=hdr)


# ---------------------------------------------------------------------------
# 2. Matsubara Green function
# ---------------------------------------------------------------------------
def tau_to_matsubara(G_tau, dtau, n_matsubara, endpoint_correction=True):
    """G(i w_n) = - int_0^beta e^{i w_n tau} G_ALF(tau) dtau.

    G_tau: (..., N_tau, N_k) on the closed grid tau = 0, dtau, ..., beta.
    Returns (..., N_w, N_k) and omega (N_w,).
    """
    N_tau = G_tau.shape[-2]
    beta = (N_tau - 1) * dtau
    tau = np.arange(N_tau) * dtau
    omega = (2*np.arange(n_matsubara) + 1) * np.pi / beta
    ph = np.exp(1j * np.outer(tau, omega))                  # (N_tau, N_w)
    wts = np.full(N_tau, dtau)
    wts[0] = wts[-1] = dtau / 2
    G_w = np.einsum('...tk,tn->...nk', G_tau, ph * wts[:, None])
    if endpoint_correction:
        # Euler-Maclaurin: int f = T - dtau^2/12 (f'(beta) - f'(0)) + O(dtau^4),
        # f = e^{i w tau} G(tau), one-sided 2nd-order derivatives.
        def f(t):
            return G_tau[..., t, :][..., None, :] * ph[t][:, None]
        df0 = (-3*f(0) + 4*f(1) - f(2)) / (2*dtau)
        dfb = (3*f(N_tau-1) - 4*f(N_tau-2) + f(N_tau-3)) / (2*dtau)
        G_w = G_w - dtau**2 / 12 * (dfb - df0)
    return -G_w, omega


def _prepare_green(J, dtau, sublattice, fix_norm):
    """Sum-rule normalisation and PH symmetrisation of jackknife bins."""
    N_orb = J.shape[1]
    sumrule = np.einsum('naak->n', (J[:, :, :, 0, :] + J[:, :, :, -1, :]).real) \
        / (N_orb * J.shape[-1])
    dev = np.abs(sumrule - 1).max()
    print(f"  sum rule G(0)+G(beta)=1: measured {sumrule.mean():.10g}"
          f" (spread over bins {np.ptp(sumrule):.2e})")
    if dev > 1e-6:
        if fix_norm:
            print(f"  -> dividing every bin by its sum-rule value"
                  f" (factor 1/{1/sumrule.mean():.6g}).")
            J = J / sumrule[:, None, None, None, None]
        else:
            print("  WARNING: sum rule violated and fix_norm=False;"
                  " absolute values will be wrong.")
    # Exact symmetries, imposed per bin after reporting their violation in
    # units of the jackknife error (pure noise: max |z| ~ 3-4 over all entries).
    dag = np.conj(J.transpose(0, 2, 1, 3, 4))
    print("  Hermiticity G_ab(k,tau) = conj G_ba(k,tau): "
          + _violation(J - dag, J))
    J = 0.5 * (J + dag)
    ph_dev = None
    if sublattice is not None:
        e = np.asarray(sublattice, dtype=float)
        ee = (e[:, None] * e[None, :])[None, :, :, None, None]
        rev = ee * J[:, :, :, ::-1, :]
        ph_dev = _violation(J - rev, J)
        print("  PH relation G_ab(tau) = e_a e_b G_ab(beta-tau): " + ph_dev)
        J = 0.5 * (J + rev)
    return J, sumrule, ph_dev


def _violation(D, J):
    """Max relative size and max significance (|mean|/err) of a deviation."""
    m, e = _mean_err(D)
    rel = np.abs(m).max() / np.abs(J.mean(0)).max()
    with np.errstate(divide='ignore', invalid='ignore'):
        z = np.nanmax(np.where(np.abs(e) > 1e-14 * np.abs(J).max(),
                               np.maximum(np.abs(m.real)/np.maximum(e.real, 1e-300),
                                          np.abs(m.imag)/np.maximum(e.imag, 1e-300)),
                               0.))
    return f"max relative violation {rel:.2e}, max significance {z:.1f} sigma"


def _derived(Gw, omega):
    """Zero/pole diagnostics for one sample. Gw: (3, 3, N_w, N_k)."""
    G = np.moveaxis(Gw, (0, 1), (-2, -1))                     # (N_w, N_k, 3, 3)
    H = 0.5 * (G + np.conj(np.swapaxes(G, -1, -2)))
    MB, MX = H[..., 0, 1], H[..., 0, 2]
    nrm = np.sqrt(np.abs(MB)**2 + np.abs(MX)**2)
    nrm = np.where(nrm > 0, nrm, np.nan)
    w = np.zeros(G.shape[:-1], dtype=complex)                 # (N_w, N_k, 3)
    w[..., 1] = MX / nrm
    w[..., 2] = -MB / nrm
    g0 = np.einsum('wka,wkab,wkb->wk', np.conj(w), G, w)
    iw = 1j * omega[:, None]
    sigma0 = iw - 1.0 / g0
    return {
        'wB2': np.abs(w[..., 1])**2,
        'wX2': np.abs(w[..., 2])**2,
        'g0': g0,
        'Sigma0': sigma0,
        'Delta2': (iw * sigma0).real,
        'eigH': np.moveaxis(np.linalg.eigvalsh(H), -1, 0),   # (3, N_w, N_k)
        'svG': np.moveaxis(np.linalg.svd(G, compute_uv=False)[..., ::-1], -1, 0),
    }


def ana_matsubara(directory, obs_name='Green_tau', n_matsubara=16,
                  level='full', sublattice=(1, -1, -1), fix_norm=True,
                  sym=None, endpoint_correction=True):
    """Matsubara analysis of a time-displaced Green function. See module doc.

    Returns a dict of results (also merged into res.pkl by ``analysis``).
    """
    J, dtau, latt = read_tau_orb(directory, obs_name)
    N_bins = J.shape[0]
    J, sumrule, ph_dev = _prepare_green(J, dtau, sublattice, fix_norm)

    Gw = np.empty(J.shape[:3] + (n_matsubara, J.shape[-1]), dtype=complex)
    for i in range(N_bins):                                   # bounded memory
        Gw[i], omega = tau_to_matsubara(J[i], dtau, n_matsubara,
                                        endpoint_correction)
    del J
    beta = np.pi / omega[0]
    bad = omega * dtau > 0.5
    if bad.any():
        print(f"  WARNING: w_n * dtau > 0.5 for n >= {np.argmax(bad)}: the tau grid"
              " cannot resolve these frequencies; trust only lower n.")

    out = {}
    key = obs_name + 'W'
    out[key], out[key+'_err'] = _mean_err(Gw)
    out[key+'_omega'] = omega
    out[key+'_norm'] = sumrule
    out[key+'_PHviolation'] = ph_dev

    os.makedirs(os.path.join(directory, 'res'), exist_ok=True)
    with h5py.File(os.path.join(directory, 'res', obs_name+'_matsubara.h5'), 'w') as f:
        f['jack'] = Gw
        f['mean'], f['err'] = out[key], out[key+'_err']
        f['omega'], f['k'], f['norm'] = omega, latt.k, sumrule
        f.attrs['beta'] = beta
        f.attrs['convention'] = ('jack[sample, a, b, n, k] = G_ab(k, i w_n) = '
                                 '-int e^{i w tau} <c_a(k,tau) c_b^dag(k,0)>; '
                                 'jackknife samples: apply f per sample, then '
                                 'py_alf.ana.error. Orbitals 0=A, 1=B, 2=X.')

    sub = obs_name + '_matsubara'
    fmt = ['%6d', '%14.7f'] + 4*['%18.10e']
    m, e = out[key], out[key+'_err']
    N_orb = m.shape[0]
    for nk in range(latt.N):
        d = _kdir(directory, sub, latt.k[nk])
        for a in range(N_orb):
            for b in range(N_orb):
                np.savetxt(os.path.join(d, f'Gw_{a+1}_{b+1}'),
                           np.column_stack([np.arange(n_matsubara), omega,
                                            m[a, b, :, nk].real, e[a, b, :, nk].real,
                                            m[a, b, :, nk].imag, e[a, b, :, nk].imag]),
                           fmt=fmt, header='n  w_n  Re  err(Re)  Im  err(Im)')

    if level == 'full':
        if N_orb != 3:
            raise NotImplementedError('derived quantities assume N_orb = 3 (A, B, X)')
        D = [_derived(Gw[i], omega) for i in range(N_bins)]
        cols, hdr = [np.arange(n_matsubara), omega], ['n', 'w_n']
        res_d = {}
        for name in D[0]:
            X = np.array([d[name] for d in D])
            if sym is not None:
                X = symmetrize(latt, sym, X)
            mm, ee = _mean_err(X)
            if not np.iscomplexobj(D[0][name]):
                mm, ee = mm.real, ee.real
            out[f'{key}_{name}'], out[f'{key}_{name}_err'] = mm, ee
            res_d[name] = (mm, ee)
        for nk in range(latt.N):
            c, h = list(cols), list(hdr)
            for name in ('wB2', 'wX2', 'Delta2'):
                c += [res_d[name][0][:, nk], res_d[name][1][:, nk]]
                h += [name, 'err']
            c += [res_d['g0'][0][:, nk].imag, res_d['g0'][1][:, nk].imag,
                  res_d['g0'][0][:, nk].real, res_d['g0'][1][:, nk].real]
            h += ['Im_g0', 'err', 'Re_g0', 'err']
            for j in range(3):
                c += [res_d['eigH'][0][j, :, nk], res_d['eigH'][1][j, :, nk]]
                h += [f'eigH{j}', 'err']
            np.savetxt(os.path.join(_kdir(directory, sub, latt.k[nk]), 'derived'),
                       np.column_stack(c), header='  '.join(h),
                       fmt=['%6d'] + (len(c)-1)*['%18.10e'])
    return out


def load_matsubara(directory, obs_name='Green_tau'):
    """Read res/<obs>_matsubara.h5 into a dict (jack, mean, err, omega, k, ...)."""
    with h5py.File(os.path.join(directory, 'res', obs_name+'_matsubara.h5'), 'r') as f:
        dic = {k: f[k][()] for k in f}
        dic.update(f.attrs)
    return dic


def jack_apply(func, jack, *args, **kwargs):
    """Apply ``func`` to every jackknife sample and return (mean, error).

    ``func(G, *args, **kwargs)`` gets one sample G[a, b, n, k] and returns an
    array (real or complex).  Errors are correct for nonlinear ``func``.
    Complex results: error is Re-error + 1j * Im-error.
    """
    X = np.array([func(G, *args, **kwargs) for G in jack])
    if np.iscomplexobj(X):
        return _mean_err(X)
    return error(X)


# ---------------------------------------------------------------------------
# driver
# ---------------------------------------------------------------------------
def _override_errors(directory, N_skip, N_rebin):
    """Temporarily force n_skip / n_rebin for EVERY observable.

    py_alf reads them from RUN_DIR/parameters (namelist &VAR_errors, or a
    per-observable namelist such as &Green_tau, which takes precedence).  We
    set them in &VAR_errors and in every per-observable namelist that defines
    them, and return a function restoring the file byte for byte.
    """
    import f90nml
    fname = os.path.join(directory, 'parameters')
    with open(fname, 'rb') as f:
        original = f.read()
    nml = f90nml.read(fname)
    new = {'n_skip': N_skip, 'n_rebin': N_rebin}
    patch = {}
    for group in nml:
        for key, val in new.items():
            if val is not None and (group == 'var_errors' or key in nml[group]):
                patch.setdefault(group, {})[key] = int(val)
    f90nml.patch(fname, patch, fname + '_temp')
    os.replace(fname + '_temp', fname)

    def restore():
        with open(fname, 'wb') as f:
            f.write(original)
    return restore


def analysis(directory, symmetry=None, custom_obs=None, do_tau=True,
             always=False, orb=True, matsubara=None, n_matsubara=16,
             matsubara_obs='Green_tau', sublattice=(1, -1, -1), fix_norm=True,
             endpoint_correction=True, N_skip=None, N_rebin=None):
    """py_alf.analysis.analysis + orbital-resolved / Matsubara extras.

    The first five arguments are py_alf's, with identical meaning.
    N_skip, N_rebin : int|None
        Warm-up bins to drop / bins to combine before the jackknife, for ALL
        observables (py_alf's part included).  None = take them from
        RUN_DIR/parameters as usual.  When given, they are written into the
        parameters file only for the duration of the call (which also makes
        py_alf redo its part) and the file is restored afterwards.  The
        values actually used are stored in res.pkl as 'N_skip_used' and
        'N_rebin_used'.
    orb : bool            orbital-resolved *_tau observables (section 1)
    matsubara : None|'G'|'full'
        None: off.  'G': G(k, i w_n) with errors + all jackknife samples
        (res/<obs>_matsubara.h5).  'full': also the derived zero/pole
        quantities.  Needs do_tau=True and Ltau=1 data.
    n_matsubara : int     number of positive fermionic frequencies
    matsubara_obs : str   time-displaced Green function to transform
    sublattice : tuple|None  bipartite signs per orbital for the PH relation
    fix_norm : bool       normalise bins by the exact sum rule
    endpoint_correction : bool  Euler-Maclaurin correction of the trapezoid
    Returns the res.pkl dict.
    """
    restore = None
    if N_skip is not None or N_rebin is not None:
        restore = _override_errors(directory, N_skip, N_rebin)
    try:
        return _analysis(directory, symmetry, custom_obs, do_tau, always, orb,
                         matsubara, n_matsubara, matsubara_obs, sublattice,
                         fix_norm, endpoint_correction)
    finally:
        if restore is not None:
            restore()


def _analysis(directory, symmetry, custom_obs, do_tau, always, orb,
              matsubara, n_matsubara, matsubara_obs, sublattice, fix_norm,
              endpoint_correction):
    from py_alf.ana import Parameters
    par = Parameters(directory)
    per_obs = {g: dict(v) for g, v in par._nml.items()
               if g != 'var_errors' and ('n_skip' in v or 'n_rebin' in v)}
    print(f"Binning (from &VAR_errors): N_skip = {par.N_skip()},"
          f" N_rebin = {par.N_rebin()}"
          + (f"; per-observable overrides: {per_obs}" if per_obs else ""))
    _py_alf_analysis(directory, symmetry=symmetry, custom_obs=custom_obs,
                     do_tau=do_tau, always=always)
    pkl = os.path.join(directory, 'res.pkl')
    with open(pkl, 'rb') as f:
        dic = pickle.load(f)
    dic['N_skip_used'], dic['N_rebin_used'] = par.N_skip(), par.N_rebin()
    if not do_tau:
        if matsubara:
            print("matsubara requested but do_tau=False: skipped.")
        with open(pkl, 'wb') as f:
            pickle.dump(dic, f)
        return dic

    with h5py.File(os.path.join(directory, 'data.h5'), 'r') as f:
        list_tau = [o for o in f if o.endswith('_tau')]

    if orb:
        print("Time displaced observables, orbital-resolved:")
        for obs_name in list_tau:
            print(obs_name)
            try:
                m_k, e_k, m_r, e_r, dtau, latt = \
                    ana_tau_orb(directory, obs_name, sym=symmetry)
            except TooFewBinsError:
                print("Too few bins, skipping.")
                continue
            if obs_name + 'K' in dic:   # consistency with the traced original
                dev = np.abs(np.trace(m_k, axis1=0, axis2=1).real
                             - dic[obs_name+'K']).max()
                assert dev < 1e-10, f'{obs_name}: trace(K_orb) != {obs_name}K ({dev})'
            write_res_tau_orb(directory, obs_name, m_k, e_k, m_r, e_r, dtau, latt)
            dic[obs_name+'K_orb'] = m_k
            dic[obs_name+'K_orb_err'] = e_k
            dic[obs_name+'R_orb'] = m_r
            dic[obs_name+'R_orb_err'] = e_r

    if matsubara:
        if matsubara not in ('G', 'full'):
            raise ValueError("matsubara must be None, 'G' or 'full'")
        if matsubara_obs not in list_tau:
            print(f"matsubara: {matsubara_obs} not in data.h5 (Ltau=0?), skipped.")
        else:
            print(f"Matsubara analysis of {matsubara_obs} (level '{matsubara}'):")
            try:
                dic.update(ana_matsubara(
                    directory, matsubara_obs, n_matsubara, matsubara,
                    sublattice, fix_norm, symmetry, endpoint_correction))
            except TooFewBinsError:
                print("Too few bins, skipping.")

    with open(pkl, 'wb') as f:
        pickle.dump(dic, f)
    return dic


analysis_orb = analysis     # backwards-compatible name


def _main(argv):
    p = argparse.ArgumentParser(
        description='py_alf analysis + orbital-resolved and Matsubara extras.')
    p.add_argument('dirs', nargs='+', help='run directories (containing data.h5)')
    p.add_argument('--matsubara', choices=['G', 'full'], default=None,
                   help="'G': G(k,iw_n) + jackknife samples; 'full': + derived")
    p.add_argument('--nmats', type=int, default=16, help='number of w_n (default 16)')
    p.add_argument('--no-orb', action='store_true',
                   help='skip orbital-resolved tau output')
    p.add_argument('--no-tau', action='store_true',
                   help='skip all time-displaced analysis (as py_alf do_tau=False)')
    p.add_argument('--always', action='store_true',
                   help='redo py_alf analysis even if results are up to date')
    p.add_argument('--nskip', type=int, default=None,
                   help='override n_skip for all observables (parameters file restored after)')
    p.add_argument('--nrebin', type=int, default=None,
                   help='override N_rebin for all observables (parameters file restored after)')
    a = p.parse_args(argv)
    for d in a.dirs:
        analysis(d, do_tau=not a.no_tau, always=a.always, orb=not a.no_orb,
                 matsubara=a.matsubara, n_matsubara=a.nmats,
                 N_skip=a.nskip, N_rebin=a.nrebin)


if __name__ == '__main__':
    _main(sys.argv[1:])
