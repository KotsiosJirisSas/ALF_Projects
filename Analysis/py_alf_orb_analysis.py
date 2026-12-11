#!/usr/bin/env python3
"""
py_alf_orb_analysis.py -- model-agnostic analysis of ALF observables.

You give it a dict {observable_name: level} and it reads data.h5 of an ALF run,
skips/rebins/jackknifes the bins (py_alf conventions: N_skip, N_rebin from the
`parameters` file), divides by the sign bin by bin, and stores the result.

Levels are cumulative:

  level 1  ('mean')  _scal: mean +- err of every component.
                     _eq/_tau: orbital trace, Tr_a O_aa(k[,tau]), mean +- err.
  level 2  ('orb')   + full orbital resolution O_ab(k[,tau]) mean +- err
                       (optionally also in real space, spec 'r_space': True).
  level 3  ('freq')  _tau only: + Fourier transform tau -> i omega_n,
                       O_ab(k, i w_n) mean +- err (and its orbital trace).
  level 4  ('full')  + the jackknife bins of the highest-level quantity, written
                       to an HDF5 side file, so that any non-linear function
                       (self-energy, Delta^2, inverse, ...) can be jackknifed later
                       with `jack_apply`.

ALF already stores lattice observables in momentum space (last index = k, in
the order of py_alf Lattice.k), so "FT to k" is free. Level 3 does the
imaginary-time transform with a cubic spline (not-a-knot) through all
N_tau = L_trotter+1 points on [0, beta], integrated exactly against
exp(i w tau). This reproduces the exact 1/(i w) tail coming from the endpoint
values and is O(dtau^4) accurate elsewhere. The transform is linear, so it is
applied to each jackknife bin and the errors are jackknife errors of the
transformed quantity.

Conventions
-----------
* Orbital order. Matrix element [a, b] is ALF's Obs_Latt(.., no_I=a, no_J=b), i.e. for
  Green_tau  X[a, b](k, tau) = <c_{k,a}(tau) c^dag_{k,b}(0)>  (one spin), with
  c_k = N^{-1/2} sum_R e^{-ik.R} c_R (unit-cell gauge).  In this order, at U = 0,
  Green(k, i w) = (i w - h(k))^{-1} with H = sum_k c^dag_k h(k) c_k and
  h_ab(k) = sum_bonds T e^{+ik.n} -- the matrix that Ham_Set builds.
  NB: py_alf.read_latt returns the TRANSPOSE ([bin, no1=no_J, no=no_I, ...]); this
  script swaps it back (spec 'alf_order': True, default).  With 'alf_order': False
  you get py_alf's raw order, which corresponds to h(k)^T = h(-k) for real hoppings.
  (Checked on THFIII free_L4: raw py_alf Green_eq = 2 f(h)^T to 3e-14.)
* Statistics: 'fermion' (w_n = (2n+1) pi/beta) or 'boson' (w_n = 2 n pi/beta).
  Default: 'fermion' if the observable name contains 'green' or 'sigma'
  (case-insensitive), else 'boson'.  Pass 'stat' explicitly for other fermionic
  custom observables.
* Prefactor of the transform: O(i w) = prefactor * int_0^beta e^{i w tau} O(tau).
  Default -1 for fermions (ALF Green_tau = <c(tau) c^dag(0)>, so this gives
  G = 1/(i w - h)), +1 for bosons (chi(i nu) = int e^{i nu tau} chi(tau)).
* Only n = 0 .. n_omega-1 are stored. Default n_omega = round((N_tau-1)/(2 pi)),
  i.e. w_n dtau <~ 1. Larger values are allowed up to w dtau < pi (warns above 1).

Per-observable spec
-------------------
The dict value can be a level (1, 2, 3, 4 or 'mean', 'orb', 'freq', 'full')
or a dict with key 'level' plus any of:
  stat            'fermion' | 'boson'
  prefactor       float (see above)
  n_omega         int
  scale           float, multiplies the observable (e.g. to fix a normalisation)
  r_space         bool, level>=2: also store O_ab(R[,tau])          (default False)
  orbital_gauge   bool, multiply O_ab(k) by exp(-i k.(d_a - d_b)) with the orbital
                  positions d_a from the lattice group (default False: ALF's
                  unit-cell gauge)
  bins_tau        bool, level 4 on _tau: also store the tau bins (large!) (default False)
  alf_order       bool, put the orbital matrix in ALF's (no_I, no_J) order   (default True)
  substract_back  bool, passed to py_alf read_latt                   (default True)

Output
------
`analyse(dir, obs_levels, out_pkl=..., bins_file=...)` returns a flat dict
(and writes it as a one-row pandas DataFrame pickle, index = run directory)
with the simulation parameters (data.h5/parameters/*) plus, for observable X:

  X_sign, X_sign_err, X_Nbins, X_level, X_axes_<key>
  _scal : X, X_err                                    shape (N_obs,)
  _eq   : X_K_tr, X_K_tr_err                          (N_k,)
          X_K, X_K_err                     (level 2)  (N_orb, N_orb, N_k)
          X_R, X_R_err                     (r_space)  (N_orb, N_orb, N_R)
  _tau  : X_K_tr, X_K_tr_err                          (N_tau, N_k)
          X_K, X_K_err                     (level 2)  (N_orb, N_orb, N_tau, N_k)
          X_R, X_R_err                     (r_space)  (N_orb, N_orb, N_tau, N_R)
          X_W, X_W_err, X_W_tr, X_W_tr_err (level 3)  (N_orb, N_orb, N_w, N_k), (N_w, N_k)
          X_omega, X_stat, X_prefactor
  meta  : X_k (N_k,2), X_r (N_R,2), X_tau (N_tau,), X_dtau, X_beta, X_N_orb, X_bins_file
Errors of complex quantities are complex: err_re + 1j*err_im.

Level-4 bins file (HDF5), group X:
  X/K_iw   (_tau)  jackknife bins, shape (N_bins, N_orb, N_orb, N_w, N_k)
  X/K_tau  (_tau, bins_tau or level-2 only) or X/K (_eq), X/obs (_scal)
  attrs: kind='jackknife', N_skip, N_rebin, axes; datasets omega, tau, k.

Usage
-----
  from py_alf_orb_analysis import (analyse, load_bins, jack_apply, sigma_from_bins,
                                   sigma_F_from_bins)
  res = analyse(run_dir, {'Green_tau': 'full', 'SigmaG_tau': 'full', 'Ener_scal': 1},
                out_pkl='analysed_data/run.pkl')
  Jg, att = load_bins(res['Green_tau_bins_file'], 'Green_tau')   # K_iw bins
  Js, _   = load_bins(res['SigmaG_tau_bins_file'], 'SigmaG_tau')
  # Dyson route; Hk: (N_k, N_orb, N_orb) in ALF order on the k points res['Green_tau_k']
  Sigma, Sigma_err, _ = sigma_from_bins(Jg, att['omega'], Hk)
  # equation-of-motion (F) route: Sigma = SigmaG . Green^{-1}, no Hk needed
  SigmaF, SigmaF_err, _ = sigma_F_from_bins(Js, Jg)

  CLI:  python py_alf_orb_analysis.py RUN_DIR [RUN_DIR ...] --obs Green_tau=full \
            --obs Ener_scal=1 --out-dir analysed_data
        python py_alf_orb_analysis.py --selftest
"""

import argparse
import os
import sys
import warnings

import numpy as np

LEVEL_NAMES = {'mean': 1, 'orb': 2, 'freq': 3, 'full': 4}

# --------------------------------------------------------------------------- #
#  jackknife helpers
# --------------------------------------------------------------------------- #


def jack_mean_err(J):
    """Mean and jackknife error over axis 0. Complex input -> complex error
    (err_re + 1j err_im)."""
    J = np.asarray(J)
    N = J.shape[0]
    if np.iscomplexobj(J):
        m = J.mean(axis=0)
        e = np.sqrt(np.var(J.real, axis=0) * N) + 1j * np.sqrt(np.var(J.imag, axis=0) * N)
        return m, e
    return J.mean(axis=0), np.sqrt(np.var(J, axis=0) * N)


def jack_apply(func, *Js, **kwargs):
    """Apply func(J1[i], J2[i], ..., **kwargs) to every jackknife bin.

    Returns (mean, err, bins) of the result. The inputs must have the same
    number of jackknife bins (axis 0) and come from the same run (same bins)."""
    N = len(Js[0])
    if any(len(J) != N for J in Js):
        raise ValueError('all inputs need the same number of jackknife bins')
    F = np.array([func(*(J[i] for J in Js), **kwargs) for i in range(N)])
    m, e = jack_mean_err(F)
    return m, e, F


def bare_from_jack(J):
    """Recover the (sign-divided) bare bins from jackknife bins of a linear
    estimator: X_i = sum_j J_j - (N-1) J_i. Exact for sign == 1."""
    J = np.asarray(J)
    N = J.shape[0]
    return J.sum(axis=0) - (N - 1) * J


# --------------------------------------------------------------------------- #
#  tau -> Matsubara
# --------------------------------------------------------------------------- #


def matsubara(beta, n_omega, stat):
    n = np.arange(n_omega)
    if stat == 'fermion':
        return (2 * n + 1) * np.pi / beta
    if stat == 'boson':
        return 2 * n * np.pi / beta
    raise ValueError(f'stat must be fermion or boson, got {stat!r}')


_T_CACHE = {}


def tau_to_matsubara_matrix(N_tau, dtau, omega, n_gauss=24):
    """Linear map T (N_w x N_tau) with  T @ f(tau_j) = int_0^beta e^{i w tau} s(tau) dtau,
    s = not-a-knot cubic spline through (tau_j, f_j), tau_j = j dtau, j = 0..N_tau-1."""
    from scipy.interpolate import CubicSpline
    key = (N_tau, float(dtau), tuple(np.round(omega, 12)), n_gauss)
    if key in _T_CACHE:
        return _T_CACHE[key]
    if N_tau < 4:
        raise ValueError('need at least 4 tau points for the spline transform')
    omega = np.asarray(omega, dtype=float)
    tau = np.arange(N_tau) * dtau
    c = CubicSpline(tau, np.eye(N_tau), axis=0, bc_type='not-a-knot').c   # (4, N_tau-1, N_tau)
    # c[k, j, m] multiplies (tau - tau_j)^(3-k) on interval j for unit data at m
    x, w = np.polynomial.legendre.leggauss(n_gauss)
    s = 0.5 * dtau * (x + 1.0)
    w = 0.5 * dtau * w
    ph = np.exp(1j * np.outer(omega, s))                                   # (N_w, n_g)
    M = np.stack([(w * s ** p * ph).sum(axis=1) for p in range(4)])        # (4, N_w): int_0^h s^p e^{iws}
    E = np.exp(1j * np.outer(tau[:-1], omega))                              # (N_tau-1, N_w)
    W = E[None, :, :] * M[::-1][:, None, :]                                 # (4, N_tau-1, N_w), k -> power 3-k
    T = W.reshape(-1, len(omega)).T @ c.reshape(-1, N_tau)
    _T_CACHE[key] = T
    return T


def tau_to_matsubara(X, dtau, omega, axis=-1, prefactor=1.0):
    """prefactor * int_0^beta e^{i w tau} X(tau) along `axis` (spline transform)."""
    X = np.moveaxis(np.asarray(X), axis, -1)
    T = tau_to_matsubara_matrix(X.shape[-1], dtau, omega)
    Y = prefactor * (X @ T.T)
    return np.moveaxis(Y, -1, axis)


# --------------------------------------------------------------------------- #
#  reading
# --------------------------------------------------------------------------- #


def parse_spec(name, spec):
    d = dict(spec) if isinstance(spec, dict) else {'level': spec}
    lev = d.get('level', 1)
    if isinstance(lev, str):
        lev = LEVEL_NAMES[lev.lower()] if lev.lower() in LEVEL_NAMES else int(lev)
    if lev not in (1, 2, 3, 4):
        raise ValueError(f'{name}: level must be 1-4 or mean/orb/freq/full, got {spec!r}')
    d['level'] = lev
    fermionic = any(t in name.lower() for t in ('green', 'sigma'))
    stat = d.get('stat', 'fermion' if fermionic else 'boson')
    d['stat'] = stat
    d.setdefault('prefactor', -1.0 if stat == 'fermion' else 1.0)
    d.setdefault('scale', 1.0)
    d.setdefault('r_space', False)
    d.setdefault('orbital_gauge', False)
    d.setdefault('bins_tau', False)
    d.setdefault('alf_order', True)
    d.setdefault('substract_back', True)
    d.setdefault('n_omega', None)
    return d


def read_params(directory):
    import h5py
    params = {}
    fn = os.path.join(directory, 'data.h5')
    with h5py.File(fn, 'r') as f:
        if 'parameters' in f:
            params.update(f['parameters'].attrs)
            for g in f['parameters']:
                params.update(f['parameters'][g].attrs)
    return {k: (v.item() if isinstance(v, np.ndarray) and v.size == 1 else v) for k, v in params.items()}


def list_observables(directory):
    import h5py
    with h5py.File(os.path.join(directory, 'data.h5'), 'r') as f:
        return [o for o in f if o.endswith(('_scal', '_eq', '_tau', '_hist'))]


def _kR_matrix(latt):
    """P with  X_R = X_K @ P  (same convention as py_alf Lattice.fourier_K_to_R)."""
    return np.exp(1j * latt.k @ latt.r.T) / latt.N          # (N_k, N_R)


def _orbital_positions(latt):
    uc = getattr(latt, 'unit_cell', None)
    if uc is None or not hasattr(uc, 'orbital_positions'):
        return None
    return np.asarray(uc.orbital_positions, dtype=float)[:, :2]


# --------------------------------------------------------------------------- #
#  analysis of one observable
# --------------------------------------------------------------------------- #


def _put(out, key, J):
    m, e = jack_mean_err(J)
    out[key] = m
    out[key + '_err'] = e


def analyse_obs(directory, name, spec, bins_file=None):
    """Analyse one observable. Returns a flat dict of results (see module doc)."""
    from py_alf.ana import Parameters, read_scal, read_latt
    s = parse_spec(name, spec)
    lev = s['level']
    out = {f'{name}_level': lev}
    par = Parameters(directory, name)
    bins_out = {}

    if name.endswith('_scal'):
        J, Js, _ = read_scal(directory, name)
        _put(out, name + '_sign', Js)
        J = s['scale'] * J / Js[:, None]
        _put(out, name, J)
        out[f'{name}_Nbins'] = len(J)
        out[f'{name}_axes'] = '(N_obs,)'
        if lev >= 4:
            bins_out['obs'] = (J, '(N_bins, N_obs)')

    elif name.endswith(('_eq', '_tau')):
        J, _Jb, Js, N_orb, N_tau, dtau, latt = read_latt(directory, name, substract_back=s['substract_back'])
        if s['alf_order']:
            J = np.swapaxes(J, 1, 2)                                 # py_alf [no_J, no_I] -> ALF [no_I, no_J]
        out[f'{name}_alf_order'] = bool(s['alf_order'])
        if len(J) < 2:
            raise RuntimeError(f'{name}: fewer than 2 bins after skip/rebin')
        is_tau = name.endswith('_tau')
        _put(out, name + '_sign', Js)
        J = s['scale'] * J / Js[:, None, None, None, None]          # (Nb, a, b, Nt, Nk)
        if s['orbital_gauge']:
            d = _orbital_positions(latt)
            if d is None:
                warnings.warn(f'{name}: no orbital positions found, orbital_gauge ignored')
            else:
                phase = np.exp(-1j * np.einsum('kx,abx->abk', latt.k, d[:, None, :] - d[None, :, :]))
                J = J * phase[None, :, :, None, :]
        if not is_tau:
            J = J[:, :, :, 0, :]                                      # (Nb, a, b, Nk)
        beta = dtau * (N_tau - 1)
        out.update({f'{name}_Nbins': len(J), f'{name}_N_orb': N_orb, f'{name}_k': np.array(latt.k),
                    f'{name}_r': np.array(latt.r), f'{name}_dtau': dtau})
        tau_ax = ', N_tau' if is_tau else ''
        if is_tau:
            out[f'{name}_tau'] = np.arange(N_tau) * dtau
            out[f'{name}_beta'] = beta

        # level 1: orbital trace
        _put(out, name + '_K_tr', np.trace(J, axis1=1, axis2=2))
        out[f'{name}_axes_K_tr'] = f'({tau_ax.lstrip(", ")}{", " if is_tau else ""}N_k)'
        # level 2: full orbital
        if lev >= 2:
            _put(out, name + '_K', J)
            out[f'{name}_axes_K'] = f'(N_orb, N_orb{tau_ax}, N_k)'
            if s['r_space']:
                _put(out, name + '_R', J @ _kR_matrix(latt))
                out[f'{name}_axes_R'] = f'(N_orb, N_orb{tau_ax}, N_R)'
        # level 3: Matsubara
        JW = None
        if lev >= 3 and is_tau:
            nw = s['n_omega'] if s['n_omega'] is not None else max(1, int(round((N_tau - 1) / (2 * np.pi))))
            omega = matsubara(beta, nw, s['stat'])
            if omega[-1] * dtau > np.pi:
                raise ValueError(f'{name}: n_omega={nw} gives w*dtau={omega[-1]*dtau:.2f} > pi (beyond Nyquist)')
            if omega[-1] * dtau > 1.0:
                warnings.warn(f'{name}: w_max*dtau = {omega[-1]*dtau:.2f} > 1, high-frequency points are spline-limited')
            T = tau_to_matsubara_matrix(N_tau, dtau, omega)
            JW = np.empty(J.shape[:3] + (nw, J.shape[-1]), dtype=complex)
            for i in range(len(J)):                                    # bin by bin: keeps memory flat
                JW[i] = s['prefactor'] * np.moveaxis(np.tensordot(T, J[i], axes=([1], [2])), 0, 2)
            _put(out, name + '_W', JW)
            _put(out, name + '_W_tr', np.trace(JW, axis1=1, axis2=2))
            out.update({f'{name}_omega': omega, f'{name}_stat': s['stat'],
                        f'{name}_prefactor': s['prefactor'],
                        f'{name}_axes_W': '(N_orb, N_orb, N_w, N_k)', f'{name}_axes_W_tr': '(N_w, N_k)'})
        elif lev >= 3:
            out[f'{name}_note'] = 'level 3 has no tau->iw step for _eq observables'
        # level 4: bins
        if lev >= 4:
            if JW is not None:
                bins_out['K_iw'] = (JW, '(N_bins, N_orb, N_orb, N_w, N_k)')
            if is_tau and (s['bins_tau'] or JW is None):
                bins_out['K_tau'] = (J, '(N_bins, N_orb, N_orb, N_tau, N_k)')
            if not is_tau:
                bins_out['K'] = (J, '(N_bins, N_orb, N_orb, N_k)')
    elif name.endswith('_hist'):
        raise NotImplementedError('_hist observables: use py_alf.ana.ana_hist')
    else:
        raise ValueError(f'{name}: unknown observable type (expect _scal, _eq or _tau)')

    if bins_out:
        if bins_file is None:
            bins_file = os.path.join(directory, 'res', 'analysis_bins.h5')
        _write_bins(bins_file, name, bins_out, out, par)
        out[f'{name}_bins_file'] = os.path.abspath(bins_file)
    return out


def _write_bins(bins_file, name, bins_out, out, par):
    import h5py
    os.makedirs(os.path.dirname(os.path.abspath(bins_file)), exist_ok=True)
    with h5py.File(bins_file, 'a') as f:
        if name in f:
            del f[name]
        g = f.create_group(name)
        g.attrs['kind'] = 'jackknife'
        g.attrs['note'] = 'jackknife bins of obs/sign after N_skip/N_rebin; use jack_apply / jack_mean_err'
        g.attrs['N_skip'] = par.N_skip()
        g.attrs['N_rebin'] = par.N_rebin()
        for key, (arr, axes) in bins_out.items():
            ds = g.create_dataset(key, data=arr)
            ds.attrs['axes'] = axes
        for key in ('omega', 'tau', 'k', 'r'):
            if f'{name}_{key}' in out:
                g.create_dataset(key, data=out[f'{name}_{key}'])
        for key in ('stat', 'prefactor', 'dtau', 'beta'):
            if f'{name}_{key}' in out:
                g.attrs[key] = out[f'{name}_{key}']


def load_bins(bins_file, name, which=None):
    """Load jackknife bins. which: 'K_iw' (default for _tau if present), 'K_tau',
    'K' (_eq), 'obs' (_scal). Returns (bins, info) with info holding omega/tau/k
    and the attrs."""
    import h5py
    with h5py.File(bins_file, 'r') as f:
        g = f[name]
        if which is None:
            which = next(w for w in ('K_iw', 'K_tau', 'K', 'obs') if w in g)
        J = g[which][()]
        info = dict(g.attrs)
        info['axes'] = g[which].attrs['axes']
        info['which'] = which
        for key in ('omega', 'tau', 'k', 'r'):
            if key in g:
                info[key] = g[key][()]
    return J, info


# --------------------------------------------------------------------------- #
#  derived quantities
# --------------------------------------------------------------------------- #


def _to_matrix_last(X):
    """(a, b, w, k) -> (w, k, a, b)"""
    return np.moveaxis(np.moveaxis(X, 0, -1), 0, -1)


def _from_matrix_last(X):
    """(w, k, a, b) -> (a, b, w, k)"""
    return np.moveaxis(np.moveaxis(X, -1, 0), -1, 0)


def sigma_of_G(G, omega, Hk, mu=0.0):
    """Sigma(k, i w) = (i w + mu - H0(k)) - G(k, i w)^{-1} for one bin.
    G: (a, b, N_w, N_k), Hk: (N_k, a, b). Returns (a, b, N_w, N_k)."""
    Gm = _to_matrix_last(G)
    n = Gm.shape[-1]
    G0inv = (1j * omega + mu)[:, None, None, None] * np.eye(n) - Hk[None]
    return _from_matrix_last(G0inv - np.linalg.inv(Gm))


def sigma_from_bins(JG, omega, Hk, mu=0.0):
    """Jackknifed self-energy from K_iw bins of an orbital Green function.
    Returns (mean, err, bins), each (a, b, N_w, N_k) [+ N_bins first for bins]."""
    return jack_apply(sigma_of_G, JG, omega=omega, Hk=Hk, mu=mu)


def sigma_F_of(S, G):
    """Equation-of-motion self-energy Sigma(k, i w) = S(k, i w) . G(k, i w)^{-1} for one bin,
    S = SigmaG (= -F), G = Green, both (a, b, N_w, N_k) in ALF order, transformed with the
    same stat/prefactor. (In py_alf's raw transposed order it would be G^{-1} . S.)"""
    Sm, Gm = _to_matrix_last(S), _to_matrix_last(G)
    return _from_matrix_last(Sm @ np.linalg.inv(Gm))


def sigma_F_from_bins(JS, JG):
    """Jackknifed F-estimator self-energy from K_iw bins of SigmaG_tau and Green_tau (same run).
    Returns (mean, err, bins)."""
    return jack_apply(sigma_F_of, JS, JG)


# --------------------------------------------------------------------------- #
#  run-level driver
# --------------------------------------------------------------------------- #


def analyse(directory, obs_levels, out_pkl=None, bins_file=None, verbose=True):
    """Analyse the observables in obs_levels = {name: level or spec dict} for one run.
    Returns a flat dict; writes a one-row DataFrame pickle to out_pkl if given."""
    directory = os.path.abspath(directory)
    res = {'directory': directory}
    try:
        res.update(read_params(directory))
    except (OSError, KeyError) as exc:
        warnings.warn(f'could not read parameters from data.h5: {exc}')
    available = list_observables(directory)
    for name, spec in obs_levels.items():
        if name not in available:
            warnings.warn(f'{name} not in {directory}/data.h5 (have: {available}); skipped')
            continue
        if verbose:
            print(f'  {os.path.basename(directory)}: {name} level {parse_spec(name, spec)["level"]}', flush=True)
        res.update(analyse_obs(directory, name, spec, bins_file=bins_file))
    if out_pkl is not None:
        import pandas as pd
        os.makedirs(os.path.dirname(os.path.abspath(out_pkl)), exist_ok=True)
        pd.DataFrame([res], index=[directory]).to_pickle(out_pkl)
    return res


# --------------------------------------------------------------------------- #
#  self-test on synthetic ALF-format data
# --------------------------------------------------------------------------- #


def _write_fake_run(directory, rng, L=4, beta=10.0, dtau=0.1, Nbins=40, noise=2e-3):
    """Write a data.h5 + parameters in ALF layout: 3-orbital tight-binding Green_tau,
    a 2-orbital bosonic F_tau, Den_eq and Ener_scal, with fluctuating sign."""
    import h5py
    from py_alf import Lattice
    os.makedirs(directory, exist_ok=True)
    with open(os.path.join(directory, 'parameters'), 'w') as f:
        f.write('&VAR_errors\nn_skip = 2\nn_rebin = 2\n/\n')
    a1 = np.array([1.0, 0.0]); a2 = np.array([0.5, np.sqrt(3) / 2])
    latt = Lattice(L * a1, L * a2, a1, a2)
    Nk = latt.N
    N_tau = int(round(beta / dtau)) + 1
    tau = np.arange(N_tau) * dtau
    D = np.diag([0.3, -0.2, 0.1])                                # static "self-energy" for the Sigma test
    orbs = np.array([[0, 0], [0.5, 0], [0.25, np.sqrt(3) / 4]])

    def H0(k):
        c1 = np.exp(1j * k @ a1); c2 = np.exp(1j * k @ a2)
        h = np.array([[0.2, 1 + c1.conj(), 0.4],
                      [0, -0.1, 0.7 * (1 + c2)],
                      [0, 0, 0.0]], dtype=complex)
        h = np.triu(h, 1); h = h + h.conj().T + np.diag([0.2, -0.1, 0.0])
        return h
    Hk0 = np.array([H0(k) for k in latt.k])
    Hk = Hk0 + D
    G = np.empty((3, 3, N_tau, Nk), dtype=complex)                # <c_a(tau) c_b^dag>
    for n in range(Nk):
        e, U = np.linalg.eigh(Hk[n])
        w = np.exp(-np.outer(tau, e)) / (1 + np.exp(-beta * e))  # e^{-e tau}(1-f)
        G[:, :, :, n] = np.einsum('ai,ti,bi->abt', U, w, U.conj())
    w0 = 0.5 + 0.3 * np.abs(np.cos(latt.k[:, 0] / 2))[None, :] * np.array([[1.0], [2.0]])  # (2, Nk)
    chi = np.zeros((2, 2, N_tau, Nk), dtype=complex)
    for a in range(2):
        chi[a, a] = (np.exp(-w0[a] * tau[:, None]) + np.exp(-w0[a] * (beta - tau[:, None]))) / (1 - np.exp(-beta * w0[a]))
    den = np.random.default_rng(1).normal(size=(2, 2, 1, Nk)) + 0j

    sign = rng.uniform(0.7, 1.0, Nbins)

    def bins(x):
        z = x[None] + noise * (rng.normal(size=(Nbins,) + x.shape) + 1j * rng.normal(size=(Nbins,) + x.shape))
        return z * sign.reshape((-1,) + (1,) * x.ndim)

    def latt_group(f, name, obs, norb, nt):
        g = f.create_group(name)
        g.attrs['dtau'] = dtau
        g.attrs['Channel'] = 'P' if 'green' in name.lower() else 'PH'
        b = bins(np.swapaxes(obs, 0, 1))                  # ALF/py_alf raw layout: [no_J, no_I]
        g.create_dataset('obser', data=np.stack([b.real, b.imag], axis=-1))
        g.create_dataset('back', data=np.zeros((Nbins, norb, 2)))
        g.create_dataset('sign', data=sign)
        lg = g.create_group('lattice')
        for kk, v in {'L1': L * a1, 'L2': L * a2, 'a1': a1, 'a2': a2}.items():
            lg.attrs[kk] = v
        lg.attrs['N_coord'] = 3; lg.attrs['Norb'] = norb
        for i in range(norb):
            lg.attrs[f'Orbital{i+1}'] = orbs[i]

    with h5py.File(os.path.join(directory, 'data.h5'), 'w') as f:
        latt_group(f, 'Green_tau', G, 3, N_tau)
        latt_group(f, 'SigmaG_tau', np.einsum('ac,cbtk->abtk', D, G), 3, N_tau)   # static Sigma = D
        latt_group(f, 'F_tau', chi, 2, N_tau)
        latt_group(f, 'Den_eq', den, 2, 1)
        g = f.create_group('Ener_scal')
        e = bins(np.array([-1.234 + 0j, 0.5 + 0j]))
        g.create_dataset('obser', data=np.stack([e.real, e.imag], axis=-1))
        g.create_dataset('sign', data=sign)
        p = f.create_group('parameters')
        p.create_group('var_ham').attrs['ham_u'] = 1.4
        p.create_group('var_lattice').attrs['l1'] = L
        p.create_group('var_qmc').attrs['beta'] = beta
    return dict(latt=latt, Hk0=Hk0, Hk=Hk, D=D, G=G, chi=chi, w0=w0, den=den, beta=beta,
                dtau=dtau, N_tau=N_tau)


def selftest(tmpdir=None):
    import tempfile
    rng = np.random.default_rng(0)
    tmpdir = tmpdir or tempfile.mkdtemp(prefix='alf_obs_selftest_')
    ok = True

    def check(label, cond, detail=''):
        nonlocal ok
        ok &= bool(cond)
        print(f'  [{"PASS" if cond else "FAIL"}] {label} {detail}')

    # 1. transform accuracy on noise-free data
    beta, dtau = 10.0, 0.1
    N_tau = 101
    tau = np.arange(N_tau) * dtau
    om = matsubara(beta, 16, 'fermion')
    err_f = 0.0
    for e in (-2.0, -0.3, 0.0, 0.7, 3.0):
        g = np.exp(-e * tau) / (1 + np.exp(-beta * e))
        gw = tau_to_matsubara(g, dtau, om, prefactor=-1.0)
        err_f = max(err_f, np.abs(gw - 1 / (1j * om - e)).max())
    check('fermion spline transform vs 1/(iw-e)', err_f < 2e-5, f'max|dG| = {err_f:.1e}')
    nu = matsubara(beta, 16, 'boson')
    w0 = 0.8
    chi = (np.exp(-w0 * tau) + np.exp(-w0 * (beta - tau))) / (1 - np.exp(-beta * w0))
    err_b = np.abs(tau_to_matsubara(chi, dtau, nu) - 2 * w0 / (nu ** 2 + w0 ** 2)).max()
    check('boson spline transform vs 2w0/(nu^2+w0^2)', err_b < 2e-5, f'max|dchi| = {err_b:.1e}')

    # 2. full pipeline on a fake ALF run
    run = os.path.join(tmpdir, 'fake_run')
    ex = _write_fake_run(run, rng)
    obs = {'Green_tau': 'full', 'SigmaG_tau': 'full', 'F_tau': {'level': 3, 'r_space': True},
           'Den_eq': 2, 'Ener_scal': 1}
    res = analyse(run, obs, out_pkl=os.path.join(tmpdir, 'analysed_data', 'fake_run.pkl'))
    om = res['Green_tau_omega']
    Gw_exact = np.empty((3, 3, len(om), ex['latt'].N), dtype=complex)
    for n in range(ex['latt'].N):
        for iw, w in enumerate(om):
            Gw_exact[:, :, iw, n] = np.linalg.inv(1j * w * np.eye(3) - ex['Hk'][n])
    pull = np.abs((res['Green_tau_W'] - Gw_exact).real) / res['Green_tau_W_err'].real
    check('Green_tau level 3 matches (iw-H)^-1 within errors',
          np.mean(pull < 3) > 0.97 and np.median(pull) < 1.2,
          f'(frac |pull|<3 = {np.mean(pull < 3):.3f}, median pull {np.median(pull):.2f}, '
          f'max|dG| = {np.abs(res["Green_tau_W"] - Gw_exact).max():.1e})')
    trK = np.trace(ex['G'], axis1=0, axis2=1)
    check('level 1 trace (k,tau)', np.abs(res['Green_tau_K_tr'] - trK).max() < 5 * np.abs(res['Green_tau_K_tr_err']).max())
    check('level 2 orbital (k,tau)', np.abs(res['Green_tau_K'] - ex['G']).max() < 6 * np.abs(res['Green_tau_K_err']).max())
    check('sign handled (sign mean < 1)', res['Green_tau_sign'] < 0.95, f'<sign> = {res["Green_tau_sign"]:.3f}')
    check('Nbins after skip 2, rebin 2', res['Green_tau_Nbins'] == 19, f'({res["Green_tau_Nbins"]})')

    # bins and Sigma
    JG, info = load_bins(res['Green_tau_bins_file'], 'Green_tau')
    check('level 4 bins shape', JG.shape == (19,) + res['Green_tau_W'].shape, str(JG.shape))
    m, e = jack_mean_err(JG)
    check('bins reproduce stored mean/err', np.allclose(m, res['Green_tau_W']) and np.allclose(e, res['Green_tau_W_err']))
    S, Serr, _ = sigma_from_bins(JG, info['omega'], ex['Hk0'])
    Dfull = ex['D'][:, :, None, None]
    dS = np.abs(S - Dfull)[:, :, :6]                              # low frequencies
    check('jackknifed Sigma = static shift D at low w', np.all(dS < 5 * np.abs(Serr[:, :, :6]) + 1e-3),
          f'max|Sigma-D| = {dS.max():.1e}, typical err {np.median(np.abs(Serr[:, :, :6])):.1e}')

    check('fake h(k) is not symmetric (transpose test is sensitive)',
          np.abs(ex['Hk0'] - np.swapaxes(ex['Hk0'], 1, 2)).max() > 0.1)
    ps = parse_spec('SigmaG_tau', 3)
    check("'SigmaG_tau' defaults to fermion, prefactor -1", ps['stat'] == 'fermion' and ps['prefactor'] == -1.0)
    JS, _ = load_bins(res['SigmaG_tau_bins_file'], 'SigmaG_tau')
    SF, SFerr, _ = sigma_F_from_bins(JS, JG)
    dSF = np.abs(SF - Dfull)
    check('F route: SigmaG.Green^-1 = static D at all w', np.all(dSF < 5 * np.abs(SFerr) + 1e-3),
          f'max|Sigma_F-D| = {dSF.max():.1e}')
    res_raw = analyse_obs(run, 'Green_tau', {'level': 2, 'alf_order': False})
    check('alf_order=False gives the transpose', np.allclose(res_raw['Green_tau_K'],
          np.swapaxes(res['Green_tau_K'], 0, 1)))

    # bosonic custom observable with r space
    nu = res['F_tau_omega']
    chi_ex = np.zeros((2, 2, len(nu), ex['latt'].N))
    for a in range(2):
        chi_ex[a, a] = 2 * ex['w0'][a][None, :] / (nu[:, None] ** 2 + ex['w0'][a][None, :] ** 2)
    pull = np.abs((res['F_tau_W'] - chi_ex).real) / res['F_tau_W_err'].real
    check('F_tau (boson, custom) level 3 matches 2w0/(nu^2+w0^2)', np.mean(pull < 3) > 0.97,
          f'(frac |pull|<3 = {np.mean(pull < 3):.3f}, nu_0 = {nu[0]:.2f})')
    from py_alf import Lattice  # noqa: F401
    R_ref = ex['latt'].fourier_K_to_R(res['F_tau_K'])
    check('r-space matches py_alf fourier_K_to_R', np.allclose(R_ref, res['F_tau_R']))
    check('F_tau not stored as bins (level 3)', 'F_tau_bins_file' not in res)

    check('Den_eq level 2 shape (N_orb,N_orb,N_k)', res['Den_eq_K'].shape == (2, 2, ex['latt'].N))
    check('Den_eq value', np.abs(res['Den_eq_K'] - ex['den'][:, :, 0]).max() < 6 * np.abs(res['Den_eq_K_err']).max())
    check('Ener_scal level 1', np.abs(res['Ener_scal'][0] - (-1.234)) < 5 * abs(res['Ener_scal_err'][0]),
          f'{res["Ener_scal"][0].real:.4f} +- {res["Ener_scal_err"][0].real:.4f}')
    check('Ener_scal has no orbital keys', 'Ener_scal_K' not in res)
    check('parameters carried over', res.get('ham_u') == 1.4 and res.get('l1') == 4)
    import pandas as pd
    df = pd.read_pickle(os.path.join(tmpdir, 'analysed_data', 'fake_run.pkl'))
    check('pickle row readable', df.iloc[0]['Green_tau_W'].shape == res['Green_tau_W'].shape)
    print(f'self-test {"PASSED" if ok else "FAILED"}  (files in {tmpdir})')
    return ok


# --------------------------------------------------------------------------- #


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('runs', nargs='*', help='ALF run directories (containing data.h5 and parameters)')
    p.add_argument('--obs', action='append', default=[],
                   help='NAME=LEVEL, LEVEL in 1-4 or mean/orb/freq/full (repeatable)')
    p.add_argument('--n-omega', type=int, default=None, help='Matsubara points for all _tau observables')
    p.add_argument('--r-space', action='store_true', help='also store real-space O_ab(R) at level >= 2')
    p.add_argument('--out-dir', default=None,
                   help='write OUT_DIR/<run>.pkl (default: <run>/res/analysis.pkl)')
    p.add_argument('--list', action='store_true', help='list observables in each run and exit')
    p.add_argument('--selftest', action='store_true')
    a = p.parse_args(argv)
    if a.selftest:
        return 0 if selftest() else 1
    if not a.runs:
        p.error('give at least one run directory (or --selftest)')
    if a.list:
        for r in a.runs:
            print(r, list_observables(r))
        return 0
    obs = {}
    for o in a.obs:
        name, _, lev = o.partition('=')
        spec = {'level': lev or 1, 'r_space': a.r_space}
        if a.n_omega is not None:
            spec['n_omega'] = a.n_omega
        obs[name] = spec
    if not obs:
        p.error('give at least one --obs NAME=LEVEL')
    for r in a.runs:
        r = r.rstrip('/')
        out = (os.path.join(a.out_dir, os.path.basename(r) + '.pkl') if a.out_dir
               else os.path.join(r, 'res', 'analysis.pkl'))
        analyse(r, obs, out_pkl=out)
        print(f'  -> {out}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
