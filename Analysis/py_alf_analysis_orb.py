#!/usr/bin/env python3
"""Orbital-resolved wrapper around py_alf's default analysis.

NOT part of upstream ALF / pyALF (added on DecoratedGrapheneClaude).

py_alf.ana.ana_tau traces the time-displaced correlators over the orbitals
before the jackknife (``J_obs[n].trace(axis1=0, axis2=1)``), so ``<obs>K`` /
``<obs>R`` of every ``*_tau`` observable are Tr_orb only, although data.h5
holds the full (a, b) matrix.  This module

1. runs ``py_alf.analysis.analysis`` unchanged, so ``res.pkl`` and ``res/``
   contain everything the original produces, under the original keys;
2. repeats py_alf's time-displaced analysis WITHOUT the trace (same
   ReadObs -> skip / rebin / background / jackknife, same ``symmetry``) and
   adds, for each ``<obs>`` ending in ``_tau``:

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

Differences to the Fortran ``ana_hdf5_orb.out`` (inherited from the
originals, not introduced here): py_alf keeps all k and the full tau range
and does NOT average PH channels over tau <-> beta - tau; the Fortran does.

Checks:  ``trace(K_orb).real == <obs>K`` to rounding (asserted below).

Usage:
    python py_alf_analysis_orb.py RUN_DIR [RUN_DIR ...]
    # or
    from py_alf_analysis_orb import analysis_orb
    res = analysis_orb(run_dir, symmetry=None)
"""
import os
import pickle
import sys

import h5py
import numpy as np
from py_alf.analysis import analysis
from py_alf.ana import ReadObs, error, symmetrize
from py_alf.exceptions import TooFewBinsError


def ana_tau_orb(directory, obs_name, sym=None):
    """py_alf.ana.ana_tau without the orbital trace.

    Returns mean and error arrays (complex) in k and r space, shape
    (N_orb, N_orb, N_tau, N), ALF index order [a, b].
    """
    J_obs, _, J_sign, _, _, dtau, latt = ReadObs(directory, obs_name).all()
    if len(J_obs) < 2:
        raise TooFewBinsError()
    # J_obs: (bins, b, a, tau, k) as stored -> (bins, a, b, tau, k)
    J = np.array([J_obs[n] / J_sign[n] for n in range(len(J_sign))])
    J = J.transpose(0, 2, 1, 3, 4)
    if sym is not None:
        J = symmetrize(latt, sym, J)          # acts on the last (k) axis

    def mean_err(X):
        m_r, e_r, m_i, e_i = error(X, imag=True)
        return m_r + 1j*m_i, e_r + 1j*e_i

    m_K, e_K = mean_err(J)
    m_R, e_R = mean_err(latt.fourier_K_to_R(J))
    return m_K, e_K, m_R, e_R, dtau, latt


def write_res_tau_orb(directory, obs_name, m_k, e_k, m_r, e_r, dtau, latt):
    """Text output next to py_alf's res/<obs>/<k>/dat files."""
    N_orb, _, N_tau, _ = m_k.shape
    taus = np.linspace(0., (N_tau-1)*dtau, num=N_tau)
    fmt = ['%14.7f'] + 4*['%16.8f']
    hdr = 'tau  Re  err(Re)  Im  err(Im)'
    for n in range(latt.N):
        d = os.path.join(directory, 'res', obs_name,
                         '{:.2f}_{:.2f}'.format(*latt.k[n]))
        os.makedirs(d, exist_ok=True)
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


def analysis_orb(directory, symmetry=None, custom_obs=None, do_tau=True,
                 always=False):
    """py_alf.analysis.analysis + orbital-resolved time-displaced observables.

    Same arguments as py_alf.analysis.analysis. Returns the res.pkl dict.
    """
    analysis(directory, symmetry=symmetry, custom_obs=custom_obs,
             do_tau=do_tau, always=always)
    pkl = os.path.join(directory, 'res.pkl')
    with open(pkl, 'rb') as f:
        dic = pickle.load(f)
    if not do_tau:
        return dic

    with h5py.File(os.path.join(directory, 'data.h5'), 'r') as f:
        list_tau = [o for o in f if o.endswith('_tau')]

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
            dev = np.abs(np.trace(m_k, axis1=0, axis2=1).real - dic[obs_name+'K']).max()
            assert dev < 1e-10, f'{obs_name}: trace(K_orb) != {obs_name}K ({dev})'
        write_res_tau_orb(directory, obs_name, m_k, e_k, m_r, e_r, dtau, latt)
        dic[obs_name+'K_orb'] = m_k
        dic[obs_name+'K_orb_err'] = e_k
        dic[obs_name+'R_orb'] = m_r
        dic[obs_name+'R_orb_err'] = e_r

    with open(pkl, 'wb') as f:
        pickle.dump(dic, f)
    return dic


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    for d in sys.argv[1:]:
        analysis_orb(d)
