#!/usr/bin/env python3
"""Analyse every simulation under a list of master directories and collect the results.

For each master dir, py_alf.utils.find_sim_dirs(master) lists every folder holding a
data.h5; PARALLEL_PARAMS walkers Temp_N are mapped to their parent, so each simulation
(with all its walkers pooled) appears once. Each simulation
directories (each holding data.h5 or PARALLEL_PARAMS walkers Temp_*/data.h5).
Each simulation is analysed with py_alf_orb_analysis.analyse_sim (all observables,
walkers pooled, Sigma_F if Green_tau and SigmaG_tau exist), then written to disk
straight away and dropped from memory:

  OUT.h5          one group per simulation: arrays as datasets, scalars/strings as attrs,
                  attrs 'sim_dir' and 'master_dir'.  Complete results.
  OUT_summary.pkl pandas DataFrame, one row per simulation (index = sim_dir), with only
                  the scalar entries (parameters, _scal means/errors, signs, N_bins, ...).
                  Small; rewritten after every simulation.

Simulations already in OUT.h5 are skipped (rerun to resume; --redo to recompute).
Failures are reported at the end and stored in OUT_summary.pkl column 'error'.

  python analyse_masters.py MASTER [MASTER ...] -o analysed/THFIII_AB1
  python analyse_masters.py $(cat masters.txt) -o analysed/all

Reading back:
  import h5py, pandas as pd
  df = pd.read_pickle('analysed/THFIII_AB1_summary.pkl')
  with h5py.File('analysed/THFIII_AB1.h5', 'r') as f:
      g = f[df.loc[sim_dir, 'h5_group']]
      Sigma, Sigma_err = g['Sigma_F'][()], g['Sigma_F_err'][()]
"""
import argparse
import gc
import os
import re
import sys
import traceback

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from py_alf_orb_analysis import analyse_sim  # noqa: E402


def group_name(sim_dir):
    """HDF5-safe, readable, unique group name from the simulation path."""
    return re.sub(r'[^A-Za-z0-9_.=+-]+', '__', os.path.abspath(sim_dir).strip('/'))


def sim_dirs(master, find_sim_dirs):
    """Simulation dirs under master: data.h5 folders, Temp_N walkers mapped to their parent."""
    out, n_raw = [], 0
    for d in find_sim_dirs(master):
        n_raw += 1
        d = os.path.abspath(str(d).rstrip('/'))
        if re.fullmatch(r'Temp_\d+', os.path.basename(d)):
            d = os.path.dirname(d)
        if d not in out:
            out.append(d)
    print(f'{master}: {n_raw} data.h5 folders -> {len(out)} simulations', flush=True)
    return sorted(out)


def _is_scalar(v):
    return np.ndim(v) == 0 and not isinstance(v, (bytes, bytearray))


def write_sim(h5, gname, res, sim_dir, master):
    """Write one analyse_sim result dict to group gname (replaced if present)."""
    if gname in h5:
        del h5[gname]
    g = h5.create_group(gname)
    g.attrs['sim_dir'] = os.path.abspath(sim_dir)
    g.attrs['master_dir'] = os.path.abspath(master)
    for k, v in res.items():
        if v is None:
            continue
        try:
            if isinstance(v, str):
                g.attrs[k] = v
            elif _is_scalar(v):
                g.attrs[k] = np.asarray(v).item()
            else:
                a = np.asarray(v)
                if a.dtype == object or a.dtype.kind == 'U':
                    g.attrs[k] = str(v)
                else:
                    g.create_dataset(k, data=a, compression='gzip' if a.size > 1000 else None)
        except Exception as exc:                                   # never lose a sim over one field
            g.attrs[k] = f'<not stored: {type(exc).__name__}: {exc}>'


def scalar_row(res, gname, master):
    row = {'h5_group': gname, 'master_dir': os.path.abspath(master), 'error': ''}
    for k, v in res.items():
        if isinstance(v, str) or (v is not None and _is_scalar(v)):
            row[k] = np.asarray(v).item() if not isinstance(v, str) else v
        elif isinstance(v, np.ndarray) and v.shape == (1,):       # single-component _scal
            row[k] = v[0]
    return row


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('masters', nargs='+', help='master directories (searched with py_alf.utils.find_sim_dirs)')
    p.add_argument('-o', '--out', required=True, help='output stem: writes OUT.h5 and OUT_summary.pkl')
    p.add_argument('--redo', action='store_true', help='recompute simulations already in OUT.h5')
    p.add_argument('--utils-path', default=None,
                   help='optional: import a plain utils.py from this directory instead of py_alf.utils')
    a = p.parse_args(argv)

    import h5py
    import pandas as pd
    if a.utils_path:
        sys.path.insert(0, a.utils_path)
        import utils
    else:
        from py_alf import utils
    find_sim_dirs = utils.find_sim_dirs

    out_h5, out_pkl = a.out + '.h5', a.out + '_summary.pkl'
    os.makedirs(os.path.dirname(os.path.abspath(out_h5)), exist_ok=True)
    rows = pd.read_pickle(out_pkl).to_dict('index') if os.path.exists(out_pkl) else {}

    sims = []
    for m in a.masters:
        found = sim_dirs(m, find_sim_dirs)
        sims += [(m, s) for s in found]

    failed = {}
    for i, (master, sim) in enumerate(sims, 1):
        gname = group_name(sim)
        with h5py.File(out_h5, 'a') as f:
            done = gname in f
        if done and not a.redo:
            print(f'[{i}/{len(sims)}] skip (done) {sim}', flush=True)
            continue
        print(f'[{i}/{len(sims)}] {sim}', flush=True)
        try:
            res = analyse_sim(sim, verbose=False)
            with h5py.File(out_h5, 'a') as f:
                write_sim(f, gname, res, sim, master)
            rows[sim] = scalar_row(res, gname, master)
        except Exception as exc:
            failed[sim] = f'{type(exc).__name__}: {exc}'
            traceback.print_exc()
            rows[sim] = {'h5_group': '', 'master_dir': os.path.abspath(master), 'error': failed[sim]}
        finally:
            res = None
            gc.collect()
        pd.DataFrame.from_dict(rows, orient='index').to_pickle(out_pkl)   # small: rewrite each time

    print(f'\n{len(sims) - len(failed)}/{len(sims)} ok -> {out_h5}, {out_pkl}')
    for s, e in failed.items():
        print(f'  FAILED {s}: {e}')
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
