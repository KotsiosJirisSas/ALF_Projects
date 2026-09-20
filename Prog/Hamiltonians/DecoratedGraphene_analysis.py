#!/usr/bin/env python3
r"""
Decorated graphene: read a production run's data.h5 and extract the physics.

Usage:
    python3 DecoratedGraphene_analysis.py RUNDIR [RUNDIR ...]

Each RUNDIR holds `parameters` (the ALF namelist, read for U, V, Beta, L1) and
`data.h5`. One directory gives every check at that parameter point; several also
give the V scan and a bootstrap fit of the D_B = D_X crossing.

STORAGE CONVENTION -- the one thing that is easy to get wrong here.
Print_bin_Latt (observables_mod.F90:449-455, 554) applies Fourier_R_to_K BEFORE
writing, so `*/obser` is stored in MOMENTUM space: the length-N_cell axis is the
k index in Latt%listk order, NOT a real-space displacement. The transform is
X_k = sum_r exp(-i k r) X_r with no prefactor, so the on-site value comes back as
(1/N_cell) sum_k X_k. Both facts are verified at runtime in section 1 against
the operator identity <S.S>_aa = (3/4)(<n_a> - 2 D_a); the real-space route is
wrong by a few percent and would pass a careless eye.

Latt%listk is not written to the file, so it is reconstructed here from the
lattice attributes by replaying Make_lattice's Wigner-Seitz selection in the
same lexicographic order (lattices_v3_mod.F90:246-271). load_run() asserts the
reconstruction yields exactly N_cell momenta with exactly one at k = 0.

Verified factors (section 1 rechecks them every run):
    SpinZ/obser * 3/2  -> <S_a . S_b>          (full rotationally invariant)
    Den/back    * 2    -> <n_a>
    Den/obser   * 2    -> <n_a n_b>            (unsubtracted; see section 5)

What each section is for:

  1  Sanity + normalisation. sign == 1, Part == 3 L1^2, and the sum rule, which
     doubles as an equilibration diagnostic.
  2  D_a: since <n_a> == 1 exactly, the local moment and the double occupancy
     are the SAME measurement, so this is all of "Mottness, if and where".
  3  Magnetic order. BOTH order parameters live at k = 0 and are separated only
     by an orbital sign vector, because the sublattices A | {B,X} sit inside one
     unit cell rather than being related by a Bravais translation:
         m_F^2 uniform    (+1,+1,+1)      m_S^2 staggered  (-1,+1,+1)
     Tracing S(k) over orbitals gives m_F^2 and is blind to m_S^2, and there is
     no finite-Q peak to hunt for. Lieb fixes m_F^2 = 1/4 + 1/(2 N_cell) exactly
     at T = 0 for every U, V > 0: a calibration, not a measurement.
  4  The sublattice sign rule, displacement by displacement, after an inverse
     transform back to real space.
  5  Charge sector: compressibility and the PH-odd order parameters, testing the
     disproportionation / phase-separation instability familiar from the Lieb
     lattice (same 1:2 sublattice imbalance, same flat band).

Companion files: README_DecoratedGraphene.md (layout and reasoning),
DecoratedGraphene_meanfield.py (the baselines these numbers are compared to).
"""

import sys
import os
import re
import numpy as np

try:
    import h5py
except ImportError:
    sys.exit("This script needs h5py:  pip install --user h5py")

ORB = ("A", "B", "X")
S_FERRO = np.array([+1.0, +1.0, +1.0])       # uniform      -> m_F
S_STAGG = np.array([-1.0, +1.0, +1.0])       # A vs {B,X}   -> m_S
S_BX = np.array([0.0, +1.0, -1.0])           # B <-> X charge transfer
S_ABX = np.array([+2.0, -1.0, -1.0])         # A <-> {B,X} charge transfer

SPIN_FACTOR = 1.5
DEN_BACK_FACTOR = 2.0
DEN_OBS_FACTOR = 2.0

# Same-sublattice mask over (A, B, X): A alone vs {B, X}.
SAME_SUBLATTICE = np.array([[True, False, False],
                            [False, True, True],
                            [False, True, True]])


# ------------------------------------------------------------------
# Lattice reconstruction
# ------------------------------------------------------------------
def reconstruct_k(a1, a2, L1p, L2p, N_cell, eps=1e-8, reach=None):
    """Replay Make_lattice's k-point construction. Returns (kvecs, index_of_k0).

    BZ_i is the reciprocal basis of the unit cell (a_i . BZ_j = 2 pi delta_ij),
    b_i that of the supercell (L_i . b_j = 2 pi delta_ij). Candidates m*b1+n*b2
    are enumerated lexicographically and kept if they lie in the Wigner-Seitz
    cell of the BZ; the surviving order is what the stored axis uses, and it is
    independent of the loop bound as long as that bound is generous.
    """
    BZ = 2 * np.pi * np.linalg.inv(np.array([a1, a2])).T
    b = 2 * np.pi * np.linalg.inv(np.array([L1p, L2p])).T
    BZ1, BZ2 = BZ
    b1, b2 = b
    walls = (BZ2, BZ1, BZ2 - BZ1, BZ2 + BZ1)
    if reach is None:
        reach = 2 * int(np.ceil(np.sqrt(N_cell))) + 4
    kvecs = []
    for m in range(-reach, reach + 1):
        for n in range(-reach, reach + 1):
            k = m * b1 + n * b2
            if all(-np.dot(v, v) / 2 + eps <= np.dot(k, v) <= np.dot(v, v) / 2 + eps
                   for v in walls):
                kvecs.append(k)
    kvecs = np.array(kvecs)
    if len(kvecs) != N_cell:
        raise RuntimeError(
            f"k-point reconstruction produced {len(kvecs)} momenta, expected "
            f"{N_cell}. Refusing to guess -- every k-resolved number below "
            f"would be meaningless.")
    zero = np.where(np.abs(kvecs).max(axis=1) < 1e-9)[0]
    if len(zero) != 1:
        raise RuntimeError(f"found {len(zero)} momenta at k = 0, expected 1")
    return kvecs, int(zero[0])


def to_real_space(Xk, kvecs, a1, a2, L1):
    """Inverse transform X_r = (1/N) sum_k exp(+i k r) X_k.

    The cluster is a simple L1 x L1 (L1_p = L1 a1, L2_p = L1 a2), so a complete
    set of displacements is r = i1 a1 + i2 a2 with i1, i2 in [0, L1). Which
    representative of each class is used does not matter: exp(i k r) is periodic
    under r -> r + supercell vector for exactly the momenta in the mesh.

    Xk has the k axis last; the result carries (i1, i2) as its last two axes.
    """
    N = kvecs.shape[0]
    rs = np.array([[i1 * a1 + i2 * a2 for i2 in range(L1)] for i1 in range(L1)])
    phase = np.exp(1j * np.tensordot(rs, kvecs, axes=([2], [1])))   # (L1,L1,N)
    return np.tensordot(Xk, phase, axes=([-1], [2])) / N


# ------------------------------------------------------------------
# I/O
# ------------------------------------------------------------------
def read_namelist(path):
    want = {"ham_u": "U", "ham_vhyb": "V", "ham_t": "t", "beta": "Beta",
            "dtau": "Dtau", "l1": "L1", "n_skip": "n_skip"}
    out = {}
    with open(path) as fh:
        for line in fh:
            line = line.split("!")[0]
            m = re.match(r"\s*([A-Za-z_0-9]+)\s*=\s*([-+0-9.dDeE]+)\s*$", line.rstrip())
            if m and m.group(1).lower() in want:
                key = want[m.group(1).lower()]
                val = float(m.group(2).lower().replace("d", "e"))
                out[key] = int(val) if key in ("L1", "n_skip") else val
    for k in ("U", "V", "Beta", "L1"):
        if k not in out:
            raise KeyError(f"{path}: could not find {k}")
    return out


def _cbins(h5, name, n_skip):
    a = np.asarray(h5[name])
    return (a[..., 0] + 1j * a[..., 1])[n_skip:]


def load_run(rundir):
    p = read_namelist(os.path.join(rundir, "parameters"))
    n_skip = p.get("n_skip", 1)
    r = dict(p, dir=rundir, N_cell=p["L1"] ** 2, Ndim=3 * p["L1"] ** 2)
    with h5py.File(os.path.join(rundir, "data.h5"), "r") as h5:
        at = h5["lattice"].attrs
        a1, a2 = np.array(at["a1"], float), np.array(at["a2"], float)
        L1p, L2p = np.array(at["L1"], float), np.array(at["L2"], float)
        r["a1"], r["a2"] = a1, a2
        r["kvecs"], r["k0"] = reconstruct_k(a1, a2, L1p, L2p, r["N_cell"])
        r["sign"] = np.asarray(h5["Docc_orb_scal/sign"])[n_skip:]     # real, (nbin,)
        r["D"] = _cbins(h5, "Docc_orb_scal/obser", n_skip).real       # (nbin, 3)
        r["Part"] = _cbins(h5, "Part_scal/obser", n_skip).real[:, 0]
        r["n_orb"] = DEN_BACK_FACTOR * _cbins(h5, "Den_eq/back", n_skip).real
        # (nbin, norb, norb, ntau, N_cell) -> drop the single tau slice
        r["spin"] = SPIN_FACTOR * _cbins(h5, "SpinZ_eq/obser", n_skip)[:, :, :, 0, :]
        r["den"] = DEN_OBS_FACTOR * _cbins(h5, "Den_eq/obser", n_skip)[:, :, :, 0, :]
    r["nbin"] = r["D"].shape[0]
    if r["nbin"] < 2:
        raise RuntimeError(f"{rundir}: only {r['nbin']} bins after n_skip={n_skip}")
    return r


# ------------------------------------------------------------------
# Statistics
# ------------------------------------------------------------------
def jack(bins, fn):
    """Jackknife (mean, error) of fn applied to the bin average.

    Correct for derived quantities (ratios, differences of sums, anything
    nonlinear), which a per-bin standard error would get wrong.
    """
    bins = np.asarray(bins)
    n = bins.shape[0]
    val = fn(bins.mean(axis=0))
    tot = bins.sum(axis=0)
    l1 = np.array([fn((tot - bins[i]) / (n - 1)) for i in range(n)])
    return val, float(np.sqrt((n - 1) / n * ((l1 - l1.mean()) ** 2).sum()))


def onsite(corr_bins):
    """On-site (r = 0) value from k-space bins: (1/N) sum_k."""
    return corr_bins.mean(axis=-1)


# ------------------------------------------------------------------
# Sections
# ------------------------------------------------------------------
def section_sanity(r):
    print("\n1. SANITY AND NORMALISATION")
    s, _ = jack(r["sign"], lambda x: x)
    print(f"   <sign> = {s:.12f}" + ("" if abs(s - 1) < 1e-10 else "   <-- NOT sign free!"))

    part, perr = jack(r["Part"], lambda x: x)
    print(f"   <Part> = {part:.6f} +/- {perr:.6f}   (expect {r['Ndim']})")

    print("   <n_a>  = " + "  ".join(
        f"{ORB[a]}: {r['n_orb'][:, a].mean():.6f}" for a in range(3)))
    print("            pinned to 1 by site-resolved PH symmetry. A NULL check:")
    print("            it cannot detect spontaneous PH breaking, which lives in")
    print("            the correlator (section 5), not the background.")

    print("\n   sum rule  <S.S>_aa = (3/4)(<n_a> - 2 D_a)   [also checks that the")
    print("   correlator is read as k-space, and the 3/2 and 2 factors]:")
    worst = 0.0
    for a in range(3):
        lhs = jack(onsite(r["spin"][:, a, a, :]).real, lambda x: x)
        rhs = jack(np.stack([r["n_orb"][:, a], r["D"][:, a]], axis=1),
                   lambda x: 0.75 * (x[0] - 2 * x[1]))
        dev = abs(lhs[0] - rhs[0])
        worst = max(worst, dev)
        tol = max(3 * np.hypot(lhs[1], rhs[1]), 1e-9)
        mark = "ok" if dev < tol else "<-- equilibration? raise n_skip"
        print(f"     {ORB[a]}: {lhs[0]:+.8f} +/- {lhs[1]:.2e}   vs "
              f"{rhs[0]:+.8f} +/- {rhs[1]:.2e}   {mark}")
    if worst > 1e-3:
        print(f"   !! worst deviation {worst:.2e}. If it does NOT shrink bin over")
        print("      bin, suspect the stored-axis convention, not equilibration.")


def section_docc(r):
    print("\n2. DOUBLE OCCUPANCY   (0.25 uncorrelated, 0 full local moment)")
    for a in range(3):
        m, e = jack(r["D"][:, a], lambda x: x)
        print(f"   D_{ORB[a]} = {m:.6f} +/- {e:.6f}")
    dm, de = jack(r["D"], lambda x: x[1] - x[2])
    who = "B" if dm < 0 else "X"
    print(f"   D_B - D_X = {dm:+.6f} +/- {de:.6f}   ({who} is the more localised)")
    sm, se = jack(r["D"], lambda x: x[1] + x[2])
    print(f"   D_B + D_X = {sm:.6f} +/- {se:.6f}")
    print("     Near-constant in V by construction: the flat band's weight on B")
    print("     plus X sums to 1 at every k, so it contributes exactly one")
    print("     localised moment per cell at every V. Only the dispersive part")
    print("     drifts, and it lifts D_A by the same mechanism.")


def section_spin(r):
    print("\n3. MAGNETIC ORDER   (both order parameters sit at k = 0)")
    Sk0 = r["spin"][:, :, :, r["k0"]].real                # (nbin, 3, 3)
    N = r["N_cell"]
    op = lambda sv: (lambda M: float(sv @ M @ sv) / N)

    mF, eF = jack(Sk0, op(S_FERRO))
    mS, eS = jack(Sk0, op(S_STAGG))
    lieb = 0.25 + 1.0 / (2 * N)
    print(f"   m_F^2 (uniform   +++) = {mF:+.6f} +/- {eF:.6f}")
    print(f"     Lieb target {lieb:.6f} = 1/4 + 1/(2 N_cell), EXACT at T = 0 for")
    print(f"     any U, V > 0.   ratio = {mF / lieb:.4f}")
    print("     A ratio below 1 at accessible Beta is expected, not a failure:")
    print("     a ferrimagnet's soft mode is the quadratic ferromagnetic magnon,")
    print("     so the finite-size spin gap closes as L^-2 and the ground state")
    print("     needs Beta ~ L^2 -- NOT the Beta ~ L ladder of an antiferromagnet.")
    print(f"   m_S^2 (staggered -++) = {mS:+.6f} +/- {eS:.6f}")

    dm, de = jack(Sk0, lambda M: op(S_STAGG)(M) - op(S_FERRO)(M))
    id_, ie = jack(Sk0, lambda M: -4.0 * (M[0, 1] + M[0, 2]) / N)
    print(f"   m_S^2 - m_F^2         = {dm:+.6f} +/- {de:.6f}")
    print(f"     identity -4(S_AB+S_AX)/N_cell = {id_:+.6f} +/- {ie:.6f}")
    print("     Equal by construction (the sign vectors differ only on inter-")
    print("     sublattice pairs), so this checks arithmetic; positivity IS the")
    print("     statement m(Q) > m(0). In the broken-symmetry picture")
    print("     m_S - m_F = 2|m_A|: the excess of staggered over uniform order is")
    print("     twice the A moment, the part NOT fixed by Lieb's counting.")

    print("\n   S_ab(k=0):   expect + within a sublattice, - between")
    print("        " + "".join(f"{o:>13}" for o in ORB))
    for a in range(3):
        cells = []
        for b in range(3):
            m, e = jack(Sk0, lambda M, a=a, b=b: M[a, b])
            cells.append(f"{m:+9.5f}({e * 1e5:3.0f})")
        print(f"     {ORB[a]} " + "".join(f"{c:>14}" for c in cells))


def section_signrule(r):
    print("\n4. SUBLATTICE SIGN RULE, displacement by displacement")
    print("   Two non-obvious memberships: B-X is WITHIN a sublattice (positive),")
    print("   and A-X is BETWEEN sublattices (negative) even though X sits on the")
    print("   same physical site as A.")
    L1 = r["L1"]
    Sr = to_real_space(r["spin"].real.astype(complex), r["kvecs"],
                       r["a1"], r["a2"], L1).real          # (nbin,3,3,L1,L1)
    mean = Sr.mean(axis=0)
    err = Sr.std(axis=0) / np.sqrt(r["nbin"])
    bad, ntest = [], 0
    for a in range(3):
        for b in range(3):
            want = +1 if SAME_SUBLATTICE[a, b] else -1
            for i1 in range(L1):
                for i2 in range(L1):
                    if a == b and i1 == 0 and i2 == 0:
                        continue                            # trivially positive
                    ntest += 1
                    v, e = mean[a, b, i1, i2], err[a, b, i1, i2]
                    if want * v < 0 and abs(v) > 2 * e:
                        bad.append((a, b, i1, i2, v, e))
    if bad:
        print(f"   {len(bad)} of {ntest} violate it beyond 2 sigma:")
        for a, b, i1, i2, v, e in bad[:12]:
            print(f"     S_{ORB[a]}{ORB[b]}(r = {i1} a1 + {i2} a2) = "
                  f"{v:+.6f} +/- {e:.6f}")
        if len(bad) > 12:
            print(f"     ... and {len(bad) - 12} more")
        print("   Small violations at large |r| where the signal is below the")
        print("   noise are ordinary; a violation at short range is not.")
    else:
        print(f"   all {ntest} displacement-resolved elements satisfy it")
    print(f"   on-site A-X:  S_AX(r=0) = {mean[0, 2, 0, 0]:+.6f} "
          f"+/- {err[0, 2, 0, 0]:.6f}   (must be negative)")


def section_charge(r):
    print("\n5. CHARGE SECTOR   (compressibility, PH-odd order parameters)")
    N = r["N_cell"]
    n = r["n_orb"].mean(axis=0)

    print("   normalisation check, <n_a n_a> - 1  vs  2 D_a:")
    for a in range(3):
        lhs = jack(onsite(r["den"][:, a, a, :]).real, lambda x: x - 1.0)
        rhs = jack(r["D"][:, a], lambda x: 2.0 * x)
        ratio = lhs[0] / rhs[0] if abs(rhs[0]) > 1e-12 else float("nan")
        print(f"     {ORB[a]}: {lhs[0]:+.6f}  vs {rhs[0]:+.6f}   ratio {ratio:.4f}")
    print("     Ratios must be 1. Anything else means Den/obser carries a")
    print("     different factor than DEN_OBS_FACTOR and kappa below is wrong.")

    # ana_mod.F90:1128: the stored correlator is UNSUBTRACTED and the background
    # enters only at q = 0, as  sum_r <n_a(r) n_b(0)> - N_cell <n_a><n_b>.
    Ck0 = r["den"][:, :, :, r["k0"]].real
    conn = lambda M: M - N * np.outer(n, n)

    kap, kerr = jack(Ck0, lambda M: r["Beta"] * conn(M).sum() / 3.0)
    print(f"\n   compressibility kappa = {kap:+.6f} +/- {kerr:.6f}")
    print("     An incompressible insulator has kappa -> 0 as Beta grows.")
    print("     Growth with Beta or L1 is the phase-separation signal: the")
    print("     half-filled flat band disproportionating toward flat-band-empty")
    print("     and flat-band-full, as on the Lieb lattice. Mean field says this")
    print("     does not happen (the ferrimagnetism gaps the flat band first and")
    print("     removes the driving DOS), but mean field cannot see phase")
    print("     separation at all -- this measurement can.")

    for label, sv in (("B <-> X    (0,+1,-1)", S_BX),
                      ("A <-> B,X (+2,-1,-1)", S_ABX)):
        m, e = jack(Ck0, lambda M, sv=sv: float(sv @ conn(M) @ sv) / N)
        print(f"   PH-odd  {label} = {m:+.6f} +/- {e:.6f}")
    print("     These are structure factors, so they are NONZERO at finite size")
    print("     even with no order -- read the L1 dependence, not the value. Short-")
    print("     range charge correlations give a finite sum over r and hence a")
    print("     quantity falling like 1/N_cell; convergence to a nonzero constant")
    print("     instead is the disproportionation signal. Same normalisation, and")
    print("     the same reading, as m_F^2 and m_S^2 in section 3.")


# ------------------------------------------------------------------
# V scan
# ------------------------------------------------------------------
def v_scan(runs, nboot=4000, seed=0):
    runs = sorted(runs, key=lambda r: r["V"])
    print("\n\n" + "=" * 78)
    print("V SCAN   (errors in units of the last digit, in parentheses)")
    print("=" * 78)
    print("\n      V        D_A         D_B         D_X        D_B-D_X       m_S^2")
    for r in runs:
        c = []
        for a in range(3):
            m, e = jack(r["D"][:, a], lambda x: x)
            c.append(f"{m:.5f}({e * 1e5:3.0f})")
        dm, de = jack(r["D"], lambda x: x[1] - x[2])
        Sk0 = r["spin"][:, :, :, r["k0"]].real
        ms, mse = jack(Sk0, lambda M: float(S_STAGG @ M @ S_STAGG) / r["N_cell"])
        print(f"  {r['V']:5.2f}  {c[0]}  {c[1]}  {c[2]}  "
              f"{dm:+.5f}({de * 1e5:3.0f})  {ms:+.5f}({mse * 1e5:3.0f})")

    Vs = np.array([r["V"] for r in runs])
    diffs = [r["D"][:, 1] - r["D"][:, 2] for r in runs]
    rng = np.random.default_rng(seed)
    roots = []
    for _ in range(nboot):
        y = np.array([d[rng.integers(0, len(d), len(d))].mean() for d in diffs])
        s = np.where(np.diff(np.sign(y)))[0]
        if len(s) != 1:
            continue
        i = s[0]
        roots.append(Vs[i] - y[i] * (Vs[i + 1] - Vs[i]) / (y[i + 1] - y[i]))
    if len(roots) < 0.5 * nboot:
        print("\n  The grid does not bracket a single crossing in most resamples.")
        print("  Add V points around the sign change of D_B - D_X.")
        return
    roots = np.array(roots)
    print(f"\n  V* (D_B = D_X) = {roots.mean():.3f} +/- {roots.std():.3f}"
          f"   [{len(roots)}/{nboot} resamples bracketed]")
    print("  Non-interacting flat-band-weight prediction: V* = 1.422")
    print("  (1.436 on an L1 = 4 mesh, 1.422 for every L1 >= 6.)")
    print("  Agreement means the moment's location is set by quantum geometry and")
    print("  is NOT renormalised by U -- the sharpest form of the paper's claim.")
    print("  Unrestricted HF instead predicts a shift upward with U (1.422 ->")
    print("  1.448 at U=1.6 -> 1.542 at U=4); see DecoratedGraphene_meanfield.py.")


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    runs = []
    for d in argv[1:]:
        r = load_run(d)
        runs.append(r)
        print("\n" + "=" * 78)
        print(f"{r['dir']}   U = {r['U']}  V = {r['V']}  Beta = {r['Beta']}  "
              f"L1 = {r['L1']}   ({r['nbin']} bins after warmup)")
        print("=" * 78)
        if r["L1"] % 3:
            print("   !! L1 is not divisible by 3, so the k-mesh misses the Dirac")
            print("      points. Equal-time quantities are fine; the CHARGE GAP is")
            print("      badly overestimated at small V (x3.9 at V=0.5, U=1.6).")
            print("      Use L1 = 6 or 12.")
        section_sanity(r)
        section_docc(r)
        section_spin(r)
        section_signrule(r)
        section_charge(r)
    if len(runs) > 2:
        v_scan(runs)


if __name__ == "__main__":
    main(sys.argv)
