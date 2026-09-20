#!/usr/bin/env python3
r"""
Decorated graphene: band-geometry and Hartree-Fock baselines for the DQMC runs.

This is the cheap, deterministic reference that the QMC is measured against. It
answers four questions that each have a direct consequence for how the DQMC runs
must be set up:

  1. Where does the flat band's weight cross from X to B?      -> V* = 1.422
  2. Does the charge gap close anywhere on the V axis?         -> no
  3. How cold must a run be to see the ferrimagnetic state?    -> T_MF(U,V)
  4. Is the L1 x L1 k-mesh fine enough for the charge gap?     -> only if 3 | L1

Nothing here is a substitute for the QMC: Hartree-Fock ASSUMES the ordered state,
cannot produce a Mott gap without order, and systematically overestimates both
order and gaps in 2D. Its job is to say what the ordered scenario looks like if
it is realised, so the QMC has a quantitative target and so the run parameters
(L1, Beta) are not chosen blind.

Model (arXiv:2503.03700, "Hybridization control of flat bands"), basis (A,B,X):

    h(k) = [[      0,  xi(k),  V ],
            [ xi(k)*,      0,  0 ],
            [      V,      0,  0 ]]          xi(k) = t sum_delta exp(i k.delta)

plus a local Hubbard U of equal strength on A, B and X. Geometry (a1, a2, the
three A->B bond vectors delta) is identical to DecoratedGraphene_bands.py; see
Hamiltonian_DecoratedGraphene_smod.F90 for the ALF implementation and
README_DecoratedGraphene.md for how to read the resulting data.h5.

Run:  python3 DecoratedGraphene_meanfield.py
"""

import numpy as np
from numpy.linalg import eigh

# ------------------------------------------------------------------
# Lattice geometry -- identical to DecoratedGraphene_bands.py
# ------------------------------------------------------------------
a1 = np.array([0.0, 1.0])
a2 = np.array([np.sqrt(3) / 2, -0.5])

deltas = [(a1 - a2) / 3, (a1 + 2 * a2) / 3, -(2 * a1 + a2) / 3]
for d in deltas:
    assert abs(np.linalg.norm(d) - 1 / np.sqrt(3)) < 1e-12
assert np.allclose(sum(deltas), 0.0)


def xi_mesh(L1=None, N=36):
    """xi(k)/t on a k-mesh, flattened.

    L1 = None gives a dense offset mesh (a stand-in for the thermodynamic
    limit); L1 = integer gives EXACTLY the momenta of an ALF L1 x L1 run with
    periodic boundary conditions, k = (n1/L1) b1 + (n2/L1) b2.

    Only the phases phi_i = k.a_i enter, so b1, b2 are never needed explicitly.
    """
    fr = np.arange(L1) / L1 if L1 else (np.arange(N) + 0.5) / N
    P1, P2 = np.meshgrid(2 * np.pi * fr, 2 * np.pi * fr, indexing="ij")
    # k.delta expressed in phi1 = k.a1, phi2 = k.a2
    xi = (np.exp(1j * (P1 - P2) / 3)
          + np.exp(1j * (P1 + 2 * P2) / 3)
          + np.exp(-1j * (2 * P1 + P2) / 3))
    return xi.ravel()


# ------------------------------------------------------------------
# 1. Band geometry: the flat band's orbital weight
# ------------------------------------------------------------------
# h(k) has an exact zero mode at EVERY k and EVERY V:
#
#       v(k) = (0, V, -t xi(k)) / norm
#
# Two consequences used throughout the analysis:
#   * the flat band has IDENTICALLY ZERO weight on A, so A never hosts the
#     flat-band moment and its double occupancy is set by the dispersive bands;
#   * its weight splits between B and X as V^2 : t^2|xi|^2, so V tunes which
#     orbital owns the moment. The BZ-averaged crossing is V* below.
#
# The flat band is separated from the dispersive bands by min_k sqrt(t^2|xi|^2
# + V^2) = V (attained at the Dirac points, xi = 0), so it is isolated for every
# V > 0 and its Wannier CENTRE is pinned at r_B throughout -- V controls the
# Wannier spread, not the centre. The only gapless point is V = 0.

def flat_band_weights(V, xi, t=1.0):
    """BZ-averaged flat-band weight on (A, B, X)."""
    f2 = np.abs(xi) ** 2
    wB = (V ** 2 / (V ** 2 + t ** 2 * f2)).mean()
    return 0.0, wB, 1.0 - wB


def V_star(xi, t=1.0):
    """V at which the flat band's BZ-averaged weight on B equals that on X."""
    from scipy.optimize import brentq
    return brentq(lambda V: flat_band_weights(V, xi, t)[1] - 0.5, 1e-3, 10.0)


# ------------------------------------------------------------------
# 2-3. Unrestricted Hartree-Fock
# ------------------------------------------------------------------
# Decoupling of U n_up n_dn in the particle-hole symmetric convention used by
# ALF's Predefined_Int_U_SUN, i.e. U (n_up - 1/2)(n_dn - 1/2). With
#     d_a = <n_a> - 1      (charge deviation, PH-odd)
#     m_a = <n_a,up - n_a,dn>   (moment)
# the mean-field on-site energy is
#     eps_{a,sigma} = U d_a / 2 - sigma U m_a / 2
# and half filling sits at mu = 0 by particle-hole symmetry.
#
# Both d_a and m_a are iterated. Letting d_a float (rather than imposing
# <n_a> = 1) is what makes this a test of spontaneous PH breaking -- the charge
# disproportionation instability of the half-filled flat band, cf. the Lieb
# lattice, which has the same 1:2 sublattice imbalance and the same flat band.

def hartree_fock(U, V, xi, T=0.0, t=1.0, seed_charge=0.0,
                 iters=6000, mix=0.3, tol=1e-8):
    """Self-consistent HF at mu = 0. Returns (m, d, gap, converged).

    m, d are length-3 arrays over (A, B, X); gap is the indirect charge gap
    over the combined spin-resolved spectrum, i.e. what the time-displaced
    Green function measures.

    The default tol/mix were chosen by timing: tightening tol to 1e-10 doubles
    the runtime and leaves every gap in the tables below unchanged to four
    decimals. Pass a tighter tol where a value is being compared against zero.
    """
    Nk = xi.size
    m = np.array([-0.4, 0.4, 0.9])                  # A anti-aligned to B, X
    d = np.array([0.0, seed_charge, -seed_charge])
    H = np.zeros((2, Nk, 3, 3), complex)
    for i in range(2):
        H[i, :, 0, 1] = t * xi
        H[i, :, 1, 0] = t * np.conj(xi)
        H[i, :, 0, 2] = V
        H[i, :, 2, 0] = V

    converged = False
    for _ in range(iters):
        for i, s in enumerate((+1, -1)):
            for a in range(3):
                H[i, :, a, a] = U * d[a] / 2 - s * U * m[a] / 2
        w, v = eigh(H)                              # w:(2,Nk,3)  v:(2,Nk,3,3)
        flat = w.ravel()
        order = np.argsort(flat)
        nfill = 3 * Nk                              # half filling, per colour
        gap = flat[order[nfill]] - flat[order[nfill - 1]]
        if T > 0:
            occ = 1.0 / (1.0 + np.exp(np.clip(w / T, -60, 60)))
        else:
            o = np.zeros_like(flat)
            o[order[:nfill]] = 1.0
            occ = o.reshape(w.shape)
        # orbital-resolved occupation: sum over bands of |<a|band>|^2 f(E)
        wgt = (np.abs(v) ** 2 * occ[:, :, None, :]).sum(axis=3)   # (2,Nk,3)
        m_new = (wgt[0] - wgt[1]).sum(axis=0) / Nk
        d_new = (wgt[0] + wgt[1]).sum(axis=0) / Nk - 1.0
        if max(np.abs(m_new - m).max(), np.abs(d_new - d).max()) < tol:
            m, d, converged = m_new, d_new, True
            break
        m = (1 - mix) * m + mix * m_new
        d = (1 - mix) * d + mix * d_new
    return m, d, gap, converged


T_GRID = (0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.65, 0.8, 1.0, 1.25, 1.5, 2.0)


def T_MF(U, V, xi, t=1.0, grid=T_GRID):
    """Bracket the mean-field ordering temperature: (last T with m, first without).

    A coarse scan rather than a bisection on purpose. Bisection spends nearly
    every step right at T_MF, which is exactly where HF converges critically
    slowly, so it costs orders of magnitude more for digits that mean nothing:
    HF overestimates 2D ordering scales by factors of 2-5 (it counts the mean
    field, not the fluctuations that destroy it), and Mermin-Wagner forbids true
    LRO at any T > 0 in 2D anyway. A bracket is the honest resolution.

    The crossover T* at which the gap actually opens sits well BELOW this
    bracket. Treat T_MF as an upper bound and aim for T comfortably under it.
    """
    ordered = None
    for T in grid:
        if abs(hartree_fock(U, V, xi, T=T, t=t, iters=1200, tol=1e-6)[0][1]) > 1e-3:
            ordered = T
        else:
            return ordered, T
    return ordered, None


# ------------------------------------------------------------------
# Report
# ------------------------------------------------------------------
def main():
    # Two meshes on purpose. The gap at small V is controlled by how closely the
    # mesh approaches the Dirac points, so it converges slowly there and needs
    # the finer grid (at V = 0.2 it is still drifting at N = 140 -- that column
    # is a mesh artefact, not a number). T_MF is a bulk ordering scale, needs no
    # such resolution, and is by far the most expensive section, so it gets the
    # coarse one.
    xi_dense = xi_mesh(N=60)
    xi_tmf = xi_mesh(N=24)
    t = 1.0
    Vs = (0.5, 0.8, 1.0, 1.2, 1.42, 1.6, 2.0, 2.5, 3.0)

    print(__doc__.split("Run:")[0].strip().splitlines()[0])
    print("=" * 74)

    # -- 1. band geometry ------------------------------------------------
    print("\n1. FLAT-BAND WEIGHT (non-interacting; A carries none at any V)\n")
    print("     V      w_B      w_X")
    for V in Vs:
        _, wB, wX = flat_band_weights(V, xi_dense, t)
        print(f"  {V:5.2f}  {wB:7.4f}  {wX:7.4f}")
    vs = V_star(xi_dense, t)
    print(f"\n  V* (w_B = w_X) = {vs:.3f}")
    print("  Essentially size-independent -- the BZ average converges at once:")
    row = "   ".join(f"L1={L}: {V_star(xi_mesh(L), t):.3f}" for L in (4, 6, 8, 12))
    print("   " + row)

    # -- 2. charge gap ---------------------------------------------------
    print("\n\n2. HF CHARGE GAP vs V  (the U=0 gap is ZERO at every V: at half")
    print("   filling the flat band sits AT E_F, so the system is not an")
    print("   insulator anywhere. Every gap below is generated by the")
    print("   ferrimagnetic exchange splitting -- one mechanism, all V.)\n")
    print("     V     U=1.6    U=4.0")
    gaps = {U: [hartree_fock(U, V, xi_dense, t=t)[2] for V in Vs] for U in (1.6, 4.0)}
    for i, V in enumerate(Vs):
        print(f"  {V:5.2f} {gaps[1.6][i]:8.4f} {gaps[4.0][i]:8.4f}")
    print("\n  The gap never closes for V > 0, and PEAKS near V* -- precisely")
    print("  where single-site DMFT places its intermediate metal.")
    print("  Below V ~ 0.5 the value is mesh-limited (it tracks how close the")
    print("  grid gets to the Dirac points) and keeps falling with refinement;")
    print("  it does go to zero as V -> 0, which is the one genuine gapless point.")

    # -- 3. ordering temperature ----------------------------------------
    print("\n\n3. MEAN-FIELD ORDERING TEMPERATURE (upper bound on the useful T)\n")
    print("   Bracketed: m_B still finite at the first T, gone by the second.\n")
    print("     U        V=0.5         V=1.42         V=2.0")
    for U in (1.6, 4.0):
        cells = []
        for V in (0.5, 1.42, 2.0):
            lo, hi = T_MF(U, V, xi_tmf, t)
            cells.append(f"{lo if lo else 0:.2f} - {hi if hi else float('inf'):.2f}")
        print(f"  {U:5.2f}  " + "".join(f"{c:>14}" for c in cells))
    print("\n  Beta = 5 means T = 0.2. At U = 4 that is well inside the ordered")
    print("  side of the bracket. At U = 1.6 it sits AT the bracket's lower edge,")
    print("  hence above the true crossover T* (which is a factor 2-4 below T_MF):")
    print("  such a run lands in the local-moment paramagnet -- the regime where")
    print("  DMFT is at its BEST -- and would reproduce the DMFT picture for purely")
    print("  thermal reasons. U = 1.6 needs Beta >~ 20.")

    # -- 4. k-mesh -------------------------------------------------------
    print("\n\n4. CHARGE GAP vs k-MESH  (3 | L1 puts the Dirac points in the mesh)\n")
    print("    U     V     L1=4     L1=6     L1=8     L1=9    L1=12    dense")
    for U in (1.6, 4.0):
        for V in (0.5, 1.42, 2.0):
            g = [hartree_fock(U, V, xi_mesh(L), t=t)[2] for L in (4, 6, 8, 9, 12)]
            g.append(hartree_fock(U, V, xi_dense, t=t)[2])
            print(f"  {U:4.1f} {V:5.2f} " + "".join(f"{x:9.4f}" for x in g))
    print("\n  At small V the gap lives near the Dirac points, and a mesh")
    print("  without them overestimates it badly: at U=1.6, V=0.5, L1=4 gives")
    print("  1.164 against L1=6's 0.332 -- a factor 3.5. Divisibility by 3 is")
    print("  what matters, not size: L1 = 8 gives 0.627, still ~2x off.")
    print("  => use L1 = 6 or 12 (both divisible by 3 AND even).")

    # -- 5. charge instability ------------------------------------------
    print("\n\n5. SPONTANEOUS PH BREAKING? (charge disproportionation, cf. the")
    print("   Lieb lattice: same 1:2 sublattice imbalance, same flat band)\n")
    print("   Seeded with <n_B> - <n_X> = 0.4; converged d_a = <n_a> - 1:\n")
    print("    U     V       d_A       d_B       d_X")
    for U in (1.6, 4.0, 8.0):
        for V in (0.5, 1.42, 2.0):
            # tol tighter than the default here: the whole point is to show d
            # collapses to zero, so the floor must sit well below any signal.
            _, d, _, ok = hartree_fock(U, V, xi_dense, T=0.02, t=t,
                                       seed_charge=0.2, tol=1e-12)
            assert ok, f"HF did not converge at U={U}, V={V}"
            print(f"  {U:4.1f} {V:5.2f} {d[0]:+9.2e} {d[1]:+9.2e} {d[2]:+9.2e}")
    print("\n  The disproportionation decays to zero everywhere: the PH-symmetric")
    print("  solution is a stable HF fixed point. Physically, the ferrimagnetism")
    print("  PREEMPTS the charge instability by gapping the flat band -- what")
    print("  drives any flat-band instability is the delta-function DOS at E_F,")
    print("  and the exchange splitting removes it before the charge channel can")
    print("  condense. Note this also predicts the risk is largest ABOVE T*,")
    print("  where the magnetism has not formed.")
    print("\n  HF is close to the worst tool for this, though: it cannot")
    print("  represent macroscopic phase separation (the unit cell is uniform by")
    print("  construction), underestimates flat-band instabilities, and would")
    print("  miss a finite-q CDW entirely. The check that decides it is the")
    print("  compressibility from the QMC Den correlator -- see")
    print("  README_DecoratedGraphene.md section 6.")


if __name__ == "__main__":
    main()
