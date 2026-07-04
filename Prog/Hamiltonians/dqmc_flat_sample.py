"""
dqmc_flat_sample.py
===================
General DQMC flat-measure (uniform) sampler.

Randomly samples auxiliary-field configurations, evaluates the full
fermionic weight  W(phi) = bosonic_weight(phi) * det(I + B_L...B_1)
for each, and reports sign statistics.

To add a new model: implement a function returning a ModelSpec, i.e.
a kinetic matrix h_K and a list of HSSite objects.  The DQMC engine
(compute_weight, flat_sample) is model-agnostic.

Usage
-----
  python3 dqmc_flat_sample.py --model kagome_nn  --L1 3 --U 4 --beta 2 --dtau 0.1
  python3 dqmc_flat_sample.py --model kagome_nnn --L1 3 --U 4 --beta 2 --dtau 0.1 --t2 0.3
  python3 dqmc_flat_sample.py --model square     --L  4 --U 4 --beta 2 --dtau 0.1
  python3 dqmc_flat_sample.py --model kagome_nn  --channel spin_real  --L1 3 --U 4 --beta 2 --dtau 0.1
  python3 dqmc_flat_sample.py --model kagome_nn  --channel spin_imag  --L1 3 --U 4 --beta 2 --dtau 0.1
  python3 dqmc_flat_sample.py --model decorated_graphene --channel spin_real --L1 3 --V 1.4 --U 4 --beta 2 --dtau 0.1

Channels
--------
  charge    : imaginary coupling ig to (n_up + n_down).  Decouples repulsive U > 0.
              K B_l K^{-1} = B_l(-phi)  [K does NOT commute with B_l].
              Single-slice sign-free via W = |det|^2; multi-slice via spin factorisation.
  spin_real : real coupling +/-lambda to (n_up - n_down).  Decouples repulsive U > 0.
              K B_l K^{-1} = B_l(-phi)  [same issue].
              Sign-free for real h_K (square lattice); not guaranteed for complex h_K.
  spin_imag : imaginary coupling +/-ig_s to (n_up - n_down).  Decouples a ferromagnetic
              (attractive) interaction U_spin > 0, equivalent to Hubbard U_eff = -2 U_spin.
              K B_l K^{-1} = B_l  [K COMMUTES with every B_l].
              True Wu-Zhang sign-freedom for all Ltrot, no factorisation required.
"""

import argparse
from dataclasses import dataclass
from typing import Callable, List

import numpy as np
from scipy.linalg import expm


# ══════════════════════════════════════════════════════════════════════════════
# Model interface
# ══════════════════════════════════════════════════════════════════════════════

@dataclass
class HSSite:
    """One HS auxiliary-field site.

    Parameters
    ----------
    orbital_indices : 1-D int array
        Indices into the Ndim single-particle space that this HS site acts on.
    coupling_g : complex scalar OR array of complex with shape (len(orbital_indices),)
        Per-orbital coupling constants g_i so that orbital i gets factor exp(g_i * phi).

        Scalar (broadcast to all orbitals):
          charge channel — both spins same: coupling_g = 1j*g

        Array (per-orbital):
          spin channel — opposite couplings: coupling_g = np.array([+lam, -lam])
          This is the key difference: the SAME phi drives spin-up and spin-down
          in opposite directions, changing which spin-up and spin-down B-matrices
          are related by K.

    field_values : 1-D float array
        Discrete field values, e.g. np.array([-1., 1.]).
    log_bosonic : callable phi -> complex
        Log of the c-number bosonic weight per site per time slice.
        Charge channel (ALF): lambda phi: -1j*g*phi.
        Spin channel (Hirsch): lambda phi: 0.0  (bosonic factor is phi-independent).
    """
    orbital_indices : np.ndarray
    coupling_g      : object    # scalar or array, see docstring
    field_values    : np.ndarray
    log_bosonic     : Callable[[float], complex]


@dataclass
class ModelSpec:
    """Full model: kinetic matrix + list of HS sites."""
    h_K      : np.ndarray    # (Ndim, Ndim) complex Hermitian
    hs_sites : List[HSSite]
    name     : str = "model"


# ══════════════════════════════════════════════════════════════════════════════
# DQMC engine  (model-agnostic)
# ══════════════════════════════════════════════════════════════════════════════

def _build_B_slice(hs_sites: List[HSSite],
                   phi_slice: np.ndarray,
                   eHK_half: np.ndarray) -> np.ndarray:
    """Symmetric B-matrix for one imaginary-time slice.

    B(phi) = exp(-dtau/2 h_K) * V(phi) * exp(-dtau/2 h_K)

    where V(phi) is diagonal: V_ii = prod_r exp(g_r * phi_r) for i in site r.
    Using the symmetric ordering so that B* = B^{-1} holds exactly when
    h_K* = -h_K and V is unitary (see dqmc_sign_check.py for proof).

    Parameters
    ----------
    hs_sites  : list of HSSite objects for this model
    phi_slice : (N_hs,) float array, one field value per HS site
    eHK_half  : precomputed exp(-dtau/2 * h_K)
    """
    Ndim = eHK_half.shape[0]
    v_diag = np.ones(Ndim, dtype=complex)
    for k, site in enumerate(hs_sites):
        # coupling_g may be a scalar (charge channel: same g for all orbitals)
        # or a per-orbital array (spin channel: [+lam, -lam] for [up, dn]).
        # np.asarray + broadcasting handles both uniformly.
        g_arr = np.asarray(site.coupling_g)
        v_diag[site.orbital_indices] *= np.exp(g_arr * phi_slice[k])
    return eHK_half @ np.diag(v_diag) @ eHK_half


def compute_weight(model: ModelSpec,
                   phi: np.ndarray,
                   eHK_half: np.ndarray) -> complex:
    """Full DQMC weight for one auxiliary-field configuration.

    Parameters
    ----------
    model    : ModelSpec
    phi      : (N_hs, Ltrot) float array
    eHK_half : precomputed exp(-dtau/2 * h_K)

    Returns
    -------
    W : complex scalar
        W = bosonic_weight * det(I + B_Ltrot @ ... @ B_1).
        Real and positive for sign-free models.
    """
    Ndim  = eHK_half.shape[0]
    Ltrot = phi.shape[1]

    # Build B_product = B_Ltrot @ B_{Ltrot-1} @ ... @ B_1
    B_product = np.eye(Ndim, dtype=complex)
    for l in range(Ltrot):
        B_l = _build_B_slice(model.hs_sites, phi[:, l], eHK_half)
        B_product = B_l @ B_product

    det_M = np.linalg.det(np.eye(Ndim, dtype=complex) + B_product)

    # Bosonic c-number weight: product over all sites and all time slices
    log_bos = sum(
        site.log_bosonic(phi[k, l])
        for l in range(Ltrot)
        for k, site in enumerate(model.hs_sites)
    )

    return np.exp(log_bos) * det_M


def flat_sample(model: ModelSpec,
                dtau: float,
                Ltrot: int,
                n_samples: int,
                rng: np.random.Generator) -> np.ndarray:
    """Flat (uniform) Monte Carlo sampling over HS configurations.

    For each sample, picks a random HS field configuration uniformly from
    the discrete field values and evaluates the full DQMC weight.

    No importance sampling: all field values are equiprobable.

    Parameters
    ----------
    model     : ModelSpec
    dtau      : imaginary-time step
    Ltrot     : number of time slices (beta / dtau, rounded)
    n_samples : number of random configurations to draw
    rng       : numpy random generator

    Returns
    -------
    weights : (n_samples,) complex array
        W(phi_k) for each sampled configuration.
    """
    N_hs     = len(model.hs_sites)
    eHK_half = expm(-0.5 * dtau * model.h_K)

    weights = np.empty(n_samples, dtype=complex)
    for k in range(n_samples):
        phi = np.zeros((N_hs, Ltrot))
        for s, site in enumerate(model.hs_sites):
            idx      = rng.integers(0, len(site.field_values), size=Ltrot)
            phi[s, :] = site.field_values[idx]
        weights[k] = compute_weight(model, phi, eHK_half)

    return weights


# ══════════════════════════════════════════════════════════════════════════════
# Statistics and reporting
# ══════════════════════════════════════════════════════════════════════════════

def sign_statistics(weights: np.ndarray) -> dict:
    """Compute sign-problem diagnostics from flat-sampled weights.

    For a sign-free model all weights are real and positive, so:
      mean_sign -> 1,  im_frac -> 0,  neg_frac -> 0.

    The average sign from flat sampling equals
      <sign> = mean(Re W) / mean(|W|)
    which is 1 only when all weights are positive.
    """
    abs_W    = np.abs(weights)
    mean_absW = np.mean(abs_W)

    # Average sign: <W> / <|W|>; its magnitude is the standard sign estimator
    mean_W    = np.mean(weights)
    avg_sign  = float(np.abs(mean_W) / (mean_absW + 1e-300))

    # Fraction of weight carried by imaginary part (should be ~0 for sign-free)
    im_frac   = float(np.mean(np.abs(weights.imag) / (abs_W + 1e-300)))

    # Fraction of samples with Re(W) < 0
    neg_frac  = float(np.mean(weights.real < 0))

    return dict(
        mean_W    = mean_W,
        mean_absW = mean_absW,
        avg_sign  = avg_sign,
        im_frac   = im_frac,
        neg_frac  = neg_frac,
    )


def print_report(model_name: str, weights: np.ndarray,
                 dtau: float, Ltrot: int, beta: float) -> None:
    stats = sign_statistics(weights)
    n     = len(weights)
    sep   = "=" * 62
    print(f"\n{sep}")
    print(f"  {model_name}")
    print(f"  {n} samples  |  beta={beta}  dtau={dtau}  Ltrot={Ltrot}")
    print(sep)
    print(f"  <|W|>           = {stats['mean_absW']:.6g}")
    print(f"  |<W>|           = {abs(stats['mean_W']):.6g}")
    print(f"  <sign>          = {stats['avg_sign']:.6f}"
          f"  (1 = sign-free, <<1 = sign problem)")
    print(f"  mean |Im(W)/W|  = {stats['im_frac']:.2e}"
          f"  (should be ~0 for sign-free)")
    print(f"  frac Re(W) < 0  = {stats['neg_frac']:.4f}")

    if stats['neg_frac'] < 1e-3 and stats['im_frac'] < 1e-6:
        verdict = "NO sign problem (W real and positive for all samples)"
    elif stats['avg_sign'] > 0.99:
        verdict = "Likely sign-free (mild statistical fluctuation)"
    else:
        verdict = f"SIGN PROBLEM  (<sign> = {stats['avg_sign']:.4f})"
    print(f"  VERDICT: {verdict}")
    print(sep)


# ══════════════════════════════════════════════════════════════════════════════
# Model builders  —  replace / extend these for new models
# ══════════════════════════════════════════════════════════════════════════════

def _hs_coupling_charge(U: float, dtau: float) -> float:
    """Imaginary charge-channel coupling g (ALF convention).

    Decouples U(n-1)^2: exp(-dtau U (n-1)^2) = (1/2) sum_phi exp(ig phi (n-1)).
    cos(g) = exp(-dtau U)  =>  g = arccos(exp(-dtau U)).
    Coupling ig is a pure imaginary; V = exp(ig phi) lies on the unit circle.
    Valid for repulsive U > 0.
    """
    arg = np.exp(-dtau * U)
    if not 0.0 < arg < 1.0:
        raise ValueError(f"exp(-dtau*U)={arg:.4g} out of (0,1); need U>0, dtau>0")
    return float(np.arccos(arg))


# keep the old name as an alias so existing code doesn't break
_hs_coupling_alf = _hs_coupling_charge


def _hs_coupling_spin_real(U: float, dtau: float) -> float:
    """Real spin-channel coupling lambda for repulsive U > 0 (Hirsch 1983).

    Decouples U n_up n_dn via the spin density:
      exp(-dtau U (n_up-1/2)(n_dn-1/2)) = (1/2) sum_phi exp(lambda phi (n_up - n_dn))
    cosh(lambda) = exp(dtau U / 2)  =>  lambda = arccosh(exp(dtau U / 2)).
    Coupling is REAL; V_up = exp(+lambda phi), V_dn = exp(-lambda phi).

    K condition: K B_l(phi) K^{-1} = B_l(-phi)  [same as charge channel].
    Sign-free for bipartite real h_K (positivity); NOT guaranteed for complex h_K.
    """
    arg = np.exp(dtau * U / 2.0)
    if arg <= 1.0:
        raise ValueError(f"exp(dtau U/2)={arg:.4g} must be > 1; need U>0, dtau>0")
    return float(np.arccosh(arg))


def _hs_coupling_spin_imag(U_spin: float, dtau: float) -> float:
    """Imaginary spin-channel coupling g_s for ferromagnetic (attractive) interaction.

    Decouples U_spin (n_up - n_dn)^2 with U_spin > 0 (FM order favoured):
      (1/2) sum_phi exp(ig_s phi (n_up - n_dn))  ~  exp(-dtau U_spin (n_up-n_dn)^2)
    cos(g_s) = exp(-dtau U_spin)  =>  g_s = arccos(exp(-dtau U_spin)).
    Coupling ig_s is purely imaginary; V_up = exp(+ig_s phi), V_dn = exp(-ig_s phi).

    Effective Hubbard U_eff = -2 U_spin < 0 (attractive).

    K condition: K B_l(phi) K^{-1} = B_l(phi)  [K COMMUTES with every B_l].
    => True Wu-Zhang sign-freedom for ALL Ltrot, no spin factorisation needed.
    Works for any h_K satisfying h_K* = -h_K and h_K block-structure irrelevant.
    """
    arg = np.exp(-dtau * U_spin)
    if not 0.0 < arg < 1.0:
        raise ValueError(f"exp(-dtau*U_spin)={arg:.4g} out of (0,1); need U_spin>0")
    return float(np.arccos(arg))


def _build_HK_kagome(L1: int, t: float, t2: float = 0.0) -> np.ndarray:
    """Kagome h_K: imaginary NN (sigma_z) + imaginary NNN-1 (sigma_x).

    Matches ALF MottoMotto Ham_Hop exactly.  6L1^2 orbitals total.
    Key property: h_K* = -h_K (purely imaginary off-diagonals, zero diagonal)
    which replaces the bipartite condition and guarantees B* = B^{-1} for
    the symmetric B-matrix with unitary V.
    """
    Ncell = L1 * L1
    N     = Ncell * 6
    H     = np.zeros((N, N), dtype=complex)

    for nx in range(L1):
        for ny in range(L1):
            I   = nx * L1 + ny
            i1u = I*6+0; i2u = I*6+1; i3u = I*6+2
            i1d = I*6+3; i2d = I*6+4; i3d = I*6+5

            Jp1  = ((nx+1) % L1) * L1 + ny
            Jm2  = nx * L1 + (ny-1) % L1

            j3up1 = Jp1*6+2; j3dp1 = Jp1*6+5
            j2um2 = Jm2*6+1; j2dm2 = Jm2*6+4
            j3um2 = Jm2*6+2; j3dm2 = Jm2*6+5

            # Bond A: orb1(I)<->orb2(I)  +it up, -it dn
            H[i2u,i1u] += +1j*t; H[i1u,i2u] += -1j*t
            H[i2d,i1d] += -1j*t; H[i1d,i2d] += +1j*t
            # Bond B: orb2(I)<->orb3(I)  +it up, -it dn
            H[i3u,i2u] += +1j*t; H[i2u,i3u] += -1j*t
            H[i3d,i2d] += -1j*t; H[i2d,i3d] += +1j*t
            # Bond C: orb1(I)<->orb3(I+a1)  -it up, +it dn  [flux sign]
            H[j3up1,i1u] += -1j*t; H[i1u,j3up1] += +1j*t
            H[j3dp1,i1d] += +1j*t; H[i1d,j3dp1] += -1j*t
            # Bond D: orb2(I)<->orb3(I+a1)  +it up, -it dn
            H[j3up1,i2u] += +1j*t; H[i2u,j3up1] += -1j*t
            H[j3dp1,i2d] += -1j*t; H[i2d,j3dp1] += +1j*t
            # Bond E: orb1(I)<->orb2(I-a2)  +it up, -it dn
            H[j2um2,i1u] += +1j*t; H[i1u,j2um2] += -1j*t
            H[j2dm2,i1d] += -1j*t; H[i1d,j2dm2] += +1j*t
            # Bond F: orb1(I)<->orb3(I-a2)  -it up, +it dn  [flux sign]
            H[j3um2,i1u] += -1j*t; H[i1u,j3um2] += +1j*t
            H[j3dm2,i1d] += +1j*t; H[i1d,j3dm2] += -1j*t

            if abs(t2) > 0.0:
                Jp1m2 = ((nx+1) % L1) * L1 + (ny-1) % L1
                Jm1m2 = ((nx-1) % L1) * L1 + (ny-1) % L1
                Jp1p2 = ((nx+1) % L1) * L1 + (ny+1) % L1

                def _sx(iu, id_, ju, jd):
                    H[iu, jd] += +1j*t2; H[jd, iu] += -1j*t2
                    H[id_, ju] += +1j*t2; H[ju, id_] += -1j*t2

                _sx(i1u, i1d, i3u, i3d)
                j3u=Jp1m2*6+2; j3d=Jp1m2*6+5; _sx(i1u, i1d, j3u, j3d)
                j2u=Jp1*6+1;   j2d=Jp1*6+4;   _sx(i1u, i1d, j2u, j2d)
                j2u=Jm1m2*6+1; j2d=Jm1m2*6+4; _sx(i1u, i1d, j2u, j2d)
                j3u=Jp1p2*6+2; j3d=Jp1p2*6+5; _sx(i2u, i2d, j3u, j3d)
                j3u=Jm2*6+2;   j3d=Jm2*6+5;   _sx(i2u, i2d, j3u, j3d)

    return H


def kagome_nn_model(L1: int, t: float, U: float, dtau: float,
                    channel: str = "charge") -> ModelSpec:
    """Kagome NN model with selectable HS channel."""
    return kagome_model(L1, t, 0.0, U, dtau, channel)


def kagome_nnn_model(L1: int, t: float, t2: float, U: float, dtau: float,
                     channel: str = "charge") -> ModelSpec:
    """Kagome NN + NNN-1 (sigma_x) model with selectable HS channel.

    Note: charge channel is sign-problemed for multi-slice (Ltrot > ~10).
    spin_imag channel satisfies the true Wu-Zhang condition (K commutes with B_l)
    and may be sign-free for all Ltrot, but decouples a ferromagnetic interaction.
    """
    return kagome_model(L1, t, t2, U, dtau, channel)


def kagome_model(L1: int, t: float, t2: float, U: float, dtau: float,
                 channel: str = "charge") -> ModelSpec:
    """Kagome model builder: any hopping combination, any HS channel.

    Parameters
    ----------
    channel : 'charge', 'spin_real', or 'spin_imag'
        charge    — imaginary coupling ig to (n_up + n_down), repulsive U.
        spin_real — real coupling +/-lambda to (n_up - n_down), repulsive U.
        spin_imag — imaginary coupling +/-ig_s to (n_up - n_down), FM U_spin=U.
                    K commutes with every B_l => Wu-Zhang sign-free for all Ltrot.
    """
    h_K   = _build_HK_kagome(L1, t, t2)
    Ncell = L1 * L1

    residual = np.linalg.norm(h_K.conj() + h_K, "fro") / h_K.shape[0]
    if residual > 1e-12:
        raise RuntimeError(f"h_K* = -h_K failed (residual {residual:.2e})")

    if channel == "charge":
        g = _hs_coupling_charge(U, dtau)
        def make_site(i_up, i_dn, _g=g):
            return HSSite(
                orbital_indices = np.array([i_up, i_dn]),
                coupling_g      = 1j * _g,           # scalar: same ig for both spins
                field_values    = np.array([-1.0, 1.0]),
                log_bosonic     = lambda phi, __g=_g: -1j * __g * phi,
            )
    elif channel == "spin_real":
        lam = _hs_coupling_spin_real(U, dtau)
        def make_site(i_up, i_dn, _l=lam):
            return HSSite(
                orbital_indices = np.array([i_up, i_dn]),
                coupling_g      = np.array([+_l, -_l]),  # array: +lam up, -lam dn
                field_values    = np.array([-1.0, 1.0]),
                log_bosonic     = lambda phi: 0.0,        # bosonic factor is phi-independent
            )
    elif channel == "spin_imag":
        g_s = _hs_coupling_spin_imag(U, dtau)
        def make_site(i_up, i_dn, _g=g_s):
            return HSSite(
                orbital_indices = np.array([i_up, i_dn]),
                coupling_g      = np.array([+1j*_g, -1j*_g]),  # array: +ig_s up, -ig_s dn
                field_values    = np.array([-1.0, 1.0]),
                log_bosonic     = lambda phi: 0.0,
            )
    else:
        raise ValueError(f"Unknown channel '{channel}'. Choose: charge, spin_real, spin_imag")

    hs_sites = [make_site(I*6 + alp, I*6 + alp + 3)
                for I in range(Ncell) for alp in range(3)]

    t2_str = f" t2={t2}" if abs(t2) > 0 else ""
    return ModelSpec(h_K=h_K, hs_sites=hs_sites,
                     name=f"Kagome NN{t2_str} [{channel}] L1={L1} t={t} U={U}")


def _build_HK_decorated_graphene(L1: int, t: float, V: float) -> np.ndarray:
    """Decorated-graphene one-spin kinetic matrix (arXiv:2503.03700).

    Honeycomb A-B nearest-neighbor bonds, real amplitude t, plus an on-site
    (same-cell, zero-displacement) A-X hybridization, real amplitude V.
    B and X never couple directly, so the graph stays bipartite with
    coloring {A} vs {B, X} -- same bipartite structure as plain honeycomb,
    since X is a pendant vertex and cannot appear in any cycle.

    Real, symmetric matrix (h_K* = h_K, unlike kagome's h_K* = -h_K).
    Spin-independent: the model builder stacks diag(h1, h1) for up/down.

    Orbital layout per unit cell I: (A, B, X) = (I*3+0, I*3+1, I*3+2).
    Matches CLAUDE.local.md "Decorated Graphene Model" real-space Hamiltonian.
    """
    Ncell = L1 * L1
    N     = Ncell * 3
    H     = np.zeros((N, N))

    for nx in range(L1):
        for ny in range(L1):
            I = nx * L1 + ny
            iA, iB, iX = I*3+0, I*3+1, I*3+2

            Jp2 = nx * L1 + (ny + 1) % L1        # cell shifted by +a2
            Jm1 = ((nx - 1) % L1) * L1 + ny      # cell shifted by -a1

            jBp2 = Jp2*3 + 1
            jBm1 = Jm1*3 + 1

            # A-B bonds: 3 NN, real amplitude t
            H[iA, iB]   -= t; H[iB, iA]   -= t    # bond 1: same cell
            H[iA, jBp2] -= t; H[jBp2, iA] -= t    # bond 2: B at cell +a2
            H[iA, jBm1] -= t; H[jBm1, iA] -= t    # bond 3: B at cell -a1

            # A-X on-site hybridization: real amplitude V
            H[iA, iX] -= V; H[iX, iA] -= V

    return H


def decorated_graphene_model(L1: int, t: float, V: float, U: float, dtau: float,
                             channel: str = "spin_real") -> ModelSpec:
    """Decorated graphene model: honeycomb A-B (t) + on-site A-X (V), local U
    on all three orbitals (A, B, X), selectable HS channel.

    Bipartite (colors {A} vs {B,X}) with real hopping => the spin_real
    (Hirsch) channel is expected to be sign-free by the standard
    bipartite/real-h_K factorization argument (no need for Zhang's
    T-invariance theorem here, unlike kagome's complex flux hopping).
    """
    h1    = _build_HK_decorated_graphene(L1, t, V)
    Ncell = L1 * L1
    N1    = Ncell * 3

    residual = np.linalg.norm(h1 - h1.T, "fro") / h1.shape[0]
    if residual > 1e-12:
        raise RuntimeError(f"h_K not symmetric (residual {residual:.2e})")

    h_K = np.block([[h1, np.zeros((N1, N1))],
                    [np.zeros((N1, N1)), h1]])

    if channel == "charge":
        g = _hs_coupling_charge(U, dtau)
        def make_site(i_up, i_dn, _g=g):
            return HSSite(
                orbital_indices = np.array([i_up, i_dn]),
                coupling_g      = 1j * _g,
                field_values    = np.array([-1.0, 1.0]),
                log_bosonic     = lambda phi, __g=_g: -1j * __g * phi,
            )
    elif channel == "spin_real":
        lam = _hs_coupling_spin_real(U, dtau)
        def make_site(i_up, i_dn, _l=lam):
            return HSSite(
                orbital_indices = np.array([i_up, i_dn]),
                coupling_g      = np.array([+_l, -_l]),
                field_values    = np.array([-1.0, 1.0]),
                log_bosonic     = lambda phi: 0.0,
            )
    elif channel == "spin_imag":
        g_s = _hs_coupling_spin_imag(U, dtau)
        def make_site(i_up, i_dn, _g=g_s):
            return HSSite(
                orbital_indices = np.array([i_up, i_dn]),
                coupling_g      = np.array([+1j*_g, -1j*_g]),
                field_values    = np.array([-1.0, 1.0]),
                log_bosonic     = lambda phi: 0.0,
            )
    else:
        raise ValueError(f"Unknown channel '{channel}'. Choose: charge, spin_real, spin_imag")

    hs_sites = [make_site(i, i + N1) for i in range(N1)]

    return ModelSpec(h_K=h_K, hs_sites=hs_sites,
                     name=f"DecoratedGraphene [{channel}] L1={L1} t={t} V={V} U={U}")


def square_model(L: int, t: float, U: float, dtau: float) -> ModelSpec:
    """Square-lattice Hubbard model, spin decoupled (N_FL=2 style).

    Both spin sectors are stacked into a 2N-dimensional single-particle space
    so that the same engine applies.  h_K is block-diagonal (up, down);
    the bipartite condition P h_K P = -h_K replaces h_K* = -h_K here.
    The HS field couples identically to both spins (density channel).
    """
    N   = L * L
    hk1 = np.zeros((N, N))
    for x in range(L):
        for y in range(L):
            i = x*L + y
            for dx, dy in [(1, 0), (0, 1)]:
                j = ((x+dx) % L)*L + (y+dy) % L
                hk1[i, j] -= t
                hk1[j, i] -= t

    # Stack: h_K = diag(h_up, h_dn) = diag(hk1, hk1)
    h_K = np.block([[hk1, np.zeros((N, N))],
                    [np.zeros((N, N)), hk1]])

    lam = float(np.arccos(np.exp(-dtau * U / 2)))  # Hirsch convention

    hs_sites = []
    for i in range(N):
        i_up = i
        i_dn = i + N
        hs_sites.append(HSSite(
            orbital_indices = np.array([i_up, i_dn]),
            coupling_g      = 1j * lam,
            field_values    = np.array([-1.0, 1.0]),
            log_bosonic     = lambda phi, _lam=lam: -1j * _lam * phi,
        ))

    return ModelSpec(h_K=h_K, hs_sites=hs_sites,
                     name=f"Square L={L} t={t} U={U}")


# ══════════════════════════════════════════════════════════════════════════════
# CLI
# ══════════════════════════════════════════════════════════════════════════════

def parse_args():
    p = argparse.ArgumentParser(description="DQMC flat-measure sign sampler")
    p.add_argument("--model",   default="kagome_nn",
                   choices=["kagome_nn", "kagome_nnn", "square", "decorated_graphene"])
    p.add_argument("--channel", default="charge",
                   choices=["charge", "spin_real", "spin_imag"],
                   help="HS decoupling channel (see module docstring)")
    p.add_argument("--L1",     type=int,   default=3,
                   help="Kagome/decorated-graphene linear size (unit cells per side)")
    p.add_argument("--L",      type=int,   default=4,
                   help="Square lattice linear size")
    p.add_argument("--t",      type=float, default=1.0)
    p.add_argument("--t2",     type=float, default=0.3,
                   help="NNN-1 sigma_x hopping (kagome_nnn only)")
    p.add_argument("--V",      type=float, default=1.4,
                   help="A-X hybridization (decorated_graphene only)")
    p.add_argument("--U",      type=float, default=4.0)
    p.add_argument("--beta",   type=float, default=2.0,
                   help="Inverse temperature")
    p.add_argument("--dtau",   type=float, default=0.1,
                   help="Imaginary-time step (Ltrot = round(beta/dtau))")
    p.add_argument("--samples",type=int,   default=500)
    p.add_argument("--seed",   type=int,   default=42)
    return p.parse_args()


def main():
    args  = parse_args()
    rng   = np.random.default_rng(args.seed)
    Ltrot = max(1, round(args.beta / args.dtau))

    if args.model == "kagome_nn":
        model = kagome_nn_model(args.L1, args.t, args.U, args.dtau, args.channel)
    elif args.model == "kagome_nnn":
        model = kagome_nnn_model(args.L1, args.t, args.t2, args.U, args.dtau, args.channel)
    elif args.model == "decorated_graphene":
        model = decorated_graphene_model(args.L1, args.t, args.V, args.U, args.dtau, args.channel)
    else:
        model = square_model(args.L, args.t, args.U, args.dtau)

    print(f"Sampling {args.samples} configurations, Ltrot={Ltrot} ...")
    weights = flat_sample(model, args.dtau, Ltrot, args.samples, rng)
    print_report(model.name, weights, args.dtau, Ltrot, args.beta)


if __name__ == "__main__":
    main()
