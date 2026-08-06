r"""
dqmc_flat_sample.py
===================
General DQMC flat-measure (uniform) sampler.

In DQMC you rewrite the interacting partition function

$$Z = \\mathrm{Tr}, e^{-\\beta H} = \\sum_{{\\phi}} W(\\phi), \\qquad W(\\phi) = W_{\\text{bos}}(\\phi),\\det!\\big(I + B_{L}B_{L-1}\\cdots B_1\\big)$$

by (i) Trotter-splitting $e^{-\\beta H}$ into $L_{\\text{trot}} = \\beta/\\Delta\\au$ slices, and (ii) a Hubbard–Stratonovich (HS) transformation that replaces the quartic interaction $U n_\\uparrow n_\\downarrow$ on each site/slice with an 
auxiliary Ising-like field $\\phi$ coupled to fermion bilinears. Integrating out the (now non-interacting) fermions gives the fermion determinant; $W_{\\text{bos}}$ is the leftover c-number from the HS transform.

This script is a diagnostic, not a production sampler. Instead of importance-sampling $\\phi$ with probability $\\propto |W(\\phi)|$ (Metropolis), it draws configurations uniformly at random ("flat measure") and just tabulates the resulting weights. 
So this code acts like a 'smoking gun' whether *this particular implementation* of a model has a sign problem!

The code has three layers:
1. Model interface (HSSite, ModelSpec) — a model-agnostic description of "what does the HS field couple to."
2. DQMC engine (_build_B_slice, compute_weight, flat_sample) — builds $B$-matrices and evaluates $W$. Never mentions any specific lattice.
3. Model builders (kagome_*, decorated_graphene_*, square_*) — construct the kinetic matrix $h_K$ and the list of HS sites for a specific Hamiltonian.


---
1. The model interface

HSSite
This derived type (think: a struct / a Fortran derived type bundling the data for one operator) describes one auxiliary-field site — one place where an HS field lives. Its four fields:

- orbital_indices — which rows/columns of the $N_{\\dim}\times N_{\\dim}$ single-particle Hilbert space this field touches. Crucially, in this code the single-particle space holds both spins stacked together (up block then down block), 
    so a Hubbard site is described by one HSSite whose orbital_indices = [i_up, i_dn] — the same physical site's up and down indices.
- coupling_g — the coupling constant(s) $g_i$ such that orbital $i$ picks up a factor $e^{g_i \\phi}$. This is where the physics of the decoupling channel lives, and the clever part is that it can be either a scalar or a 2-array:
  - scalar (charge channel): both spins get the same factor $e^{ig\\phi}$. The field couples to $n_\\uparrow + n_\\downarrow$.
  - array [+λ, −λ] (spin channel): up and down get opposite factors, $e^{+\\lambda\\phi}$ and $e^{-\\lambda\\phi}$. The field couples to $n_\\uparrow - n_\\downarrow$.

This one field is the pivot on which the entire sign analysis turns, because it determines the relationship between the spin-up and spin-down $B$-matrices.
- field_values — the discrete values $\\phi$ can take, here always ${-1, +1}$ (a two-state Ising HS field, the standard Hirsch discretization).
- log_bosonic — a callable $\\phi \\mapsto \\log W_{\\text{bos}}$, the log of the c-number prefactor per site per slice. For the ALF charge channel it's $-ig\\phi$; for the Hirsch spin channels it's identically 0 (the bosonic prefactor is field-independent and cancels). Storing it as a lambda keeps the engine ignorant of which channel it's running.

ModelSpec 

Just the pair $(h_K, \text{list of } \texttt{HSSite})$ plus a name. h_K is the full single-particle kinetic matrix, complex Hermitian, dimension $N_{\\dim}$ (= both spins stacked, except for kagome where the spin structure is baked into the 6-orbital cell — more below). This is the entire contract between a model and the engine.


---
2. The DQMC engine (model-agnostic)

_build_B_slice 
Builds the imaginary-time propagator for a single time slice $l$:

$$B(\\phi) = e^{-\\frac{\\Delta\\u}{2} h_K}; V(\\phi); e^{-\\frac{\\Delta\\tau}{2} h_K}$$

Two things to note:

- Symmetric Trotter ordering. The kinetic exponential is split in half and placed on both sides of the interaction vertex $V(\\phi)$, rather than the asymmetric $e^{-\\Delta\\tau h_K}V$. 
    This is not just for Trotter accuracy — the docstring flags that this symmetric form is what makes the identity $B^* = B^{-1}$ hold exactly when $h_K^* = -h_K$ and $V$ is unitary.
    That identity is the algebraic heart of the sign-freedom proof (it's what forces $\\det(I+B\\cdots) $ to be real-positive), which is why the code is careful to use it. eHK_half = $e^{-\\Delta\\tau h_K/2}$ is precomputed once and passed in.
- The interaction vertex $V(\\phi)$ is diagonal. Lines 112–118 build its diagonal. Start from all-ones, then for each HS site multiply the entries at orbital_indices by $e^{g,\\phi}$. 
    The np.asarray(coupling_g) * phi_slice[k] with broadcasting is what transparently handles both the scalar (charge) and 2-array (spin) cases — same code path, the array just has one or two elements. 
    Line 119 sandwiches: eHK_half @ diag(v) @ eHK_half.

compute_weight (lines 122–157)

Evaluates the full weight $W(\\phi)$ for one complete field configuration phi of shape (N_hs, Ltrot) — one field per HS site per time slice.

1. Ordered product of slice propagators: $B_{\\text{prod}} = B_{L}B_{L-1}\\cdots B_1$, left-multiplying each new slice. Time order matters because the $B$'s don't commute.
2. The fermion determinant: $\\det(I + B_{\text{prod}})$. This is the standard finite-$T$ DQMC determinant obtained from the coherent-state trace over one spin/flavor sector living in the stacked single-particle space.
3. Bosonic prefactor: sums log_bosonic over all sites and all slices, then exponentiates. For the spin channels this is 0; for the ALF charge channel it supplies the $e^{-ig\sum\phi}$ that, combined with the determinant, yields a real result.
4. Returns $W = e^{\\log W_{\\text{bos}}}\\cdot\\det M$. For a sign-free model this must come out real and positive for every phi.

A subtlety worth stating: because the up and down blocks are stacked into one $h_K$ and one $B$-product, the single det(I + B_prod) already contains both spin determinants. 
    Sign-freedom then means $\\det M = \\det M_\\uparrow \\det M_\\downarrow = |\\det M_\\uparrow|^2 \\ge 0$ — exactly the factorizability argument from your CLAUDE.local.md. 
    The code never explicitly splits the spins; it relies on the stacking plus the $[+\\lambda,-\\lambda]$ coupling to make the two blocks complex conjugates.

flat_sample 

The uniform sampler.

- Precompute eHK_half once — this is the expensive expm, done a single time.
- For each of n_samples configurations: build a full phi array by, for each HS site, drawing Ltrot independent uniform indices into that site's field_values (lines 191–193). "Uniform" = flat measure = every $\phi$ equiprobable, no Metropolis acceptance, no weighting by $|W|$.
- Evaluate and store the complex weight.

Returns the raw complex weights. All the physics interpretation is deferred to the statistics layer.

---
3. Statistics and reporting

sign_statistics

From the array of weights it computes:

- avg_sign = $|\langle W\rangle| / \langle|W|\rangle$ (line 218). This is the flat-measure estimate of the average sign. If all weights are real-positive, numerator = denominator and $\langle\text{sign}\rangle = 1$. A value $\ll 1$ signals a sign problem. (The +1e-300 is just a divide-by-zero guard.)
- im_frac (line 221): mean fractional imaginary weight $\langle|\mathrm{Im},W|/|W|\rangle$. Should be $\sim 0$; catches complex (not just negative) weights, which is the failure mode for complex $h_K$ models.
- neg_frac (line 224): fraction of samples with $\mathrm{Re},W < 0$.

print_report

Formats the above and renders a verdict:
- neg_frac < 1e-3 and im_frac < 1e-6 → "NO sign problem" (clean).
- else avg_sign > 0.99 → "Likely sign-free (mild fluctuation)".
- else → "SIGN PROBLEM".

The two-tier logic separates a genuinely clean result from one that's positive only on average.

---
4. The HS coupling constants — the physics of the three channels

These three functions encode which interaction you're decoupling and how. This is the most physics-dense part, and it maps directly onto the "QMC Sign problem" section of your CLAUDE.local.md.

_hs_coupling_charge  — ALF/charge channel

Decouples $U(n-1)^2$ via a discrete imaginary field coupled to total density $n_\uparrow+n_\downarrow$:
$$e^{-\Delta\tau U (n-1)^2} = \tfrac12\sum_{\phi=\pm1} e^{ig\phi(n-1)}, \qquad \cos g = e^{-\Delta\tau U}.$$
Coupling $ig$ is pure imaginary, so $V = e^{ig\phi}$ sits on the unit circle (unitary). Valid for repulsive $U>0$. The unitarity of $V$ is exactly what the $B^*=B^{-1}$ argument needs.

_hs_coupling_spin_real — Hirsch real spin channel

The classic Hirsch decoupling of $U n_\uparrow n_\downarrow$ via a real field coupled to spin density $n_\uparrow - n_\downarrow$:
$$e^{-\Delta\tau U(n_\uparrow-\frac12)(n_\downarrow-\frac12)} = \tfrac12\sum_{\phi=\pm1} e^{\lambda\phi(n_\uparrow-n_\downarrow)}, \qquad \cosh\lambda = e^{\Delta\tau U/2}.$$
Coupling is real: $V_\uparrow = e^{+\lambda\phi}$, $V_\downarrow = e^{-\lambda\phi}$ — the opposite-sign [+λ, −λ] array. This is the channel your decorated-graphene model should use: with a real $h_K$, complex-conjugating the up-sector $B$-matrix gives exactly the down-sector one, so $\det M = |\det M_\uparrow|^2 \ge 0$. The docstring is explicit that this is guaranteed for real/bipartite $h_K$ but not for complex $h_K$ (kagome's flux).

_hs_coupling_spin_imag — imaginary spin channel

Couples an imaginary field to $n_\uparrow-n_\downarrow$, which decouples a ferromagnetic/attractive interaction $U_{\text{spin}}(n_\uparrow-n_\downarrow)^2$, i.e. effective $U_{\text{eff}} = -2U_{\text{spin}} < 0$:
$$\cos g_s = e^{-\Delta\tau U_{\text{spin}}}.$$
The key property, and why this channel exists in the file: because the field couples to $\sigma_z$-like spin density with an imaginary constant, $K$ (the relevant anti-unitary) commutes with every $B_l$ — $KB_lK^{-1}=B_l$ — rather than mapping $\phi\to-\phi$. That gives true Wu–Zhang / Zhang T-invariant sign-freedom for all $L_{\text{trot}}$, with no reliance on spin factorization. It's the escape hatch for complex-$h_K$ models like kagome where charge/spin_real develop a sign problem at large $L_{\text{trot}}$ — at the cost of simulating an attractive interaction instead of a repulsive one.

To add a new model: implement a function returning a ModelSpec, i.e.
a kinetic matrix h_K and a list of HSSite objects.  The DQMC engine
(compute_weight, flat_sample) is model-agnostic.

---
5. Model builders

Kagome (lines 321–455)

- _build_HK_kagome builds a $6L_1^2$-dimensional $h_K$ where each unit cell has 3 orbitals × 2 spins = 6 indices (i1u..i3u, i1d..i3d), matching the ALF MottoMotto Ham_Hop exactly. The NN hopping is purely imaginary ($\pm it$, opposite sign for up/down — the $3\pi/2$ flux you described), so $h_K^* = -h_K$. That's the anti-Hermitian-conjugate condition (not bipartiteness) that makes the symmetric $B$-matrix satisfy $B^*=B^{-1}$. The t2 block adds the imaginary $\sigma_x$ NNN-1 bonds and is skipped when t2=0.
- Line 416–418 verifies $h_K^* = -h_K$ numerically before proceeding (a Frobenius-norm residual check) — a nice guardrail that the constructed matrix has the property the sign argument assumes.
- The three make_site closures (lines 420–448) implement the three channels; note the _g=g default-argument trick to capture the coupling by value in each lambda (avoiding Python's late-binding closure gotcha — a general Python idiom, not physics).
- hs_sites (lines 450–451) pairs up/down indices I*6+alp and I*6+alp+3 for each cell and orbital — one HS site per physical Hubbard site.

Because kagome's $h_K$ is complex, charge and spin_real are only sign-free at single-slice / small $L_{\text{trot}}$; the honest route to all-$L_{\text{trot}}$ sign-freedom is spin_imag (attractive), as the kagome_nnn_model docstring notes.

Decorated graphene (lines 458–553) — your active model

- _build_HK_decorated_graphene builds a $3L_1^2$ one-spin matrix: 3 real A–B honeycomb bonds (amplitude $-t$) and one on-site A–X hybridization (amplitude $-V$). B and X never couple, so X is a pendant vertex — it can't sit on any cycle, so the graph stays bipartite with coloring ${A}$ vs ${B,X}$. The matrix is real symmetric ($h_K^* = h_K$), the opposite of kagome.
- decorated_graphene_model first checks symmetry (line 513–515), then stacks the one-spin matrix into a block-diagonal two-spin matrix diag(h1, h1) (line 517–518). This is the important structural difference from kagome: here the spin doubling is explicit in the engine's single-particle space (indices $0..N_1-1$ = up, $N_1..2N_1-1$ = down), whereas kagome interleaves spin inside the 6-orbital cell. Correspondingly the HS sites pair i with i+N1 (line 550).
- With real $h_K$, spin_real is the natural channel and is expected sign-free by the plain factorization argument — exactly the claim you want this script to verify empirically (goal 1 in your CLAUDE.local.md). Running it and getting <sign> = 1, im_frac ~ 0, neg_frac = 0 is the numerical confirmation that the SU(2) $|\det M_\uparrow|^2$ argument holds without needing Zhang's theorem.

Square (lines 556–592)

A reference/sanity model: standard bipartite square-lattice Hubbard, spins stacked diag(hk1, hk1), charge-channel HS with the Hirsch $\lambda = \arccos(e^{-\Delta\tau U/2})$. It's the known-sign-free baseline you'd use to confirm the engine itself is correct before trusting its verdict on a new model.

---
6. CLI and main (lines 599–645)

parse_args exposes model choice, channel, sizes (L1 for kagome/decorated, L for square), couplings (t, t2, V, U), beta, dtau, sample count, and seed. main:
1. Seeds a NumPy Generator (reproducible via --seed).
2. Computes Ltrot = round(beta/dtau).
3. Dispatches to the matching model builder.
4. Runs flat_sample and prints the report.

So a run like
python3 dqmc_flat_sample.py --model decorated_graphene --channel spin_real \
        --L1 3 --V 1.4 --U 4 --beta 2 --dtau 0.1
builds the stacked real $h_K$, the Hirsch spin-real HS sites, draws 500 uniform field configs over $L_{\text{trot}}=20$ slices, and tells you whether any weight went negative or complex.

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
