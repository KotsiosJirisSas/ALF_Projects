#!/usr/bin/env python3
"""
Decorated graphene non-interacting band structure (arXiv:2503.03700,
"Hybridization control of flat bands").

Honeycomb A,B sublattices + impurity orbital X coincident with A.
3 bands total, each doubly spin-degenerate (kinetic term is spin-independent).

Lattice (same triangular Bravais lattice as the MottoMotto/kagome model):
  a1 = (0, 1),  a2 = (sqrt(3)/2, -1/2)
  r_A = (0, 0),  r_X = r_A,  r_B = r_A + (a1 - a2)/3

Bloch Hamiltonian, basis (A, B, X):
  h(k) = [[0, xi(k), V], [xi(k)^*, 0, 0], [V, 0, 0]]
  xi(k) = t * sum_delta exp(i k.delta), delta = the 3 A->B NN bond vectors

Checks run automatically:
  1. Hermiticity of h(k) at each k
  2. Spectrum symmetric about 0 (exact chiral symmetry: Gamma = diag(1,-1,-1)
     anticommutes with h(k), since X couples only to A, never to B)
"""

import numpy as np
import matplotlib.pyplot as plt
from numpy.linalg import eigh

# ------------------------------------------------------------------
# Lattice geometry
# ------------------------------------------------------------------
a1 = np.array([0.0, 1.0])
a2 = np.array([np.sqrt(3) / 2, -0.5])

# Reciprocal vectors satisfying a_i . b_j = 2*pi * delta_ij
A_cell = a1[0] * a2[1] - a1[1] * a2[0]          # = -sqrt(3)/2
b1 = (2 * np.pi / A_cell) * np.array([ a2[1], -a2[0]])
b2 = (2 * np.pi / A_cell) * np.array([-a1[1],  a1[0]])

for i, ai in enumerate([a1, a2]):
    for j, bj in enumerate([b1, b2]):
        dot = np.dot(ai, bj)
        expected = 2 * np.pi if i == j else 0.0
        assert abs(dot - expected) < 1e-12, f"a{i+1}.b{j+1} = {dot}, expected {expected}"

# Honeycomb A->B nearest-neighbor bond vectors: threefold (C3) symmetric,
# equal length 1/sqrt(3), sum to zero.
delta1 = (a1 - a2) / 3
delta2 = (a1 + 2 * a2) / 3
delta3 = -(2 * a1 + a2) / 3
deltas = [delta1, delta2, delta3]
for d in deltas:
    assert abs(np.linalg.norm(d) - 1 / np.sqrt(3)) < 1e-12


# ------------------------------------------------------------------
# Bloch Hamiltonian h(k), basis (A, B, X), 3x3
# ------------------------------------------------------------------
def H_bloch(k, t=1.0, V=0.0):
    xi = t * sum(np.exp(1j * np.dot(k, d)) for d in deltas)
    H = np.array([
        [0.0,          xi,  V],
        [np.conj(xi), 0.0, 0.0],
        [V,           0.0, 0.0],
    ], dtype=complex)
    return H


def check_hermitian(H, k):
    assert np.allclose(H, H.conj().T), f"H(k) not Hermitian at k={k}"


# ------------------------------------------------------------------
# High-symmetry k-path: Gamma -> M -> K -> Gamma
# ------------------------------------------------------------------
Gamma = np.zeros(2)
M = b2 / 2                # midpoint of BZ edge
K = (b1 + b2) / 3         # BZ corner

Nk = 300
seg1 = np.linspace(Gamma, M, Nk, endpoint=False)
seg2 = np.linspace(M, K, Nk, endpoint=False)
seg3 = np.linspace(K, Gamma, Nk, endpoint=True)
kpath = np.vstack([seg1, seg2, seg3])
tick_idx = [0, Nk, 2 * Nk, 3 * Nk]
tick_labels = [r'$\Gamma$', 'M', 'K', r'$\Gamma$']

Vs = [0.0, 0.5, 1.4, 3.0]

fig, axes = plt.subplots(1, len(Vs), figsize=(4 * len(Vs), 4.2), sharey=True)

max_asym_overall = 0.0
for ax, V in zip(axes, Vs):
    bands = np.empty((len(kpath), 3))
    for ik, k in enumerate(kpath):
        H = H_bloch(k, t=1.0, V=V)
        check_hermitian(H, k)
        bands[ik] = eigh(H)[0]

    for n in range(3):
        ax.plot(bands[:, n], color='C0', lw=1.5)

    ax.axhline(0.0, color='gray', lw=0.6, ls='--')
    ax.set_xticks(tick_idx)
    ax.set_xticklabels(tick_labels)
    ax.set_xlim(0, 3 * Nk)
    ax.set_title(f'V/t = {V}')

    # Particle-hole / chiral symmetry check: sorted eigenvalues (ascending)
    # should satisfy E_i(k) = -E_{2-i}(k) for every k.
    asym = np.max(np.abs(bands + bands[:, ::-1]))
    max_asym_overall = max(max_asym_overall, asym)
    print(f"V/t = {V:>4}: max |E_i(k) + E_(N-1-i)(k)| over k-path = {asym:.3e}")

axes[0].set_ylabel('E / t')
fig.suptitle('Decorated graphene: non-interacting bands along ' + r'$\Gamma \to M \to K \to \Gamma$')
plt.tight_layout()
outpath = 'DecoratedGraphene_bands.png'
plt.savefig(outpath, dpi=150)
print(f"\nSaved {outpath}")
print(f"Overall max particle-hole asymmetry across all V and k: {max_asym_overall:.3e}")
print("=> spectrum is symmetric about 0 to floating-point precision, for every V (exact chiral symmetry)")
