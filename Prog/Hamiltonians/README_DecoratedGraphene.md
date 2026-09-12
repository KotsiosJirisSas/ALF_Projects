# DecoratedGraphene — observables and analysis guide

Model: honeycomb A,B + impurity orbital X on top of A (arXiv:2503.03700,
"Hybridization control of flat bands"). `N_FL = 1`, `N_SUN = 2` (spin carried as
an SU(N) colour), local Hubbard U on all three orbitals, real hopping throughout.
Orbital index: **0 = A, 1 = B, 2 = X**.

See `Hamiltonian_DecoratedGraphene_smod.F90` for the Hamiltonian itself; this file
covers only how to read the output.

## 1. Dataset layout and normalisations

Verified against exact free-fermion diagonalisation at `L1 = 3` and `L1 = 4`
(size-independent), and by the operator identity in §2.

| quantity | dataset in `data.h5` | conversion |
|---|---|---|
| `D_a` = <n_up n_dn> on orbital a | `Docc_orb_scal/obser[:,a,0]` | as-is |
| `<n_a>` | `Den_eq/back[:,a,0]` | **x2** (stored value is the per-colour density) |
| `<S_a(r).S_b(0)>` | `SpinZ_eq/obser[:,a,b,0,imj,0]` | **x3/2** |

Shapes: scalars `(nbin, ncomp, 2)`, correlators `(nbin, norb, norb, nt, N_cell, 2)`;
the trailing axis is (real, imag). Divide by the matching `*/sign` dataset in
general (it is exactly 1 for this sign-free model).

`SpinZ` is the SU(N) `<S.S>` — the full rotationally invariant correlator, already
orbital-resolved as a 3x3 matrix for every Bravais displacement `imj`. There is no
separate SpinXY/SpinT: they are equal by unbroken SU(2). `Obs_Latt0` ("back") is
filled only for `Den`; it is deliberately empty for `Green` and `SpinZ`, since
<S_z> is identically zero under unbroken SU(2).

## 2. Sanity checks (run these first)

- `sign == 1` exactly.
- `Part == 3*L1^2` (half filling).
- The operator identity

      <S.S>_aa(imj=0)  ==  (3/4) ( <n_a> - 2 D_a )

  This closes to ~1e-16 at U = 0. In a short interacting run it may close only to
  ~1%, with the deviation shrinking bin-over-bin (warmup contamination in the
  early bins is the likely cause; not chased down). On a production run it should
  close within error bars — so it doubles as a free equilibration diagnostic.

## 3. Check 1 — Mottness: `D_a` versus V

**<n_a> is pinned to exactly 1 on all three orbitals** by particle-hole symmetry
at half filling — PHS acts site-by-site, not just globally (confirmed: `back` =
0.5000 for A, B and X alike, at both U = 0 and U = 4). So `Den`'s per-orbital
density carries **no** information here, and the X -> B charge/moment migration is
NOT visible in it. Read it from the double occupancy instead.

Because <n_a> == 1, the sum rule collapses to `<S.S>_aa = (3/4)(1 - 2 D_a)`: the
local moment and the double occupancy are the *same* measurement, not two
independent ones. The whole of "Mottness, if and where" is therefore one plot:

> **D_A, D_B, D_X versus V**, at fixed U, on one axis.

`D = 0.25` is uncorrelated; `D -> 0` is a fully formed local moment. The orbital
with the lowest D owns the Mott moment. Expect X lowest at small V and B lowest at
large V; the crossing locates V*. That crossing IS the paper's real-space moment
swapover. It needs no `Ltau`, no k-space and no finite-size scaling, so it is the
cheapest decisive measurement available — run it first.

## 4. Check 2 — magnetic order: orbital-resolved S(q=0)

    S_ab(0)  = (3/2) * sum_imj SpinZ_eq/obser[:,a,b,0,imj,0]
    m2_ferri = sum_ab s_a s_b S_ab(0) / N_cell,     s = (-1, +1, +1)

(A anti-aligned to B and X.) Two things to read off:

- **The 3x3 matrix identifies the ordering pattern** before any scaling:
  `S_AB, S_AX < 0` and `S_BX > 0` is the Lieb ferrimagnet, and rules out a
  cell-doubling Neel state by inspection.
- **The diagonal `S_aa(0)` says where the ordered moment sits** — the k = 0
  counterpart of §3, and it should track it.

For "if", extrapolate to T = 0: Mermin-Wagner forbids finite-T LRO in 2D, so use
the beta ~ L ladder (L1 = 8, 10, 12) and extrapolate `m2_ferri` against 1/L.
Verify the `1/N_cell` normalisation empirically — it is correct only if `m2`
converges rather than drifts with L.

Temper expectations: Lieb's theorem fixes the total spin at `S = N_cell/2` for ANY
U, V > 0, so this check is not really testing whether order exists — it confirms
the pattern and measures how the ordered weight redistributes with V. The genuine
surprise would be a failure to converge to a finite value.

## 5. The payoff — charge gap (needs `Ltau = 1`)

The DMFT critique lives here. Extract the charge gap `Delta_c` from the long-tau
exponential decay of the time-displaced Green function, as a function of V.

DMFT predicts X-Mott insulator -> intermediate METAL -> B-Mott insulator, the
metal being forced because the two insulators are topologically distinct (the
Wannier centre switches). If `Delta_c` stays open across V*, DQMC has replaced
that metal with a ferrimagnetic insulator; the open question is then whether the
metal survives as a single gap-closing point at V*.

This is the expensive measurement, which is why it comes last: §3 and §4 locate
V* cheaply, so fine V-resolution on the charge gap is only needed near it.
