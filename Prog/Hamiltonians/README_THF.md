# THF31 / THF42 — fragile flat-band models for the THF/DMFT-basis benchmark

Two Hamiltonians, written in the style of `Hamiltonian_Hubbard_Plain_Vanilla_smod.F90`.
The physics, conventions and Python cross-checks are in the THF_AND_DMFT project
(`Overleaf/supplement_bare.tex`, `code/model.py`, `code/alf_bench/`).

| ham_name | model | orbitals per cell (no = 1..Norb) | bands |
|---|---|---|---|
| `THF31` | Model I, "3+1" | a0, a1, a2 \| b0 | 2 flat + 2 remote |
| `THF42` | Model II, "4+2" | a0, a1, a2, a3 \| b0, b1 | 2 flat + 4 remote |

THF42 is THF31 with two orbitals (a3, b1 at the corner) and five bonds added. Everything else is identical.

## Hamiltonian
* **Hopping** is A–B only and real, with `Ham_Td`, `Ham_Tp` (λ = t_p/t_d) and, for THF42, `Ham_Tr` and `Ham_T3`.
  The bond list in `Set_bonds` Fourier-transforms exactly to h(k) of `code/model.py`; this is checked by
  `code/alf_bench/thf_lattice.py`.
* **Interaction**: H_V = Σ_i U/2 (n_i−1)² + Σ_R U_c1a/2 Q_1a² + Σ_R U_c1b/2 Q_1b², with Q = Σ_s w_s (n_s − 1).
  - cluster@1a: weight 1 on every corner orbital (a0; THF42 also a3 and b1), ½ on the four p lobes around the corner.
  - cluster@1b: weight 1 on b0, ½ on the four p lobes around the plaquette.

  Each square is decoupled in the charge channel with a discrete (type 2) field and imaginary coupling
  (Golor & Wessel, PRB 92, 195154). N_FL = 1, N_SUN = 2.
* **Sign-free** at `Ham_chem = 0` for all U ≥ 0, by bipartite particle–hole symmetry. Measured ⟨sign⟩ = 1 exactly.
* **Finite temperature only.** `Projector = .T.` is refused, because a half-filled trial determinant is ill defined
  for an exactly flat band (see the notes in the DecoratedGraphene Hamiltonian).
* `Op_T` is one dense matrix built from the bond list. Bonds landing on the same pair of sites *add*, so lattices
  smaller than 2×2 are valid; they are used only for ED tests. Use L1, L2 ≥ 2 for physics.

## Observables
* **Scalars:**
  - `Kin` = ⟨H_0⟩
  - `Pot` = ⟨H_V⟩ (exactly as written above, constants included)
  - `Ener` = Kin + Pot
  - `Part` = ⟨N⟩
  - `Pot_parts` = (on-site, cluster@1a, cluster@1b)
  - `Docc_orb` = ⟨n_↑ n_↓⟩ per orbital, averaged over cells

  Note U/2 (n−1)² = U (n_↑−½)(n_↓−½) + U/4 = U n_↑n_↓ − U/2 (n−1). The on-site part of `Pot` therefore
  equals the vanilla U Σ⟨n_↑n_↓⟩ whenever ⟨N⟩ = Ndim (half filling).
* **Equal time** (and time-displaced if `Ltau = 1`): orbital-resolved `Green`, `SpinZ` (= SU(2) spin, N_SUN = 2)
  and `Den`, via `Predefined_Obs`. The normalisation factors are those of `README_DecoratedGraphene.md`
  (same routines, N_SUN = 2). The correlators are stored in k space.
* **Time displaced `SigmaG`** (with `Ltau = 1`) is the equation-of-motion ("F") estimator of the self-energy.
  - Definition: with Γ_I = [c_I, H_V], one has Σ(iν) G(iν) = 𝓕(iν), where 𝓕(τ) = −⟨T Γ_I(τ) c†_J(0)⟩.
  - Per field configuration Wick's theorem gives 𝓕 = M G exactly, with
    M_IJ = δ_IJ [Σ_L V_IL (n̄_L − 1) + V_II/2] − V_IJ ρ_IJ, ρ = 1 − GTT and n̄ = N_SUN ρ_LL.
    V_IJ = Ham_U δ_IJ + Σ_clusters U_c w_I w_J.
  - Stored as `SigmaG = M·GT0`, in the convention of `Green` (which stores GT0 = −G). So, orbital matrices at each k:
    Σ(k,iν) = SigmaG(k,iν) · Green(k,iν)⁻¹.
  - Σ_HF = ⟨M⟩. Fourier-transform both quantities to Matsubara frequencies with the same quadrature.
  - Exact check, with no statistics, on any run: `code/alf_bench/sigmag_selfcheck.py`. It tests
    SigmaG(0) + SigmaG(β) = M[1 − Green(0)], which holds per configuration. It holds to ≤ 3·10⁻¹⁴ on THF31 2×1, THF42 1×1 and THF42 2×2.
  - Derivation and ED check of the identity: the THF_AND_DMFT notes ("Estimator for THF31/THF42") and
    `code/alf_bench/f_estimator_check.py`.
  - Still to do: validation of Σ against ED on small clusters at small β.

## Templates and validation
* Parameter templates: `Scripts_and_Parameters_files/Start_THF31`, `Start_THF42`.
* Validation: `python3 code/alf_bench/bench.py THF31` (or `THF42`) runs:
  - U = 0 on 4×4 and 6×6. This is exact: one dense Op_T and no fields, so there is no Trotter or statistical error.
  - U > 0 (on-site U; U + both clusters; the atomic limit) against full ED on 2×1 (THF31) or 1×1 (THF42),
    at three values of Dtau.

## Validation results (14 Nov 2026)
* **U = 0:** 4×4 and 6×6 (both models) agree with the exact free-fermion values to ≤ 2·10⁻¹².
* **U > 0 against ED:** β = 2, U = 2, U_c1a = 1, U_c1b = 0.5, Δτ = 0.025, 4 independent chains each. THF31 runs on 2×1, THF42 on 1×1.
  Pot, Ener and Kin agree within 0.0–1.5σ; the worst of about 40 numbers is 2.6σ. ⟨sign⟩ = 1 exactly in every run.
* **Trotter error** in Kin is ≈ 0.015 at Δτ = 0.1, 0.004 at 0.05 and 0.002 at 0.025 (∝ Δτ², `Symm = .T.`).

## Known issue: sampling in the localized limit
With charge decoupling (imaginary fields), the atomic limit (no hopping) samples much worse than the hopping cases.
On 2×2 (no merged cluster sites) Pot = 1.33 ± 0.08 against exact 1.41: consistent, but with a relative error about 30× larger.
On 2×1 one cluster term sits 3.9σ off. The local-moment regime of interest may be similarly affected. Before production:
* run several independent chains and quote the chain-to-chain scatter;
* monitor it as U/t grows and T falls;
* if it degrades, test global or Langevin updates, or an M_z decoupling of the on-site U (N_FL = 2, still sign-free) that keeps the charge decoupling only for the cluster terms.
