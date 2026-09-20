# DecoratedGraphene — observables and analysis guide

Model: honeycomb A,B + impurity orbital X on top of A (arXiv:2503.03700,
"Hybridization control of flat bands"). `N_FL = 1`, `N_SUN = 2` (spin carried as
an SU(N) colour), local Hubbard U on all three orbitals, real hopping throughout.
Orbital index: **0 = A, 1 = B, 2 = X**.

See `Hamiltonian_DecoratedGraphene_smod.F90` for the Hamiltonian itself. This file
covers how to read the output; `DecoratedGraphene_analysis.py` implements all of
it, and `DecoratedGraphene_meanfield.py` produces the baselines it is compared to.

---

## 1. Dataset layout and normalisations

**The correlators are stored in MOMENTUM space.** `Print_bin_Latt`
(`observables_mod.F90:449-455, 554`) applies `Fourier_R_to_K` *before* writing,
so the length-`N_cell` axis of any `*_eq/obser` is the **k index in `Latt%listk`
order**, not a real-space displacement. The transform is `X_k = sum_r exp(-ikr)
X_r` with no prefactor, so the on-site value is recovered as `(1/N_cell) sum_k`.
This is worth stating loudly because reading the axis as `imj` gives answers only
a few percent off — close enough to look plausible, wrong enough to matter.
(Earlier versions of this file had it as `imj`; that was wrong.)

| quantity | dataset in `data.h5` | conversion |
|---|---|---|
| `D_a` = <n_up n_dn> on orbital a | `Docc_orb_scal/obser[:,a,0]` | as-is |
| `<n_a>` | `Den_eq/back[:,a,0]` | **x2** |
| `<n_a n_b>(k)` | `Den_eq/obser[:,a,b,0,ik,0]` | **x2** |
| `<S_a . S_b>(k)` | `SpinZ_eq/obser[:,a,b,0,ik,0]` | **x3/2** |

Shapes: scalars `(nbin, ncomp, 2)`, correlators `(nbin, norb, norb, ntau,
N_cell, 2)`, `sign` is real `(nbin,)` with no complex axis. The trailing axis of
the rest is (real, imag). Divide by the matching `*/sign` in general (exactly 1
for this sign-free model).

All four factors are verified at runtime by the sum rule in §2 and the charge
identity in §5 — both close to 8 digits on real output.

`Latt%listk` is **not** written to the file, so `k = 0` has to be located by
replaying `Make_lattice`'s Wigner-Seitz selection from the `lattice` group's
`a1`, `a2`, `L1`, `L2` attributes (`lattices_v3_mod.F90:246-271`).
`DecoratedGraphene_analysis.py:reconstruct_k` does this and asserts it recovers
exactly `N_cell` momenta with exactly one at the origin. Do **not** try to find
`k = 0` by taking the largest `S(k)`: that works only once the ferrimagnet is
well formed, and fails on precisely the hot runs where you would want a check.

`SpinZ` is the SU(N) `<S.S>` — the full rotationally invariant correlator,
orbital-resolved as a 3x3 matrix at every k. There is no separate SpinXY/SpinT
(equal by unbroken SU(2)). `Obs_Latt0` ("back") is filled only for `Den`, and is
deliberately empty for `Green` and `SpinZ` since `<S_z>` vanishes identically.

---

## 2. Sanity checks (run these first)

- `sign == 1` exactly.
- `Part == 3*L1^2` (half filling).
- The operator identity

      <S.S>_aa  ==  (3/4) ( <n_a> - 2 D_a )

  with the left side read as `(1/N_cell) sum_k`. This simultaneously checks the
  k-space convention, the `3/2` and `2` factors, and equilibration. On a
  production run it should close within error bars; a deviation that does *not*
  shrink bin over bin points at the storage convention rather than at warmup.

---

## 3. Check 1 — Mottness: `D_a` versus V

**<n_a> is pinned to exactly 1 on all three orbitals** by particle-hole symmetry
at half filling — PHS acts site-by-site, not just globally. So `Den`'s
per-orbital *background* carries no information, and it is a **null check**: it
cannot detect spontaneous PH breaking either (§5). Read the physics from the
double occupancy instead.

Because `<n_a> == 1`, the sum rule collapses to `<S.S>_aa = (3/4)(1 - 2 D_a)`:
local moment and double occupancy are the *same* measurement. So the whole of
"Mottness, if and where" is one plot:

> **D_A, D_B, D_X versus V**, at fixed U, on one axis.

`D = 0.25` is uncorrelated, `D -> 0` a fully formed moment; the orbital with the
lowest D owns the Mott moment. X is lowest at small V, B at large V, and the
crossing locates V\*.

**The crossing has a parameter-free prediction.** The flat band is `v(k) = (0, V,
-t xi(k))`, so its BZ-averaged weight splits between B and X as `V^2 :
t^2|xi|^2`, crossing at

> **V\* = 1.422**  (1.436 on an L1 = 4 mesh; 1.422 for every L1 >= 6)

The measured crossing sitting at this value **at U = 4t** — above the honeycomb
`U_c ~ 3.8t` — says the moment's real-space location is set by quantum geometry
and is *not* renormalised by correlations. That is a sharper statement than the
paper's own. Unrestricted HF, by contrast, predicts a shift upward with U
(1.422 -> 1.448 at U=1.6 -> 1.542 at U=4), so the comparison discriminates.

Two structural facts to check against, both exact:

- **The flat band has identically zero weight on A at every k and every V.** A
  never hosts the flat-band moment; `D_A` is set by the dispersive bands alone,
  and rises with V because V pushes them away from `E = 0` (at the Dirac points
  the A–X pair splits to `+/-V`).
- **`D_B + D_X` is near-constant in V.** The flat band's weight on B plus X sums
  to 1 at every k, so it contributes exactly one localised moment per cell at
  every V; the dispersive weight on B+X is likewise pinned to 1. The small drift
  is the same dispersive effect that lifts `D_A`.

---

## 4. Check 2 — magnetic order

The bipartition is **A | {B, X}** (X is a pendant on A; there are no B–X bonds),
so the sublattice imbalance is `N_B - N_A = N_cell` and Lieb fixes
`S = N_cell/2` for every `U > 0, V > 0`.

### Both order parameters live at k = 0

The two sublattices sit inside the *same unit cell* rather than being related by
a Bravais translation, so no wavevector distinguishes them: the alternation is an
**orbital sign vector**, and `Q = 0`.

| | | sign vector over (A, B, X) |
|---|---|---|
| `m_F^2` | uniform / ferro | `(+1, +1, +1)` |
| `m_S^2` | staggered / antiferro | `(-1, +1, +1)` |

```
S_ab(0) = (3/2) * SpinZ_eq/obser[:, a, b, 0, ik0, 0]
m_F^2   = sum_ab           S_ab(0) / N_cell
m_S^2   = sum_ab s_a s_b   S_ab(0) / N_cell
```

**Consequence: tracing `S(k)` over orbitals gives `m_F^2` and is completely blind
to `m_S^2`.** Hunting the BZ for a finite-Q peak to identify the antiferromagnetic
component finds nothing — the peak is at Gamma for both.

### `m_F` is a calibration, not a measurement

Lieb gives `<S_tot^2> = S(S+1)` with `S = N_cell/2`, hence **exactly**

```
m_F^2(L1) = 1/4 + 1/(2 N_cell)      0.28125 (L1=4)  0.26389 (L1=6)  0.25781 (L1=8)
```

for any U, V > 0. It carries no information about the model and is a
parameter-free check of the pipeline.

### Scaling: `Beta ~ L^2`, not `Beta ~ L`

A ferrimagnet's acoustic Goldstone branch is ferromagnetic-like, `omega ~ q^2`,
so the finite-size spin gap closes as `L^-2` and reaching the ground state needs
**`Beta ~ L^2`**. (An earlier version of this file prescribed `Beta ~ L`; that is
the antiferromagnet's scaling and is wrong here.) Expect `m_F^2` to sit *below*
the Lieb target at accessible Beta — that is the ladder not yet climbed, not a
failed check. `m_S^2` should converge faster, since the staggered channel is the
gapped optical magnon rather than the soft acoustic one, but that is expectation,
not theorem: verify with two or three Beta at one L1 before committing.

### The sign rule, and what `m_S - m_F` means

Positive within a sublattice, negative between, **at every displacement
separately** (not just in the k = 0 sum) — a few hundred nearly free checks after
an inverse transform to real space:

```
        A       B       X
  A     +       -       -
  B     -       +       +
  X     -       +       +
```

Two non-obvious entries: **B–X is *within* a sublattice** (so positive), and
**A–X is *between* them** (so negative) even though X sits on the same physical
site as A. Also `S_AA(r != 0) > 0`: the minority sublattice is ferromagnetically
ordered with itself.

`m(Q) > m(0)` is not independent of this — it follows identically:

```
m_S^2 - m_F^2 = -(4/N_cell) [ S_AB(0) + S_AX(0) ]
```

and in the broken-symmetry picture `m_F = m_B + m_X - |m_A| = 1/2` (pinned by
Lieb) while `m_S = 1/2 + 2|m_A|`. So **`m_S - m_F = 2|m_A|`** measures the A
moment, the part of the magnetism *not* fixed by the counting. Since `D_A` rises
with V, `m_S` should fall monotonically toward `m_F = 1/2` at U = 4, and be
non-monotonic (peaking near V ~ 1) at U = 1.6 — another discriminator.

Note `m_F` and `m_S` are both blind to the B/X split, so **§3 and §4 measure
genuinely independent things**: neither should show the other's feature, and
`m_S(V)` should have no structure at V\*.

---

## 5. Check 3 — charge sector and spontaneous PH breaking

The Lieb lattice has the same 1:2 sublattice imbalance and the same flat band,
and is reported to be unstable toward other fillings. Our model has an *extra*
channel it lacks: B and X are inequivalent, so B<->X charge transfer is PH-odd,
particle-conserving, and breaks no lattice symmetry. Worth checking.

The connected k = 0 charge correlator (`ana_mod.F90:1128` — the stored
correlator is unsubtracted, the background entering only at q = 0):

```
S^c_ab = 2*Den_eq/obser[:,a,b,0,ik0,0] - N_cell * <n_a> * <n_b>
kappa  = (Beta/3) * sum_ab S^c_ab                       compressibility
PH-odd order parameters: sum_ab s_a s_b S^c_ab / N_cell
         s = (0,+1,-1)  B<->X        s = (+2,-1,-1)  A<->{B,X}
```

Self-calibration: `<n_a n_a> - 1 == 2 D_a` exactly (since `<n_a> = 1` and
`n_sigma^2 = n_sigma`). This fixes the Den correlator factor; if the ratio is not
1, `kappa` is wrong by that factor.

Read the **L1 dependence**, not the value: these are structure factors and are
nonzero at finite size with no order at all. Short-range correlations give a
finite sum over r and hence a quantity falling like `1/N_cell`; convergence to a
nonzero constant is the signal. `kappa -> 0` as Beta grows is an incompressible
insulator; growth is phase separation.

Mean field says the PH-symmetric solution is stable (seeded disproportionation
decays to zero at U = 1.6, 4 and 8), and there is a reason: **the ferrimagnetism
preempts the charge instability by gapping the flat band**, removing the
delta-function DOS that drives any flat-band instability. That also predicts the
risk is largest *above* T\*, where the magnetism has not formed. But HF cannot
represent phase separation at all, so this measurement is the one that decides.

---

## 6. The payoff — charge gap (needs `Ltau = 1`)

**Use L1 divisible by 3.** At small V the gap lives near the Dirac points, and an
`L1` not divisible by 3 has no Dirac point in its mesh: at U = 1.6, V = 0.5 the
L1 = 4 mesh gives 1.164 against L1 = 6's 0.332 — a **factor 3.5** — and L1 = 8
gives 0.627, still ~2x off. It is divisibility, not size: L1 = 6, 9 and 12 all
agree with each other and with a dense mesh, while 4 and 8 do not. `L1 = 6` and
`12` are both divisible by 3 *and* even. Equal-time quantities (§3–§5) are
unaffected.

**What is being tested.** Single-site *paramagnetic* DMFT predicts X-Mott ->
intermediate METAL -> B-Mott, the metal forced because two paramagnetic Mott
insulators labelled by where the moment sits cannot interpolate without a gap
closing. That invariant exists only in the paramagnetic sector:

- At half filling the paramagnet has 1.5 electrons per spin per cell — a
  half-filled band — so it *must* be a Mott insulator, labelled by its moment.
- Lieb's `S = N_cell/2` means `n_up = 2, n_dn = 1`: **both spin channels at
  integer filling.** A gapped ferrimagnetic insulator is then compatible with the
  counting at every V, gapped by exchange splitting rather than by Mottness, with
  no moment-position label and hence no obstruction.

Lieb additionally pins `m_F = 1/2` for all U, V > 0, so there is no
symmetry-restoring transition anywhere on the V axis to hide a gap closing
behind. **The necessity of the gap closing is therefore lifted** — but Lieb says
nothing about the charge gap itself, so whether it *actually* stays open is the
measurement.

HF baseline (`DecoratedGraphene_meanfield.py`): the U = 0 charge gap is **zero at
every V** (the flat band sits at `E_F`), so there is no non-interacting insulator
to be obstructed and every gap is exchange-generated — one mechanism across the
whole axis. The HF gap never closes for V > 0 and *peaks* near V\*, exactly where
DMFT places its metal.

Discriminator:

| outcome | reading |
|---|---|
| gap open across V\* | necessity lifted *and* not realised — strongest result |
| gap closes at a single point | obstruction survived the ordering |
| gap closes over a *range* | DMFT's metal is real |

Fine V resolution is only needed in 1.3–1.6, which is why §3 locates V\* first.

---

## 7. Choosing run parameters

**Temperature is the trap.** Mean-field ordering brackets (`m_B` finite at the
first T, gone by the second), from `DecoratedGraphene_meanfield.py` §3:

| U | V = 0.5 | V = 1.42 | V = 2.0 |
|---|---|---|---|
| 1.6 | 0.30 – 0.40 | **0.20 – 0.30** | 0.20 – 0.30 |
| 4.0 | 0.80 – 1.00 | **0.80 – 1.00** | 0.65 – 0.80 |

The true crossover `T*` sits a factor 2–4 *below* these: HF counts the mean field
but not the fluctuations that destroy it. (And Mermin-Wagner forbids true LRO at
any `T > 0` in 2D, so all of §4 is a `T -> 0` statement; what survives at `T < T*`
is a correlation length long enough that the electrons see a locally ordered
environment.)

At `Beta = 5`, i.e. **T = 0.2**:

- **U = 4** is well inside the ordered side of its bracket — the Green functions
  know about the order. But at U = 4 the honeycomb sector is already above its own
  `U_c ~ 3.8`, so both ends of the V axis are gapped by ordinary Mott physics
  regardless of the flat band: the charge-gap test passes for the wrong reason
  and proves little.
- **U = 1.6** (the paper's value) is the sharp test — nothing gaps the A–B sector
  except flat-band magnetism — but T = 0.2 sits exactly at the **lower edge** of
  its bracket, hence above `T*`. Such a run lands in the local-moment paramagnet,
  which is where DMFT is at its *best*, and would reproduce the DMFT picture for
  purely thermal reasons.

**So the primary target is U = 1.6, L1 = 6, Beta >= 20**, with the existing
U = 4, Beta = 5 set kept as a reference. Note there is no sharp "DMFT picture" to
recover at high T either: at `T > 0` in 2D nothing is forced to close, so above
`T*` one sees a dip in `Delta_c` near V\* bounded by no transition at all.

---

## 8. Why there is no T = 0 projector option

`Beta ~ L^2` is the only route to the ground state here: the projector cannot be
made sign-free at this filling *by any trial wave function*. The occupied
subspace would have to be isotropic for a form of signature `(L^2, 2L^2)`, whose
maximal isotropic dimension is `L^2`, while half filling needs `3L^2/2`. The
obstruction is exactly the sublattice imbalance that gives Lieb's theorem, so the
projector sign problem is the dual of the ferrimagnetism. Full argument in
`README_WORKFLOW.md` section 5.
