!  Copyright (C) 2024 The ALF project
!
!     The ALF project is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!     The ALF project is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more details.
!
!     Under Section 7 of GPL version 3 we require you to fulfill the following
!     additional terms: attribution back to the original authors if you have
!     benefitted from this program.

!--------------------------------------------------------------------
!> @brief
!> DecoratedGraphene model (arXiv:2503.03700, "Hybridization control of
!> flat bands"): honeycomb A,B sublattices plus an impurity orbital X
!> coincident with A, real hopping throughout, local Hubbard U on all
!> three orbitals. Spin is a genuine SU(2) symmetry here (kinetic term
!> is spin-independent), so spin is carried as an SU(N) COLOR index:
!> N_FL=1, N_SUN=2. The single stored flavor block represents both spins
!> (M_up = M_dn exactly, per auxiliary-field configuration), so the
!> fermion weight is det(M)^N_SUN = det(M)^2 -- a manifest square, which
!> IS the |M_up|^2 >= 0 factorizability / sign-free argument of
!> CLAUDE.local.md realized structurally (no Zhang T-invariance needed).
!> Contrast MottoMotto/kagome (spin baked into a 6-orbital cell because
!> its NNN term breaks up/down equivalence), and contrast an M_z
!> (spin-channel) decoupling, which would need N_FL=2 (up/down as
!> inequivalent flavors). Here the density-channel HS field couples
!> symmetrically to both spins, so N_SUN=2 is the natural, efficient
!> (half the propagated matrices) and manifestly sign-free choice.
!>
!> Lattice: triangular Bravais lattice, a_1=(0,1), a_2=(sqrt(3)/2,-1/2)
!> (same as MottoMotto). Three spatial orbitals per unit cell:
!>   r_A = (0,0),  r_B = a_1/3 + 2*a_2/3 = (1/sqrt(3), 0),  r_X = r_A
!> (r_B is the representative of the honeycomb B sublattice that sits
!> inside the a1,a2 parallelogram; Ham_Hop's other two A-B bonds reach
!> cells I-a2 and I-a1-a2 to match this choice.)
!> Orbital indexing within unit cell I (1-indexed): 1=A, 2=B, 3=X.
!> Flat site index: (I-1)*3 + orbital.
!>
!> Kinetic term (real, spin-diagonal; identical for both flavors):
!>   H_kin = -Ham_T * sum_{<A,B>} (c^dag_A c_B + h.c.)
!>           -Ham_Vhyb * sum_A (c^dag_A c_X + h.c.)
!> A couples to B (3 honeycomb NN bonds) and to X (on-site, same cell);
!> B and X never couple directly, so the lattice graph stays bipartite
!> (colors {A} vs {B,X}, since X is a pendant vertex, never in a cycle).
!> This bipartite + real-hopping structure is why the charge-channel HS
!> decoupling below is expected to be sign-free by the ordinary
!> SU(2)/bipartite factorization argument -- Zhang's T-invariance
!> theorem is not needed here (see CLAUDE.local.md "QMC Sign problem").
!>
!> Interaction: local Hubbard U, equal on A, B, X, charge (density)
!> channel via ALF's standard Predefined_Int_U_SUN: discrete HS field
!> with coupling g = sqrt(-Dtau*U/(N_FL*N_SUN)), i.e. purely imaginary
!> ~ i*sqrt(dtau*U) for repulsive U, coupling to (n - 1/2) per flavor.
!--------------------------------------------------------------------

    submodule (Hamiltonian_main) ham_DecoratedGraphene_smod

      Use Operator_mod
      Use WaveFunction_mod
      Use Lattices_v3
      Use MyMats
      Use Random_Wrap
      Use Files_mod
      Use Matrix
      Use Observables
      Use Fields_mod
      Use Predefined_Hoppings

      Implicit none

      type, extends(ham_base) :: ham_DecoratedGraphene
      contains
        procedure, nopass :: Ham_Set
        procedure, nopass :: Ham_Trial
        procedure, nopass :: Alloc_obs
        procedure, nopass :: Obser
        procedure, nopass :: ObserT
        procedure, nopass :: S0
#ifdef HDF5
        procedure, nopass :: write_parameters_hdf5
#endif
      end type ham_DecoratedGraphene

      !#PARAMETERS START# VAR_lattice
      Character (len=64) :: Model = 'DecoratedGraphene'  ! Value irrelevant
      Integer            :: L1 = 4                       ! LxL unit cells (any L1 is fine in finite-T; even required only for Projector, see Ham_Set)
      !#PARAMETERS END#

      !#PARAMETERS START# VAR_DecoratedGraphene
      Real (Kind=Kind(0.d0)) :: Ham_T     = 1.d0   ! A-B nearest-neighbor hopping (real)
      Real (Kind=Kind(0.d0)) :: Ham_Vhyb  = 1.4d0  ! A-X on-site hybridization (real)
      Real (Kind=Kind(0.d0)) :: Ham_U     = 0.d0   ! Local Hubbard U, equal on A,B,X (charge-channel HS)
      Real (Kind=Kind(0.d0)) :: Ham_Pert  = 0.1d0  ! Trial-wavefunction-only onsite shift on X; lifts flat-band k-degeneracy
      Real (Kind=Kind(0.d0)) :: Dtau      = 0.1d0  ! Imaginary-time step
      Real (Kind=Kind(0.d0)) :: Beta      = 5.d0   ! Inverse temperature
      !#PARAMETERS END#

      !#PARAMETERS START# VAR_Model_Generic
      !logical              :: Projector    = .false. ! Projective (T=0) algorithm
      Real (Kind=Kind(0.d0)) :: Theta       = 10.d0   ! Projection length (same units as Beta)
      logical                :: Checkerboard = .false. ! Checkerboard decomposition of exp(-Dtau*H_K) (see Ham_Hop)
      !logical              :: Symm         = .false. ! Symmetric Trotter decomposition (lives in Hamiltonian_main)
      !#PARAMETERS END#

      Type (Lattice),   target :: Latt
      Type (Unit_cell), target :: Latt_unit
      ! List(I1,:)    = [unit_cell, orbital] for flat site I1
      ! Invlist(I,no) = flat site index of orbital no in unit cell I  (inverse of List)
      Integer, allocatable    :: List(:,:), Invlist(:,:)
      ! Generic (bond-list) form of H_K, from which Op_T, the trial
      ! wavefunction and the kinetic-energy observable are all derived.
      Type (Hopping_Matrix_type), allocatable :: Hopping_Matrix(:)

    contains

      module Subroutine Ham_Alloc_DecoratedGraphene
        allocate(ham_DecoratedGraphene::ham)
      end Subroutine Ham_Alloc_DecoratedGraphene

! Auto-generated parameter I/O from the !#PARAMETERS# annotations above.
#include "Hamiltonian_DecoratedGraphene_read_write_parameters.F90"

!--------------------------------------------------------------------
!> @brief Orchestrates Hamiltonian setup
!--------------------------------------------------------------------
      Subroutine Ham_Set

#if defined (MPI) || defined(TEMPERING)
          Use mpi
#endif
          Implicit none

          Integer            :: unit_info, nf
          Character (len=64) :: file_info

#ifdef MPI
          Integer :: Isize, Irank, irank_g, isize_g, igroup, ierr
          CALL MPI_COMM_SIZE(MPI_COMM_WORLD, ISIZE, ierr)
          CALL MPI_COMM_RANK(MPI_COMM_WORLD, IRANK, ierr)
          call MPI_Comm_rank(Group_Comm, irank_g, ierr)
          call MPI_Comm_size(Group_Comm, isize_g, ierr)
          igroup = irank / isize_g
#endif

          call read_parameters()

          Ltrot  = nint(Beta / Dtau)
          Thtrot = 0
          If (Projector) Thtrot = nint(Theta / Dtau)
          Ltrot  = Ltrot + 2 * Thtrot
          N_SUN  = 2
          N_FL   = 1

          Call Ham_Latt

          If (Projector .and. mod(Ndim, 2) /= 0) then
             Write(error_unit,*) 'Ham_Set: Ndim = 3*L1^2 must be even for exact half filling; choose L1 even.'
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          End If

          Call Ham_Hop
          If (Ham_U > 0.d0) then
             Call Ham_V
          Else
             Allocate(Op_V(0, N_FL))
          End If
          If (Projector) Call Ham_Trial()

#ifdef MPI
          If (irank_g == 0) then
#endif
             file_info = "info"
#if defined(TEMPERING)
             write(file_info,'(A,I0,A)') "Temp_", igroup, "/info"
#endif
             Open(newunit=unit_info, file=file_info, status="unknown", position="append")
             Write(unit_info,*) '====================================='
             Write(unit_info,*) 'Model         : DecoratedGraphene'
             Write(unit_info,*) 'Lattice       : honeycomb A,B + on-site impurity X (triangular Bravais, 3 orb)'
             Write(unit_info,*) 'L             :', L1
             Write(unit_info,*) '# unit cells  :', Latt%N
             Write(unit_info,*) 'Ndim          :', Ndim
             Write(unit_info,*) 'Ham_T  (A-B)  :', Ham_T
             Write(unit_info,*) 'Ham_Vhyb(A-X) :', Ham_Vhyb
             Write(unit_info,*) 'Ham_U         :', Ham_U
             If (Projector) Then
               Write(unit_info,*) 'Projective T=0 algorithm'
               Write(unit_info,*) 'Theta         :', Theta
               Write(unit_info,*) 'Ham_Pert (X)  :', Ham_Pert, '(trial wavefunction only)'
               Write(unit_info,*) 'Beta (obs win):', Beta
             Else
               Write(unit_info,*) 'Beta          :', Beta
             End If
             Write(unit_info,*) 'Dtau, Ltrot   :', Dtau, Ltrot
             Write(unit_info,*) 'N_FL, N_SUN   :', N_FL, N_SUN
             Write(unit_info,*) 'Checkerboard  : ', Checkerboard
             Write(unit_info,*) 'Symm. decomp  : ', Symm
             If (Projector) Then
               Do nf = 1, N_FL
                 Write(unit_info,*) 'Trial Degen (fl', nf, '):', WF_R(nf)%Degen
               End Do
             End If
             Close(unit_info)
#ifdef MPI
          Endif
#endif

        End Subroutine Ham_Set

!--------------------------------------------------------------------
!> @brief Sets up the triangular Bravais lattice with 3 orbitals/cell
!--------------------------------------------------------------------
        Subroutine Ham_Latt

          Implicit none

          Real (Kind=Kind(0.d0)) :: a1_p(2), a2_p(2), L1_p(2), L2_p(2)
          Integer :: I

          ! Bravais primitive vectors (physical coordinates), same as MottoMotto
          a1_p(1) =  0.D0               ; a1_p(2) =  1.d0
          a2_p(1) =  sqrt(3.d0)/2.d0    ; a2_p(2) =  -0.5d0
          L1_p = dble(L1) * a1_p
          L2_p = dble(L1) * a2_p
          Call Make_Lattice(L1_p, L2_p, a1_p, a2_p, Latt)

          ! 3 orbitals per unit cell: A (honeycomb), B (honeycomb), X (impurity, on A)
          Latt_unit%Norb    = 3
          Latt_unit%N_coord = 2
          allocate(Latt_unit%Orb_pos_p(3, 2))
          ! Orb_pos_p stores PHYSICAL (Cartesian) positions within the unit
          ! cell, r = c1*a1 + c2*a2 evaluated as a vector -- NOT the
          ! fractional coefficients (c1,c2) themselves (confirmed against
          ! Predefined_Latt_mod.F90's built-in lattices, e.g. kagome sets
          ! Orb_pos_p(2,:) = a1_p/2, not [0.5,0]).
          ! r_A = (0,0)
          ! r_B = a1/3 + 2*a2/3  (fractional (1/3,2/3), the representative
          !       INSIDE the a1,a2 parallelogram)              = (1/sqrt(3), 0)
          ! r_X = r_A = (0,0)
          ! The other two A-B bonds (Ham_Hop/Obser) are wired to match THIS
          ! choice of r_B: they reach the B's in cells I-a2 and I-a1-a2 (see
          ! Ham_Hop docstring).
          Latt_unit%Orb_pos_p(1,:) = [0.d0, 0.d0]
          Latt_unit%Orb_pos_p(2,:) = a1_p/3.d0 + 2.d0*a2_p/3.d0
          Latt_unit%Orb_pos_p(3,:) = [0.d0, 0.d0]

          Ndim = Latt%N * Latt_unit%Norb   ! = L1^2 * 3

          ! List(I1,1) = unit cell index; List(I1,2) = orbital index (1=A,2=B,3=X)
          ! Invlist is the inverse map, required by the Predefined_Hoppings and
          ! Predefined_Obs routines, which address sites as (cell, orbital).
          ! Flat index is cell-major: I1 = (I-1)*Norb + no.
          Allocate(List(Ndim, 2), Invlist(Latt%N, Latt_unit%Norb))
          Do I = 1, Ndim
            List(I, 1) = (I - 1) / 3 + 1
            List(I, 2) = mod(I - 1, 3) + 1
            Invlist(List(I,1), List(I,2)) = I
          End Do

        End Subroutine Ham_Latt

!--------------------------------------------------------------------
!> @brief Builds the real kinetic term, identical for both spin flavors
!> (the kinetic term is spin-independent, full SU(2)).
!>
!> Follows the standard ALF two-stage idiom (as in Hamiltonian_Hubbard,
!> _tV, _Kondo, ...): first declare H_K abstractly as a Hopping_Matrix_type
!> bond list, then let Predefined_Hoppings_set_OPT turn that into the
!> propagated Op_T operators. There is no predefined lattice for the
!> decorated honeycomb, so the bond list is filled in by hand here -- but
!> everything downstream (flux/twist phases, checkerboard splitting,
!> symmetric Trotter, the kinetic observable) is ALF's tested code, not
!> ours. Ham_Trial and Obser both re-derive from the same Hopping_Matrix,
!> so the three can no longer drift out of sync.
!>
!> The Hopping_Matrix_type bond convention is
!>   H[(I,no_1),(I + n_1*a_1 + n_2*a_2, no_2)] = T(N_b)
!> with List(N_b,:) = [no_1, no_2, n_1, n_2]; set_OPT adds the h.c.
!> partner itself. Orbitals: 1=A, 2=B, 3=X.
!>
!> Three A-B bonds per unit cell (real, amplitude -Ham_T), consistent with
!> Orb_pos_p's choice r_B = a1/3 + 2*a2/3 (Cartesian (1/sqrt(3),0), the
!> representative inside the a1,a2 parallelogram -- see Ham_Latt):
!>   bond 1: A(I) <-> B(I)             [same cell, = r_B itself]
!>   bond 2: A(I) <-> B(I-a2)
!>   bond 3: A(I) <-> B(I-a1-a2)
!> One A-X bond per unit cell (real, amplitude -Ham_Vhyb, same cell only).
!>
!> Sign of Ham_Vhyb relative to Ham_T: physically IRRELEVANT, here and in
!> the paper (arXiv:2503.03700 Eq. (1) simply declares V > 0). Note that
!> the usual bipartite argument does NOT establish this: flipping the sign
!> of one sublattice ({A} vs {B,X}) multiplies the A-B and A-X bonds by -1
!> TOGETHER, so it preserves their relative sign. The actual reason is that
!> X is a PENDANT vertex -- it couples only to A, hence lies on no closed
!> loop -- so the gauge rotation c_X -> -c_X flips Ham_Vhyb alone, leaving
!> Ham_T and the (density-channel) Hubbard term untouched. Gauge-invariant
!> content lives in fluxes around cycles and the A-X bond belongs to none;
!> equivalently E = +/- sqrt(t^2|f(k)|^2 + V^2) is manifestly even in V.
!> Verified in DQMC: Ham_Vhyb = +1.4 and -1.4 give bit-identical Kin, Pot,
!> Ener, Part, Docc_orb, Den and SpinZ; only the gauge-dependent Green
!> function moves, by exactly G -> L G L with L = diag(1,1,-1).
!> CAVEAT: this holds only while X has coordination 1. Give X a second
!> bond (to B, or to A in a neighbouring cell) and A-X-...-A closes a
!> loop, the relative sign becomes a genuine flux through it, and it stops
!> being gauge -- as it genuinely is for the kagome/MottoMotto triangles.
!>
!> T_Loc (the onsite/chemical-potential channel) is identically zero: the
!> Predefined_Int_U_SUN decoupling couples to (n - 1/2), so mu = 0 already
!> IS half filling. A Ham_Chem would enter here, as T_Loc = -Ham_Chem.
!>
!> Checkerboard: the 4 bonds give 4 families, family n_f holding bond n_f
!> in every unit cell. Each family is a perfect matching (bond n_f in cell
!> I touches only A(I) and its one partner, and distinct I give disjoint
!> site pairs), so all bonds within a family commute -- set_OPT verifies
!> this at runtime via test_checkerboard_decomposition. Default is
!> Checkerboard = .false., which reproduces the previously validated runs
!> bit-for-bit (one dense exp(-Dtau*H_K)); switching it on trades an
!> O(Dtau^2) Trotter error for propagation that is O(Ndim^2) rather than
!> O(Ndim^3) per time slice.
!--------------------------------------------------------------------
        Subroutine Ham_Hop

          Implicit none

          Integer :: I, nf, nc, n_fam

          Allocate(Hopping_Matrix(N_FL))

          Do nf = 1, N_FL

            Hopping_Matrix(nf)%N_bonds = 4
            Allocate( Hopping_Matrix(nf)%List(Hopping_Matrix(nf)%N_bonds, 4), &
                 &    Hopping_Matrix(nf)%T   (Hopping_Matrix(nf)%N_bonds)     )

            nc = 0
            ! --- A-B bond 1: B in the same cell ---
            nc = nc + 1
            Hopping_Matrix(nf)%T(nc)      = cmplx(-Ham_T, 0.d0, kind(0.d0))
            Hopping_Matrix(nf)%List(nc,1) =  1     ! no_1 = A
            Hopping_Matrix(nf)%List(nc,2) =  2     ! no_2 = B
            Hopping_Matrix(nf)%List(nc,3) =  0     ! n_1
            Hopping_Matrix(nf)%List(nc,4) =  0     ! n_2

            ! --- A-B bond 2: B in cell I - a2 ---
            nc = nc + 1
            Hopping_Matrix(nf)%T(nc)      = cmplx(-Ham_T, 0.d0, kind(0.d0))
            Hopping_Matrix(nf)%List(nc,1) =  1
            Hopping_Matrix(nf)%List(nc,2) =  2
            Hopping_Matrix(nf)%List(nc,3) =  0
            Hopping_Matrix(nf)%List(nc,4) = -1

            ! --- A-B bond 3: B in cell I - a1 - a2 ---
            nc = nc + 1
            Hopping_Matrix(nf)%T(nc)      = cmplx(-Ham_T, 0.d0, kind(0.d0))
            Hopping_Matrix(nf)%List(nc,1) =  1
            Hopping_Matrix(nf)%List(nc,2) =  2
            Hopping_Matrix(nf)%List(nc,3) = -1
            Hopping_Matrix(nf)%List(nc,4) = -1

            ! --- A-X on-site hybridization, same cell only ---
            nc = nc + 1
            Hopping_Matrix(nf)%T(nc)      = cmplx(-Ham_Vhyb, 0.d0, kind(0.d0))
            Hopping_Matrix(nf)%List(nc,1) =  1     ! no_1 = A
            Hopping_Matrix(nf)%List(nc,2) =  3     ! no_2 = X
            Hopping_Matrix(nf)%List(nc,3) =  0
            Hopping_Matrix(nf)%List(nc,4) =  0

            ! No onsite terms (mu = 0 is half filling for this decoupling)
            Allocate( Hopping_Matrix(nf)%T_Loc(Latt_unit%Norb) )
            Hopping_Matrix(nf)%T_Loc = cmplx(0.d0, 0.d0, kind(0.d0))

            ! No flux, no twist: the kinetic term stays REAL, which is what
            ! makes M_dn = conjg(M_up) and hence the sign-free factorization
            ! work (see the module header and CLAUDE.local.md).
            Hopping_Matrix(nf)%N_Phi = 0
            Hopping_Matrix(nf)%Phi_X = 0.d0
            Hopping_Matrix(nf)%Phi_Y = 0.d0
            Hopping_Matrix(nf)%Bulk  = .true.

          End Do

          ! Checkerboard families: family n_fam = bond n_fam in every cell.
          ! Allocated unconditionally (Predefined_hoppings_clear frees these
          ! whether or not the checkerboard is actually used).
          Hopping_Matrix(1)%N_Fam = Hopping_Matrix(1)%N_bonds
          Allocate( Hopping_Matrix(1)%L_Fam   (Hopping_Matrix(1)%N_Fam), &
               &    Hopping_Matrix(1)%Prop_Fam(Hopping_Matrix(1)%N_Fam)  )
          Hopping_Matrix(1)%L_Fam    = Latt%N
          Hopping_Matrix(1)%Prop_Fam = 1.d0
          Allocate( Hopping_Matrix(1)%List_Fam(Hopping_Matrix(1)%N_Fam, Latt%N, 2) )
          Do I = 1, Latt%N
            Do n_fam = 1, Hopping_Matrix(1)%N_Fam
              Hopping_Matrix(1)%List_Fam(n_fam, I, 1) = I      ! Unit cell
              Hopping_Matrix(1)%List_Fam(n_fam, I, 2) = n_fam  ! The bond
            End Do
          End Do

          Call Predefined_Hoppings_set_OPT(Hopping_Matrix, List, Invlist, Latt, Latt_unit, &
               &                           Dtau, Checkerboard, Symm, Op_T)

        End Subroutine Ham_Hop

!--------------------------------------------------------------------
!> @brief Projector trial wavefunction.
!>
!> The exact E=0 flat band is Latt%N-fold degenerate (one state per k),
!> which by itself does not give a well-defined half-filled Slater
!> determinant. A perturbation confined to a single orbital (e.g. only
!> X) is not enough: it stays diagonal in k (translationally invariant),
!> so k-points related by the lattice's point-group symmetry (e.g. the
!> C3-related k-points on a small periodic cluster) keep exactly the
!> same perturbed flat-band energy -- verified numerically to leave an
!> exact multi-fold degeneracy squarely at the N_part-th level for
!> small L1.
!>
!> Instead, Ham_Pert seeds a small deterministic, golden-ratio-modulated
!> onsite potential on every one of the Ndim orbitals (for the trial
!> wavefunction only, never added to the propagated Op_T). The
!> irrational modulation has no periodicity commensurate with the
!> lattice, so it generically breaks every remaining point-group/
!> translational degeneracy at once. It is applied identically to both
!> spin flavors, so it does not break the SU(2) symmetry of the trial
!> state. Degen = E(N_part+1) - E(N_part) is reported per flavor as a
!> diagnostic of how well-separated the resulting Fermi level is (it
!> should be a clean O(Ham_Pert) gap, not ~0).
!>
!> KNOWN ISSUE (2026-07-04, diagnosis corrected 2026-09-12): the
!> interacting projector run has a severe sign problem, while the
!> finite-T run of the identical H_K + H_int is exactly sign-free.
!> Measured at L1=4, U=4, Theta=5 (4 bins):
!>    finite-T                 <sign> = 1, 1, 1, 1     (exact)
!>    projector, Ham_Pert=0.1  <sign> = 0.11, -0.03, 0.075, -0.01
!>    projector, Ham_Pert=0    <sign> = 0.125, 0.035, -0.04, -0.01
!>    projector, U=0 (control) <sign> = 1, 1, 1, 1     (exact, Part=48)
!>
!> CORRECTION: the earlier diagnosis blamed the degeneracy-lifting
!> perturbation. That is wrong -- switching it off entirely
!> (Ham_Pert=0) leaves the sign problem just as severe. The U=0 control
!> is clean, so the projector machinery itself is fine and the problem
!> is interaction-induced. The real cause is that the half-filled trial
!> determinant must select N/2 of N EXACTLY degenerate zero modes at
!> all, and a generic such selection is not compatible with the
!> particle-hole symmetry that the half-filled sign-freeness rests on.
!> At Ham_Pert=0 that selection is merely whatever LAPACK returns from
!> a degenerate subspace.
!>
!> Why no perturbation fixes this (verified numerically, L1=4):
!>  - A uniform boundary twist does NOT lift the flat band at all:
!>    E_flat = 0 to machine zero for every theta (L=4 and L=6), since a
!>    twist only shifts the k-grid and the band is pinned at zero at
!>    every k. Generic theta additionally makes H_K COMPLEX, destroying
!>    M_dn = M_up^* ; only theta = 0, pi keep it real, and neither
!>    lifts. So twists fail on both counts.
!>  - An on-site term on A does nothing whatsoever: the flat state is
!>    (0, -V, t f(k)), i.e. it has ZERO weight on A.
!>  - Any translationally invariant on-site term gives flat-band
!>    energies depending only on |f(k)|^2, a point-group invariant, so
!>    symmetry-related k stay degenerate and E_F lands inside a
!>    multiplet (16 states -> only 3 distinct levels, gap at E_F ~1e-16).
!>    Only a translation-breaking potential opens a clean gap.
!>  - STRUCTURAL NO-GO: perturbations that preserve particle-hole
!>    symmetry are real hoppings connecting A <-> {B,X}, and since
!>    psi_A = 0 across the whole flat manifold, <flat|dH|flat> vanishes
!>    identically for every one of them -- randomly modulated A-B and
!>    A-X bonds leave all 16 zero modes degenerate to ~1e-17. Whatever
!>    does lift (a B-X intra-sublattice bond, or any on-site potential,
!>    which maps n -> 1-n and so forces eps -> -eps) breaks PHS.
!>    Degeneracy-lifting and PHS are mutually exclusive here, enforced
!>    by the same psi_A = 0 that creates the flat band.
!>
!> Remaining untried route: PHS maps E=0 to E=0, so it acts WITHIN the
!> zero-mode manifold, taking occupied to unoccupied. A trial
!> determinant whose occupied N/2-dim subspace maps exactly onto its
!> orthogonal complement under PH would be PHS-symmetric and might
!> restore the sign. That is a constructive linear-algebra question
!> about the manifold, not a perturbation question.
!>
!> This model is run in finite-T mode only. Nothing is lost: the T=0
!> statements come from beta ~ L extrapolation anyway (see
!> README_DecoratedGraphene.md). Do not trust Projector=.true. runs
!> without revisiting the above.
!--------------------------------------------------------------------
        Subroutine Ham_Trial()

          Use Natural_Constants, only: Pi
          Implicit none

          Integer :: N_part, nf, n, I
          Real (Kind=Kind(0.d0)), parameter :: golden_ratio_conjugate = 0.6180339887498949d0
          Complex (Kind=Kind(0.d0)), allocatable :: H_trial(:,:), U_trial(:,:)
          Real    (Kind=Kind(0.d0)), allocatable :: E_trial(:)
          Type (Operator), allocatable :: Op_T_full(:,:)

          N_part = Ndim / 2   ! half filling; Ndim even is enforced in Ham_Set when Projector

          Allocate(WF_L(N_FL), WF_R(N_FL))
          Do nf = 1, N_FL
            Call WF_alloc(WF_L(nf), Ndim, N_part)
            Call WF_alloc(WF_R(nf), Ndim, N_part)
          End Do

          Allocate(H_trial(Ndim, Ndim), U_trial(Ndim, Ndim), E_trial(Ndim))

          ! The trial state needs the DENSE single-particle H_K, which the
          ! propagated Op_T no longer necessarily holds (under Checkerboard it
          ! is a list of 2x2 bond operators). So re-run set_OPT from the same
          ! Hopping_Matrix with the checkerboard forced off: identical physics,
          ! guaranteed consistent with Ham_Hop, one throwaway Ndim x Ndim
          ! exponentiation at setup. Symm is irrelevant in this branch (it only
          ! acts on checkerboard families), so Hopping_Matrix is not mutated.
          Call Predefined_Hoppings_set_OPT(Hopping_Matrix, List, Invlist, Latt, Latt_unit, &
               &                           Dtau, .false., Symm, Op_T_full)

          Do nf = 1, N_FL
            H_trial = Op_T_full(1, nf)%O   ! raw H_K (Op_set leaves %O intact)

            Do I = 1, Ndim
              H_trial(I, I) = H_trial(I, I) &
                + cmplx(Ham_Pert * cos(2.d0*Pi*golden_ratio_conjugate*dble(I)), 0.d0, kind(0.D0))
            End Do

            Call Diag(H_trial, U_trial, E_trial)

            Do n = 1, N_part
              WF_L(nf)%P(:, n) = U_trial(:, n)
              WF_R(nf)%P(:, n) = U_trial(:, n)
            End Do
            WF_L(nf)%Degen = E_trial(N_part + 1) - E_trial(N_part)
            WF_R(nf)%Degen = E_trial(N_part + 1) - E_trial(N_part)
          End Do

          Do nf = 1, N_FL
            Call Op_clear(Op_T_full(1, nf), Ndim)
          End Do
          Deallocate(Op_T_full)

          Deallocate(H_trial, U_trial, E_trial)

        End Subroutine Ham_Trial

!--------------------------------------------------------------------
!> @brief HS action ratio for local flip proposals.
!>
!> Predefined_Int_U_SUN uses a discrete (type=2) field with the bosonic
!> weight already folded into Op_set's internal handling, so as with the
!> standard ALF Hubbard model (Continuous=.false. branch), the ratio is
!> trivially 1.
!--------------------------------------------------------------------
        Real (Kind=Kind(0.d0)) Function S0(n, nt, Hs_new)
          Implicit none
          Integer,                             Intent(In) :: n, nt
          Complex (Kind=Kind(0.d0)),           Intent(In) :: Hs_new
          S0 = 1.d0
        End Function S0

!--------------------------------------------------------------------
!> @brief Sets the repulsive Hubbard U via the standard ALF charge
!> (density) channel decoupling, Predefined_Int_U_SUN, on every one of
!> the 3*Latt%N orbitals (A, B, X), for both spin flavors.
!>
!> Predefined_Int_U_SUN builds a discrete HS field coupling to
!> (n_{i,flavor} - 1/2) with g = sqrt(-Dtau*U/(N_FL*N_SUN)); for
!> repulsive U>0 this is purely imaginary, g = i*sqrt(Dtau*U/2) here
!> (N_FL*N_SUN=2) -- the charge-channel form ~ i*sqrt(|U|)*phi*(n-...)
!> requested, using ALF's own tested implementation rather than a
!> hand-rolled one.
!>
!> Bipartite (colors {A} vs {B,X}) + real hopping => this channel is
!> expected to be sign-free by the standard SU(2)/bipartite
!> factorization argument (see "QMC Sign problem" in CLAUDE.local.md);
!> no need for Zhang's T-invariance theorem here, unlike kagome.
!--------------------------------------------------------------------
        Subroutine Ham_V

          Use Predefined_Int
          Implicit none

          Integer :: I1, no, nf, nc, I

          Allocate(Op_V(3*Latt%N, N_FL))

          nc = 0 !>counts number of operators
          Do I1 = 1, Latt%N !>Loop through unit cells
            Do no = 1, 3 !>Loop through orbitals
              nc = nc + 1 
              I  = (I1-1)*3 + no !>Get combined (unit cell,orbital) index
              Do nf = 1, N_FL
                Call Predefined_Int_U_SUN(Op_V(nc,nf), I, N_FL*N_SUN, Dtau, Ham_U)
              End Do
            End Do
          End Do

        End Subroutine Ham_V

!--------------------------------------------------------------------
!> @brief Allocate observables: standard scalars plus Green/Spin/Den
!> lattice correlators, reusing ALF's Predefined_Obs measurement
!> routines (generic given Latt, Latt_unit, List, N_SUN).
!--------------------------------------------------------------------
        Subroutine Alloc_obs(Ltau)
          Implicit none
          Integer, Intent(In) :: Ltau
          Character(len=64) :: Filename
          Character(len=:), allocatable :: Channel
          Integer :: I, Nt

          ! Scalars 1-4 as usual; Docc_orb (5) is the one local Mott probe
          ! NOT recoverable in a single step from the predefined correlators:
          ! per-orbital double occupancy <n_up n_dn> = <GRC(I,I)^2> (both spins
          ! are the same block for N_SUN=2). Components 1=A, 2=B, 3=X.
          Allocate(Obs_scal(5))
          Do I = 1, 4
            select case (I)
            case (1); Filename = "Kin"
            case (2); Filename = "Pot"
            case (3); Filename = "Part"
            case (4); Filename = "Ener"
            end select
            Call Obser_Vec_make(Obs_scal(I), 1, Filename)
          End Do
          Filename = "Docc_orb"
          Call Obser_Vec_make(Obs_scal(5), 3, Filename)

          ! N_FL=1,N_SUN=2 => SU(N) spin channel: the SINGLE "SpinZ" observable
          ! IS the full rotationally-invariant <S.S>, orbital-resolved by
          ! (no_I,no_J). No separate SpinXY/SpinT (they are equal by unbroken
          ! SU(2)); the ferrimagnetic q=0 order parameter is its k=0 Fourier
          ! component (3x3 orbital matrix), its imj=0 diagonal is the local moment.
          Allocate(Obs_eq(3))
          Do I = 1, Size(Obs_eq, 1)
            select case (I)
            case (1); Filename = "Green"
            case (2); Filename = "SpinZ"
            case (3); Filename = "Den"
            end select
            Nt = 1
            Channel = '--'
            Call Obser_Latt_make(Obs_eq(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
          End Do

          If (Ltau == 1) Then
            Allocate(Obs_tau(3))
            Do I = 1, Size(Obs_tau, 1)
              select case (I)
              case (1); Channel = 'P';  Filename = "Green"
              case (2); Channel = 'PH'; Filename = "SpinZ"
              case (3); Channel = 'PH'; Filename = "Den"
              end select
              Nt = Ltrot + 1 - 2*Thtrot
              If (Projector) Channel = 'T0'
              Call Obser_Latt_make(Obs_tau(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
            End Do
          End If
        End Subroutine Alloc_obs

        Subroutine Obser(GR, Phase, Ntau, Mc_step_weight)
          Use Predefined_Obs
          Implicit none
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: GR(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)), Intent(IN) :: PHASE
          Integer,                   INTENT(IN) :: Ntau
          Real    (Kind=Kind(0.d0)), INTENT(IN) :: Mc_step_weight

          Complex (Kind=Kind(0.d0)), allocatable :: GRC(:,:,:)
          Complex (Kind=Kind(0.d0)) :: ZP, ZS, Zkin, Zpot, Zrho
          Complex (Kind=Kind(0.d0)) :: Zdocc(3)
          Integer :: I, nf, no, iorb

          ZP = PHASE / Real(Phase, kind(0.D0))
          ZS = Real(Phase, kind(0.D0)) / Abs(Real(Phase, kind(0.D0)))
          ZS = ZS * Mc_step_weight

          !NOTE this is different than  Plain_Vanilla... should be doing the same thing though
          allocate(GRC(Ndim, Ndim, N_FL))
          Do nf = 1, N_FL
            Do I = 1, Ndim
              GRC(:, I, nf) = -GR(I, :, nf)
              GRC(I, I, nf) = cmplx(1.d0, 0.d0, kind(0.D0)) + GRC(I, I, nf)
            End Do
          End Do
          ! GRC(i,j,nf) = <c^dagger_{i,nf} c_{j,nf}>

          Do I = 1, Size(Obs_scal, 1)
            Obs_scal(I)%N        = Obs_scal(I)%N + 1
            Obs_scal(I)%Ave_sign = Obs_scal(I)%Ave_sign + Real(ZS, kind(0.d0))
          End Do

          ! Kinetic energy, evaluated straight from the Hopping_Matrix that
          ! defines Op_T, so the observable cannot drift out of sync with the
          ! propagated H_K. Compute_Kin sums sum_bonds [T*GRC(I1,J1) +
          ! conjg(T)*GRC(J1,I1)] over flavors only (here the single stored
          ! block), so multiply by N_SUN=2 for the total over both spins.
          Call Predefined_Hoppings_Compute_Kin(Hopping_Matrix, List, Invlist, &
               &                               Latt, Latt_unit, GRC, Zkin)
          Zkin = Zkin * dble(N_SUN)
          Obs_scal(1)%Obs_vec(1) = Obs_scal(1)%Obs_vec(1) + Zkin * ZP * ZS

          ! Potential energy: U * sum_orbital <n_up n_dn>. For N_SUN=2 both spins
          ! are the SAME block, so per config <n_up n_dn> = GRC(I,I,1)^2 (up and
          ! down are independent fermions in the same field, with equal <n>).
          Zpot = cmplx(0.d0, 0.d0, kind(0.D0))
          Do I = 1, Ndim
            Zpot = Zpot + GRC(I,I,1) * GRC(I,I,1)
          End Do
          Zpot = Zpot * Ham_U
          Obs_scal(2)%Obs_vec(1) = Obs_scal(2)%Obs_vec(1) + Zpot * ZP * ZS

          ! Total particle number: single block * N_SUN
          Zrho = cmplx(0.d0, 0.d0, kind(0.D0))
          Do nf = 1, N_FL
            Do I = 1, Ndim
              Zrho = Zrho + GRC(I,I,nf)
            End Do
          End Do
          Zrho = Zrho * dble(N_SUN)
          Obs_scal(3)%Obs_vec(1) = Obs_scal(3)%Obs_vec(1) + Zrho * ZP * ZS

          Obs_scal(4)%Obs_vec(1) = Obs_scal(4)%Obs_vec(1) + (Zkin + Zpot) * ZP * ZS

          ! Per-orbital double occupancy <n_up n_dn>_alpha = <GRC(I,I,1)^2>,
          ! averaged over the Latt%N cells. Components 1=A, 2=B, 3=X.
          Zdocc = cmplx(0.d0, 0.d0, kind(0.D0))
          Do I = 1, Latt%N
            Do no = 1, 3
              iorb = (I-1)*3 + no
              Zdocc(no) = Zdocc(no) + GRC(iorb,iorb,1) * GRC(iorb,iorb,1)
            End Do
          End Do
          Do no = 1, 3
            Obs_scal(5)%Obs_vec(no) = Obs_scal(5)%Obs_vec(no) &
                 + Zdocc(no) / dble(Latt%N) * ZP * ZS
          End Do

          !NOTE: So this stupid code literally does this twice........ Check that measured N is twice what it should be
          Do I = 1, Size(Obs_eq, 1)
            Obs_eq(I)%N        = Obs_eq(I)%N + 1
            Obs_eq(I)%Ave_sign = Obs_eq(I)%Ave_sign + Real(ZS, kind(0.d0))
          End Do
          Call Predefined_Obs_eq_Green_measure ( Latt, Latt_unit, List, GR, GRC, N_SUN, ZS, ZP, Obs_eq(1) )
          Call Predefined_Obs_eq_SpinSUN_measure( Latt, Latt_unit, List, GR, GRC, N_SUN, ZS, ZP, Obs_eq(2) )
          Call Predefined_Obs_eq_Den_measure   ( Latt, Latt_unit, List, GR, GRC, N_SUN, ZS, ZP, Obs_eq(3) )

          deallocate(GRC)
        End Subroutine Obser

        Subroutine ObserT(NT, GT0, G0T, G00, GTT, PHASE, Mc_step_weight)
          Use Predefined_Obs
          Implicit none
          Integer,                   INTENT(IN) :: NT
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: GT0(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: G0T(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: G00(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: GTT(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: Phase
          Real    (Kind=Kind(0.d0)), INTENT(IN) :: Mc_step_weight

          Complex (Kind=Kind(0.d0)) :: ZP, ZS

          ZP = Phase / Real(Phase, kind(0.D0))
          ZS = Real(Phase, kind(0.D0)) / Abs(Real(Phase, kind(0.D0)))
          ZS = ZS * Mc_step_weight

          ! No manual Obs_tau(I)%N / Ave_sign increment here: ObserT is called
          ! once per time slice NT = 0..Ltrot, and each Predefined_Obs_tau_*
          ! routine already increments N and Ave_sign itself, at NT == 0 only
          ! (cf. Hamiltonian_Hubbard_smod). The old per-NT increment made
          ! N = Ltrot+2 per measurement and divided every *_tau observable by
          ! Ltrot+2 (sign unaffected). Analysis/py_alf_analysis_orb.py's
          ! sum-rule normalisation corrects Green_tau taken before this fix.
          Call Predefined_Obs_tau_Green_measure ( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT, N_SUN, ZS, ZP, Obs_tau(1) )
          Call Predefined_Obs_tau_SpinSUN_measure( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT, N_SUN, ZS, ZP, Obs_tau(2) )
          Call Predefined_Obs_tau_Den_measure   ( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT, N_SUN, ZS, ZP, Obs_tau(3) )
        End Subroutine ObserT

    end submodule ham_DecoratedGraphene_smod
