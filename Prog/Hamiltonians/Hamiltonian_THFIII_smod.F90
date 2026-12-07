!  Copyright (C) 2016 - 2020 The ALF project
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
!     You should have received a copy of the GNU General Public License
!     along with ALF.  If not, see http://www.gnu.org/licenses/.
!
!     Under Section 7 of GPL version 3 we require you to fulfill the following additional terms:
!
!     - It is our hope that this program makes a contribution to the scientific community. Being
!       part of that community we feel that it is reasonable to require you to give an attribution
!       back to the original authors if you have benefitted from this program.
!       Guidelines for a proper citation can be found on the project's homepage
!       http://alf.physik.uni-wuerzburg.de
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version




!--------------------------------------------------------------------
!> @author
!> THF_AND_DMFT project (2026), adapted from Hamiltonian_THF42_smod.F90 (itself adapted from
!> Hamiltonian_Hubbard_Plain_Vanilla_smod.F90 of the ALF project).
!> MODIFIED FILE: not part of the ALF distribution.
!>
!> @brief
!> "Model III" of the THF/DMFT-basis notes (appendix "Toy model and THF construction"): a chiral
!> P4mm model with two exactly flat, isolated, fragile bands (Euler class |e| = 1) whose THF f basis is
!> the 2D irrep E@1a = (p_x, p_y) at the corner; the hybridization window is at M.
!> Orbital-dependent on-site Hubbard interaction: Ham_Up on (p_x, p_y), Ham_U on every other orbital.
!>
!> @details
!> Lattice: square, a_1 = (1,0), a_2 = (0,1).  Six orbitals per unit cell (orbital index no):
!>    no = 1 : s           at (0,0)       (sublattice L,      Wyckoff 1a, A_1)
!>    no = 2 : p_x         at (0,0)       (sublattice L,      Wyckoff 1a, E)
!>    no = 3 : p_y         at (0,0)       (sublattice L,      Wyckoff 1a, E)
!>    no = 4 : d_{x2-y2}   at (1/2,1/2)   (sublattice L,      Wyckoff 1b, B_1)
!>    no = 5 : c_x = s     at (1/2,0)     (sublattice Ltilde, Wyckoff 2c, A_1)
!>    no = 6 : c_y = s     at (0,1/2)     (sublattice Ltilde, Wyckoff 2c)
!> Flat site index I = Invlist(cell, no) = (cell-1)*Norb + no.
!>
!> Hopping (only L-Ltilde, real), periodic convention h_{no1,no2}(k) = sum_delta t_delta e^{-ik.delta}:
!>    h_{s ,cx} =  Ham_Ts (1+e^{-ikx}),   h_{s ,cy} =  Ham_Ts (1+e^{-iky}),
!>    h_{px,cx} =  Ham_Tp (1-e^{-ikx}),   h_{py,cy} =  Ham_Tp (1-e^{-iky}),
!>    h_{d ,cx} = -Ham_Td (1+e^{+iky}),   h_{d ,cy} =  Ham_Td (1+e^{+ikx}),
!> i.e. each bond is t * f_alpha(u), u the unit vector from the L orbital to the 2c site (12 bonds/cell).
!> This is hAB_III of the notes / code; in the embedded convention it is the D(k) of the notes.
!> The notes use t_s = t_d = t and lambda = t/t_p; the flat-remote gap is then 2 min(t, t_p).
!> Symmetry-allowed p@1a-d@1b and s@2c-s@2c hoppings are set to zero (bipartite / chiral).
!>
!> Interaction (charge channel, perfect squares):
!>    H_V = sum_i U_i/2 (n_i - 1)^2,   U_i = Ham_Up on p_x, p_y and Ham_U on s, d, c_x, c_y.
!> Note U/2 (n-1)^2 = U (n_up-1/2)(n_dn-1/2) + U/4: the usual Hubbard term up to a constant.
!> Each site with U_i > 0 is decoupled with a discrete (type=2) HS field and imaginary coupling
!> g = sqrt(-Dtau*U_i/2); sites with U_i = 0 get no field.  N_FL = 1, N_SUN = 2.
!> At Ham_chem = 0 (half filling) the bipartite particle-hole transformation makes the weight
!> |det|^2 >= 0 for every field: no sign problem, for any Ham_U, Ham_Up >= 0.
!>
!> Differences from THF42: different orbitals and bonds, orbital-dependent on-site U, no cluster terms.
!> Observables (including the SigmaG self-energy estimator) are the same, with V_IJ = U_I delta_IJ.
!--------------------------------------------------------------------

    submodule (Hamiltonian_main) ham_THFIII_smod

      Use Operator_mod
      Use WaveFunction_mod
      Use Lattices_v3
      Use MyMats
      Use Random_Wrap
      Use Files_mod
      Use Matrix
      Use Observables
      Use Fields_mod
      use runtime_error_mod

      Implicit none

      type, extends(ham_base) :: ham_THFIII
      contains
        ! Set Hamiltonian-specific procedures
        procedure, nopass :: Ham_Set
        procedure, nopass :: Alloc_obs
        procedure, nopass :: Obser
        procedure, nopass :: ObserT
#ifdef HDF5
        procedure, nopass :: write_parameters_hdf5
#endif
      end type ham_THFIII

      !#PARAMETERS START# VAR_lattice
      Character (len=64) :: Model = ''  ! Value irrelevant
      Character (len=64) :: Lattice_type = 'THFIII'  ! Value irrelevant: the 4+2 square lattice is always used
      Integer            :: L1 = 4   ! Length in direction a_1
      Integer            :: L2 = 4   ! Length in direction a_2
      !#PARAMETERS END#

      !#PARAMETERS START# VAR_THFIII
      real(Kind=Kind(0.d0)) :: Ham_Ts    = 1.d0      ! s@1a - s@2c hopping t_s
      real(Kind=Kind(0.d0)) :: Ham_Tp    = 0.5d0     ! p@1a - s@2c hopping t_p  (lambda = t_d/t_p at t_s = t_d)
      real(Kind=Kind(0.d0)) :: Ham_Td    = 1.d0      ! d@1b - s@2c hopping t_d
      real(Kind=Kind(0.d0)) :: Ham_chem  = 0.d0      ! Chemical potential (0 = half filling, sign-free)
      real(Kind=Kind(0.d0)) :: Ham_U     = 0.d0      ! On-site U/2 (n-1)^2 on s, d, c_x, c_y
      real(Kind=Kind(0.d0)) :: Ham_Up    = 0.d0      ! On-site U_p/2 (n-1)^2 on p_x, p_y
      real(Kind=Kind(0.d0)) :: Dtau      = 0.1d0     ! Thereby Ltrot=Beta/dtau
      real(Kind=Kind(0.d0)) :: Beta      = 5.d0      ! Inverse temperature
      !logical              :: Projector = .false.   ! Must be .false. (finite temperature only)
      !logical              :: Symm      = .true.    ! Whether symmetrization takes place
      !#PARAMETERS END#

      Type (Lattice),       target :: Latt
      Type (Unit_cell),     target :: Latt_unit
      ! List(I,1) = unit cell, List(I,2) = orbital of flat site I;  Invlist(cell,orbital) = I
      Integer, allocatable :: List(:,:), Invlist(:,:)
      ! Real-space single-particle Hamiltonian H0(I,J) (hopping + on-site), as propagated by Op_T
      Real (Kind=Kind(0.d0)), allocatable :: H0(:,:)
      ! Bond list: H0[(R,Bond_no(nb,1)), (R + Bond_n(nb,1) a_1 + Bond_n(nb,2) a_2, Bond_no(nb,2))] += Bond_T(nb)
      Integer :: N_bonds
      Integer, allocatable :: Bond_no(:,:), Bond_n(:,:)
      Real (Kind=Kind(0.d0)), allocatable :: Bond_T(:)
      ! On-site interaction per orbital (U_orb) and per flat site (U_site = V_II)
      Real (Kind=Kind(0.d0)) :: U_orb(6)
      Real (Kind=Kind(0.d0)), allocatable :: U_site(:)
      ! Orbital class for Pot_parts: 1 = p (p_x, p_y), 2 = all others
      Integer, parameter :: Orb_class(6) = [2, 1, 1, 2, 2, 2]

    contains

      module Subroutine Ham_Alloc_THFIII
        allocate(ham_THFIII::ham)
      end Subroutine Ham_Alloc_THFIII

! Dynamically generated on compile time from parameters list.
! Supplies the subroutines read_parameters and write_parameters_hdf5.
#include "Hamiltonian_THFIII_read_write_parameters.F90"

!--------------------------------------------------------------------
!> @brief
!> Sets the Hamiltonian
!--------------------------------------------------------------------
      Subroutine Ham_Set

#if defined (MPI) || defined(TEMPERING)
          Use mpi
#endif
          Implicit none

          integer                :: unit_info
          Character (len=64)     :: file_info

#ifdef MPI
          Integer        :: ierr, Isize, Irank, irank_g, isize_g, igroup
          CALL MPI_COMM_SIZE(MPI_COMM_WORLD,ISIZE,IERR)
          CALL MPI_COMM_RANK(MPI_COMM_WORLD,IRANK,IERR)
          call MPI_Comm_rank(Group_Comm, irank_g, ierr)
          call MPI_Comm_size(Group_Comm, isize_g, ierr)
          igroup           = irank/isize_g
#endif

          ! From dynamically generated file "Hamiltonian_THFIII_read_write_parameters.F90"
          call read_parameters()

          If (Projector) then
             Write(error_unit,*) 'THFIII: only the finite-temperature algorithm is supported (Projector = .false.)'
             Call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif
          If (Ham_U < 0.d0 .or. Ham_Up < 0.d0) then
             Write(error_unit,*) 'THFIII: Ham_U, Ham_Up must be >= 0 (charge decoupling, sign-free)'
             Call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif

          Ltrot  = nint(beta/dtau)
          Thtrot = 0
          N_SUN  = 2
          N_FL   = 1
          U_orb  = [Ham_U, Ham_Up, Ham_Up, Ham_U, Ham_U, Ham_U]

          ! Setup the Bravais lattice and the orbitals
          Call  Ham_Latt

          ! Setup the hopping / single-particle part
          Call  Ham_Hop

          ! Setup the interaction
          Call  Ham_V

#ifdef MPI
          If (Irank_g == 0) then
#endif
             File_info = "info"
#if defined(TEMPERING)
             write(File_info,'(A,I0,A)') "Temp_",igroup,"/info"
#endif

             Open(newunit=unit_info, file=file_info, status="unknown", position="append")
             Write(unit_info,*) '====================================='
             Write(unit_info,*) 'Model is      : THFIII (Model III, E@1a THF, fragile flat bands)'
             Write(unit_info,*) 'L1, L2        : ', L1, L2
             Write(unit_info,*) '# of orbitals : ', Ndim
             Write(unit_info,*) 'Symm. decomp  : ', Symm
             Write(unit_info,*) 'Finite temperture version'
             Write(unit_info,*) 'Beta          : ', Beta
             Write(unit_info,*) 'dtau,Ltrot_eff: ', dtau,Ltrot
             Write(unit_info,*) 't_s, t_p, t_d : ', Ham_Ts, Ham_Tp, Ham_Td
             Write(unit_info,*) 'Ham_U (s,d,c) : ', Ham_U
             Write(unit_info,*) 'Ham_Up (p)    : ', Ham_Up
             Write(unit_info,*) 'Ham_chem      : ', Ham_chem
             Write(unit_info,*) 'N_SUN, N_FL   : ', N_SUN, N_FL
             Write(unit_info,*) '# HS fields per slice: ', Size(Op_V,1)
             Close(unit_info)
#ifdef MPI
          Endif
#endif

        End Subroutine Ham_Set

!--------------------------------------------------------------------
!> @brief
!> Sets the square Bravais lattice and the six orbitals of the unit cell
!--------------------------------------------------------------------
        Subroutine Ham_Latt

          Implicit none
          Real (Kind=Kind(0.d0))  :: a1_p(2), a2_p(2), L1_p(2), L2_p(2)
          Integer :: I

          a1_p(1) =  1.0  ; a1_p(2) =  0.d0
          a2_p(1) =  0.0  ; a2_p(2) =  1.d0
          L1_p    =  dble(L1)*a1_p
          L2_p    =  dble(L2)*a2_p
          Call Make_Lattice( L1_p, L2_p, a1_p,  a2_p, Latt )

          ! Orb_pos_p holds Cartesian positions inside the unit cell
          Latt_unit%Norb    = 6
          Latt_unit%N_coord = 2
          allocate(Latt_unit%Orb_pos_p(Latt_unit%Norb,2))
          Latt_unit%Orb_pos_p(1, :) = [0.d0, 0.d0]   ! s   @1a
          Latt_unit%Orb_pos_p(2, :) = [0.d0, 0.d0]   ! p_x @1a
          Latt_unit%Orb_pos_p(3, :) = [0.d0, 0.d0]   ! p_y @1a
          Latt_unit%Orb_pos_p(4, :) = [0.5d0, 0.5d0] ! d   @1b
          Latt_unit%Orb_pos_p(5, :) = [0.5d0, 0.d0]  ! c_x @2c
          Latt_unit%Orb_pos_p(6, :) = [0.d0, 0.5d0]  ! c_y @2c

          Ndim = Latt%N*Latt_unit%Norb

          Allocate(List(Ndim,2), Invlist(Latt%N,Latt_unit%Norb))
          Do I = 1,Ndim
             List(I,1) = (I-1)/Latt_unit%Norb + 1
             List(I,2) = mod(I-1,Latt_unit%Norb) + 1
             Invlist(List(I,1),List(I,2)) = I
          Enddo

        end Subroutine Ham_Latt

!--------------------------------------------------------------------
!> @brief
!> Real-space bonds of h_AB(k).  With h_{no1,no2}(k) = sum_delta t_delta e^{-ik.delta}
!> (bond t_delta c^dag_{R,no1} c_{R-delta,no2}), the partner cell is R + n_1 a_1 + n_2 a_2, n = -delta.
!--------------------------------------------------------------------
        Subroutine Set_bonds

          Implicit none
          Integer :: nb

          N_bonds = 12
          Allocate(Bond_no(N_bonds,2), Bond_n(N_bonds,2), Bond_T(N_bonds))
          nb = 0
          ! s - c_x : Ham_Ts (1+e^{-ikx}) -> c_x at (1/2,0) and (-1/2,0)
          nb = nb + 1; Bond_no(nb,:) = [1,5]; Bond_n(nb,:) = [ 0, 0]; Bond_T(nb) =  Ham_Ts
          nb = nb + 1; Bond_no(nb,:) = [1,5]; Bond_n(nb,:) = [-1, 0]; Bond_T(nb) =  Ham_Ts
          ! s - c_y : Ham_Ts (1+e^{-iky}) -> c_y at (0,1/2) and (0,-1/2)
          nb = nb + 1; Bond_no(nb,:) = [1,6]; Bond_n(nb,:) = [ 0, 0]; Bond_T(nb) =  Ham_Ts
          nb = nb + 1; Bond_no(nb,:) = [1,6]; Bond_n(nb,:) = [ 0,-1]; Bond_T(nb) =  Ham_Ts
          ! p_x - c_x : Ham_Tp (1-e^{-ikx}) -> + lobe toward (1/2,0), - lobe toward (-1/2,0)
          nb = nb + 1; Bond_no(nb,:) = [2,5]; Bond_n(nb,:) = [ 0, 0]; Bond_T(nb) =  Ham_Tp
          nb = nb + 1; Bond_no(nb,:) = [2,5]; Bond_n(nb,:) = [-1, 0]; Bond_T(nb) = -Ham_Tp
          ! p_y - c_y : Ham_Tp (1-e^{-iky}) -> + lobe toward (0,1/2), - lobe toward (0,-1/2)
          nb = nb + 1; Bond_no(nb,:) = [3,6]; Bond_n(nb,:) = [ 0, 0]; Bond_T(nb) =  Ham_Tp
          nb = nb + 1; Bond_no(nb,:) = [3,6]; Bond_n(nb,:) = [ 0,-1]; Bond_T(nb) = -Ham_Tp
          ! d - c_x : -Ham_Td (1+e^{+iky}) -> c_x below (1/2,0) and above (1/2,1) the plaquette centre (y lobes, -)
          nb = nb + 1; Bond_no(nb,:) = [4,5]; Bond_n(nb,:) = [ 0, 0]; Bond_T(nb) = -Ham_Td
          nb = nb + 1; Bond_no(nb,:) = [4,5]; Bond_n(nb,:) = [ 0, 1]; Bond_T(nb) = -Ham_Td
          ! d - c_y :  Ham_Td (1+e^{+ikx}) -> c_y left (0,1/2) and right (1,1/2) of the plaquette centre (x lobes, +)
          nb = nb + 1; Bond_no(nb,:) = [4,6]; Bond_n(nb,:) = [ 0, 0]; Bond_T(nb) =  Ham_Td
          nb = nb + 1; Bond_no(nb,:) = [4,6]; Bond_n(nb,:) = [ 1, 0]; Bond_T(nb) =  Ham_Td

        end Subroutine Set_bonds

!--------------------------------------------------------------------
!> @brief
!> Sets the Hopping: a single dense Op_T per flavor, as in the plain-vanilla code
!--------------------------------------------------------------------
        Subroutine Ham_Hop

          Implicit none

          Integer :: nf, I, nb, I1, J1

          Call Set_bonds

          Allocate(H0(Ndim,Ndim))
          H0 = 0.d0
          Do I = 1,Latt%N
             Do nb = 1,N_bonds
                I1 = Invlist(I, Bond_no(nb,1))
                J1 = Invlist(Latt%nnlist(I, Bond_n(nb,1), Bond_n(nb,2)), Bond_no(nb,2))
                ! += : on very small lattices two bonds may connect the same pair of sites
                H0(I1,J1) = H0(I1,J1) + Bond_T(nb)
                H0(J1,I1) = H0(J1,I1) + Bond_T(nb)
             Enddo
          Enddo
          Do I = 1,Ndim
             H0(I,I) = H0(I,I) - Ham_chem
          Enddo

          allocate(Op_T(1,N_FL))
          do nf = 1,N_FL
             Call Op_make(Op_T(1,nf),Ndim)
             Do I = 1,Ndim
                Do J1 = 1,Ndim
                   Op_T(1,nf)%O(I,J1) = cmplx(H0(I,J1), 0.d0, kind(0.D0))
                Enddo
                Op_T(1,nf)%P(I) = I
             Enddo
             Op_T(1,nf)%g      = -Dtau
             Op_T(1,nf)%alpha  =  cmplx(0.d0,0.d0, kind(0.D0))
             Call Op_set(Op_T(1,nf))
          enddo

        end Subroutine Ham_Hop

!--------------------------------------------------------------------
!> @brief
!> Sets the interaction: U_i/2 (n_i - 1)^2 on every site with U_i > 0, as a perfect square of
!>    V = sum_sigma c^dag_{i,sigma} c_{i,sigma} - 1/2 per flavour,  g = sqrt(-Dtau*U_i/2), type = 2.
!> This is exactly Predefined_Int_U_SUN with N_SUN = 2, with a site-dependent U.
!--------------------------------------------------------------------
        Subroutine Ham_V

          Implicit none

          Integer :: nf, I, N_ops, nop

          Allocate(U_site(Ndim))
          Do I = 1,Ndim
             U_site(I) = U_orb(List(I,2))
          Enddo

          N_ops = count(U_site > 0.d0)
          Allocate(Op_V(N_ops,N_FL))

          nf  = 1
          nop = 0
          Do I = 1,Ndim
             If (U_site(I) <= 0.d0) cycle
             nop = nop + 1
             Call Op_make(Op_V(nop,nf), 1)
             Op_V(nop,nf)%P(1)   = I
             Op_V(nop,nf)%O(1,1) = cmplx(1.d0, 0.d0, kind(0.D0))
             Op_V(nop,nf)%g      = SQRT(CMPLX(-DTAU*U_site(I)/2.d0, 0.D0, kind(0.D0)))
             Op_V(nop,nf)%alpha  = cmplx(-0.5d0, 0.d0, kind(0.D0))
             Op_V(nop,nf)%type   = 2
             Call Op_set( Op_V(nop,nf) )
          Enddo

        end Subroutine Ham_V

!--------------------------------------------------------------------
!> @brief
!> Specifiy the equal time and time displaced observables
!--------------------------------------------------------------------
        Subroutine  Alloc_obs(Ltau)

          Implicit none
          !>  Ltau=1 if time displaced correlations are considered.
          Integer, Intent(In) :: Ltau
          Integer    ::  i, N, Nt
          Character (len=64) ::  Filename
          Character (len=:), allocatable ::  Channel

          ! Scalar observables
          Allocate ( Obs_scal(6) )
          Do I = 1,Size(Obs_scal,1)
             select case (I)
             case (1)
                N = 1;   Filename ="Kin"
             case (2)
                N = 1;   Filename ="Pot"
             case (3)
                N = 1;   Filename ="Part"
             case (4)
                N = 1;   Filename ="Ener"
             case (5)
                N = 2;   Filename ="Pot_parts"     ! (p orbitals: Ham_Up, all others: Ham_U)
             case (6)
                N = Latt_unit%Norb; Filename ="Docc_orb"      ! <n_up n_dn> per orbital, cell averaged
             case default
                Write(6,*) ' Error in Alloc_obs '
             end select
             Call Obser_Vec_make(Obs_scal(I),N,Filename)
          enddo

          ! Equal time correlators (orbital resolved, via Predefined_Obs)
          Allocate ( Obs_eq(3) )
          Do I = 1,Size(Obs_eq,1)
             select case (I)
             case (1)
                Filename = "Green"
             case (2)
                Filename = "SpinZ"
             case (3)
                Filename = "Den"
             case default
                Write(6,*) "Error in Alloc_obs"
             end select
             Nt = 1
             Channel = "--"
             Call Obser_Latt_make(Obs_eq(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
          enddo

          If (Ltau == 1) then
             ! time-displaced correlators
             Allocate ( Obs_tau(4) )
             Do I = 1,Size(Obs_tau,1)
                select case (I)
                case (1)
                   Channel = 'P' ; Filename = "Green"
                case (2)
                   Channel = 'PH'; Filename = "SpinZ"
                case (3)
                   Channel = 'PH'; Filename = "Den"
                case (4)
                   Channel = 'P' ; Filename = "SigmaG"   ! Sigma * Green, for the F self-energy estimator
                case default
                   Write(6,*) ' Error in Alloc_obs '
                end select
                Nt = Ltrot+1
                Call Obser_Latt_make(Obs_tau(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
             enddo
          endif

        End Subroutine Alloc_obs

!--------------------------------------------------------------------
!> @brief
!> Computes equal time observables
!> @details
!> GR(I,J,1) = <c_{I} c^{dagger}_{J}> for one spin (both spins are identical for N_SUN = 2).
!> For one field configuration, with g_I = GRC(I,I,1):
!>   <n_I>                     = 2 g_I
!>   <n_{I,up} n_{I,dn}>       = g_I^2
!>   <(n_I-1)(n_J-1)>          = 4 g_I g_J + 2 GRC(I,J,1) GR(I,J,1) - 2 g_I - 2 g_J + 1   (Znn)
!> so that <H_V> = sum_i U_i/2 <(n_i-1)^2>.
!--------------------------------------------------------------------
        subroutine Obser(GR,Phase,Ntau, Mc_step_weight)

          Use Predefined_Obs

          Implicit none

          Complex (Kind=Kind(0.d0)), INTENT(IN) :: GR(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)), Intent(IN) :: PHASE
          Integer, INTENT(IN)          :: Ntau
          Real    (Kind=Kind(0.d0)), INTENT(IN) :: Mc_step_weight

          !Local
          Complex (Kind=Kind(0.d0)), allocatable :: GRC(:,:,:)
          Complex (Kind=Kind(0.d0)) :: Zrho, Zkin, ZPot, ZP,ZS, ZPot_parts(2)
          Complex (Kind=Kind(0.d0)) :: Zdocc(Latt_unit%Norb)
          Integer :: I, J, nf

          ZP = PHASE/Real(Phase, kind(0.D0))
          ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))

          ZS = ZS*Mc_step_weight

          allocate(GRC(Ndim,Ndim,N_FL))

          Do nf = 1,N_FL
             Do I = 1,Ndim
                Do J = 1,Ndim
                   GRC(I, J, nf) = -GR(J, I, nf)
                Enddo
                GRC(I, I, nf) = 1.D0 + GRC(I, I, nf)
             Enddo
          Enddo
          ! GRC(i,j,nf) = < c^{dagger}_{i,nf } c_{j,nf } >

          ! Compute scalar observables.
          Do I = 1,Size(Obs_scal,1)
             Obs_scal(I)%N         =  Obs_scal(I)%N + 1
             Obs_scal(I)%Ave_sign  =  Obs_scal(I)%Ave_sign + Real(ZS,kind(0.d0))
          Enddo

          ! Kinetic energy (including -mu N), both spins
          Zkin = cmplx(0.d0, 0.d0, kind(0.D0))
          Do I = 1,Ndim
             Do J = 1,Ndim
                If (H0(I,J) /= 0.d0) Zkin = Zkin + H0(I,J)*GRC(I,J,1)
             Enddo
          Enddo
          Zkin = Zkin* dble(N_SUN)
          Obs_scal(1)%Obs_vec(1)  =    Obs_scal(1)%Obs_vec(1) + Zkin *ZP* ZS

          ! Potential energy <H_V>, split into p orbitals and all others
          ZPot_parts = cmplx(0.d0, 0.d0, kind(0.D0))
          Do I = 1,Ndim
             ZPot_parts(Orb_class(List(I,2))) = ZPot_parts(Orb_class(List(I,2))) + U_site(I)/2.d0 * Znn(I,I)
          Enddo
          ZPot = sum(ZPot_parts)
          Obs_scal(2)%Obs_vec(1)  =  Obs_scal(2)%Obs_vec(1) + Zpot * ZP*ZS
          Obs_scal(5)%Obs_vec(:)  =  Obs_scal(5)%Obs_vec(:) + ZPot_parts * ZP*ZS

          Zrho = cmplx(0.d0,0.d0, kind(0.D0))
          Do I = 1,Ndim
             Zrho = Zrho + Grc(i,i,1)
          enddo
          Zrho = Zrho* dble(N_SUN)
          Obs_scal(3)%Obs_vec(1)  =    Obs_scal(3)%Obs_vec(1) + Zrho * ZP*ZS
          Obs_scal(4)%Obs_vec(1)  =    Obs_scal(4)%Obs_vec(1) + (Zkin + Zpot)*ZP*ZS

          ! Double occupancy per orbital, averaged over cells: <n_up n_dn> = g_I^2 per configuration
          Zdocc = cmplx(0.d0,0.d0, kind(0.D0))
          Do I = 1,Ndim
             Zdocc(List(I,2)) = Zdocc(List(I,2)) + GRC(I,I,1)*GRC(I,I,1)
          Enddo
          Obs_scal(6)%Obs_vec(:)  =  Obs_scal(6)%Obs_vec(:) + Zdocc/dble(Latt%N) * ZP*ZS

          ! Orbital-resolved correlation functions (the Predefined_Obs routines update N and Ave_sign)
          Call Predefined_Obs_eq_Green_measure  ( Latt, Latt_unit, List, GR, GRC, N_SUN, ZS, ZP, Obs_eq(1) )
          Call Predefined_Obs_eq_SpinSUN_measure( Latt, Latt_unit, List, GR, GRC, N_SUN, ZS, ZP, Obs_eq(2) )
          Call Predefined_Obs_eq_Den_measure    ( Latt, Latt_unit, List, GR, GRC, N_SUN, ZS, ZP, Obs_eq(3) )

          deallocate(GRC)

        contains

          !> <(n_I-1)(n_J-1)> for the current configuration (both spins)
          Complex (Kind=Kind(0.d0)) function Znn(I1,J1)
            Integer, intent(in) :: I1, J1
            Znn = 4.d0*GRC(I1,I1,1)*GRC(J1,J1,1) + 2.d0*GRC(I1,J1,1)*GR(I1,J1,1) &
                 & - 2.d0*GRC(I1,I1,1) - 2.d0*GRC(J1,J1,1) + 1.d0
          end function Znn

        end Subroutine Obser
!--------------------------------------------------------------------
!> @brief
!> Computes time displaced  observables (orbital resolved, via Predefined_Obs)
!-------------------------------------------------------------------
        Subroutine ObserT(NT,  GT0,G0T,G00,GTT, PHASE, Mc_step_weight )

          Use Predefined_Obs

          Implicit none

          Integer         , INTENT(IN) :: NT
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: GT0(Ndim,Ndim,N_FL),G0T(Ndim,Ndim,N_FL),G00(Ndim,Ndim,N_FL),GTT(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: Phase
          Real    (Kind=Kind(0.d0)), INTENT(IN) :: Mc_step_weight

          !Locals
          Complex (Kind=Kind(0.d0)) :: ZP, ZS

          ZP = PHASE/Real(Phase, kind(0.D0))
          ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))
          ZS = ZS*Mc_step_weight

          Call Predefined_Obs_tau_Green_measure  ( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT, N_SUN, ZS, ZP, Obs_tau(1) )
          Call Predefined_Obs_tau_SpinSUN_measure( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT, N_SUN, ZS, ZP, Obs_tau(2) )
          Call Predefined_Obs_tau_Den_measure    ( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT, N_SUN, ZS, ZP, Obs_tau(3) )
          Call Obs_tau_SigmaG_measure            ( NT, GT0, GTT, ZS, ZP, Obs_tau(4) )

        end Subroutine OBSERT

!--------------------------------------------------------------------
!> @brief
!> Time-displaced observable for the F (equation-of-motion) self-energy estimator.
!> @details
!> With Gamma_I = [c_I, H_V] and F(tau) = -<T Gamma_I(tau) c^dag_J(0)>, one has Sigma(iv) G(iv) = F(iv).
!> For H_V = 1/2 sum_I U_I (n_I-1)^2 (V_IJ = U_I delta_IJ) Wick's theorem gives, per configuration,
!> F(tau) = M(tau) G(tau) with the diagonal
!>    M_II = U_I (nbar_I - 1) + U_I/2 - U_I rho_II,
!>    rho_II = <c^dag_I c_I>_tau = 1 - GTT(I,I),   nbar_I = N_SUN rho_II.
!> Stored (in the convention of "Green", which stores GT0 = -G):  SigmaG = M * GT0  (= -F),
!> so that Sigma(k,iv) = SigmaG(k,iv) * Green(k,iv)^{-1}  (orbital matrices).
!> Identical to THF42 with the clusters switched off and Ham_U -> U_I.
!--------------------------------------------------------------------
        Subroutine Obs_tau_SigmaG_measure(NT, GT0, GTT, ZS, ZP, Obs)

          Implicit none

          Integer,                   Intent(In)    :: NT
          Complex (Kind=Kind(0.d0)), Intent(In)    :: GT0(Ndim,Ndim,N_FL), GTT(Ndim,Ndim,N_FL), ZS, ZP
          Type (Obser_Latt),         Intent(inout) :: Obs

          ! Local
          Complex (Kind=Kind(0.d0)), allocatable :: X(:,:)
          Complex (Kind=Kind(0.d0)) :: Zrho, Zd
          Integer :: I, J, no_I, no_J, imj

          ! Count and average sign
          If (NT == 0 ) then
             Obs%N        = Obs%N + 1
             Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))
          endif

          Allocate(X(Ndim,Ndim))

          ! X = M * GT0 with M diagonal: Hartree + contact + on-site exchange
          Do I = 1,Ndim
             Zrho = 1.d0 - GTT(I,I,1)
             Zd   = U_site(I)*(dble(N_SUN)*Zrho - 1.d0) + 0.5d0*U_site(I) - U_site(I)*Zrho
             X(I,:) = Zd*GT0(I,:,1)
          Enddo

          ! Accumulate as a lattice correlation function, exactly as Predefined_Obs_tau_Green_measure
          Do I = 1,Ndim
             no_I = List(I,2)
             Do J = 1,Ndim
                no_J = List(J,2)
                imj  = Latt%imj(List(I,1),List(J,1))
                Obs%Obs_Latt(imj,NT+1,no_I,no_J) = Obs%Obs_Latt(imj,NT+1,no_I,no_J) + X(I,J)*ZP*ZS
             Enddo
          Enddo

          Deallocate(X)

        end Subroutine Obs_tau_SigmaG_measure

    end submodule ham_THFIII_smod
