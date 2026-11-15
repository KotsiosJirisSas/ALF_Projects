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
!> THF_AND_DMFT project (2026), adapted from Hamiltonian_Hubbard_Plain_Vanilla_smod.F90 of the ALF project.
!> MODIFIED FILE: not part of the ALF distribution.
!>
!> @brief
!> "Model II" (4+2) of the THF/DMFT-basis notes: Model I (Hamiltonian_THF31_smod.F90) plus an A_2
!> pair at every corner (a3 on sublattice A, b1 on sublattice B).  Two exactly flat, isolated, fragile
!> bands and four remote bands; the symmetric A_1@1a + A_2@1a THF basis exists in this model.
!> On-site Hubbard and sign-free cluster (non-local density-density) interactions.
!> The code is THF31 with two orbitals and five bonds added; everything else is identical.
!>
!> @details
!> Lattice: square, a_1 = (1,0), a_2 = (0,1).  Four orbitals per unit cell (orbital index no):
!>    no = 1 : a0, s   at (0,0)       (sublattice A, Wyckoff 1a)
!>    no = 2 : a1, p_y at (1/2,0)     (sublattice A, Wyckoff 2c)
!>    no = 3 : a2, p_x at (0,1/2)     (sublattice A, Wyckoff 2c)
!>    no = 4 : a3, A_2 at (0,0)       (sublattice A, Wyckoff 1a)
!>    no = 5 : b0, s   at (1/2,1/2)   (sublattice B, Wyckoff 1b)
!>    no = 6 : b1, A_2 at (0,0)       (sublattice B, Wyckoff 1a)
!> Flat site index I = Invlist(cell, no) = (cell-1)*Norb + no.
!>
!> Hopping (only A-B, real):  H_0 = sum_k Psi^dag_k h(k) Psi_k with h_AB(k) = ( D(k) | R(k) ),
!>    b0 column D:  D_a0 = Ham_Td/4 (1+e^{-ik_x})(1+e^{-ik_y}),  D_a1 = Ham_Tp/2 (1-e^{-ik_y}),
!>                  D_a2 = Ham_Tp/2 (1-e^{-ik_x}),  D_a3 = 0;
!>    b1 column R:  R_a0 = 0,  R_a1 = Ham_Tr (1-e^{+ik_x}),  R_a2 = -Ham_Tr (1-e^{+ik_y}),  R_a3 = Ham_T3
!>    (b1 couples to the counter-clockwise ring of the four p lobes around its corner, and on site to a3),
!> i.e. the real-space bonds listed in Set_bonds.  lambda = Ham_Tp/Ham_Td.
!>
!> Interaction (charge channel, sum of perfect squares, Golor & Wessel PRB 92, 195154 (2015)):
!>    H_V = sum_i  Ham_U/2 (n_i - 1)^2
!>        + sum_R  Ham_Uc1a/2 Q_{R,1a}^2  +  sum_R  Ham_Uc1b/2 Q_{R,1b}^2 ,
!>    Q_{R,c} = sum_i w_{R,c}(i) (n_i - 1),   n_i = n_{i,up} + n_{i,dn}.
!>    cluster 1a: weight 1 on every orbital at the corner R (a0, a3, b1), 1/2 on the four surrounding p lobes
!>                a1(R), a1(R-a_1), a2(R), a2(R-a_2);
!>    cluster 1b: weight 1 on b0(R), 1/2 on a1(R), a1(R+a_2), a2(R), a2(R+a_1).
!> Note Ham_U/2 (n-1)^2 = Ham_U (n_up-1/2)(n_dn-1/2) + Ham_U/4: the usual Hubbard term up to a constant.
!> Each square is decoupled with a discrete (type=2) HS field coupling to the cluster charge with an
!> imaginary coupling g = sqrt(-Dtau*U_k).  N_FL = 1, N_SUN = 2 (spin is the SU(2) colour).
!> At Ham_chem = 0 (half filling) the bipartite particle-hole transformation makes the weight
!> |det|^2 >= 0 for every field: no sign problem, for any Ham_U, Ham_Uc1a, Ham_Uc1b >= 0.
!>
!> Differences from the plain-vanilla Hubbard code it is modelled on:
!>  * charge (not M_z) decoupling, N_FL = 1, N_SUN = 2: required by the cluster charges, and it keeps SU(2);
!>  * multi-orbital lattice (Norb = 6) with List/Invlist, and Op_T filled from a bond list, summing
!>    bonds that land on the same pair of sites (needed on lattices smaller than 2x2, used for ED tests);
!>  * finite temperature only (Projector = .true. is refused: with an exactly flat band the half-filled
!>    trial determinant is ill defined, cf. the DecoratedGraphene notes).
!--------------------------------------------------------------------

    submodule (Hamiltonian_main) ham_THF42_smod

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

      type, extends(ham_base) :: ham_THF42
      contains
        ! Set Hamiltonian-specific procedures
        procedure, nopass :: Ham_Set
        procedure, nopass :: Alloc_obs
        procedure, nopass :: Obser
        procedure, nopass :: ObserT
#ifdef HDF5
        procedure, nopass :: write_parameters_hdf5
#endif
      end type ham_THF42

      !#PARAMETERS START# VAR_lattice
      Character (len=64) :: Model = ''  ! Value irrelevant
      Character (len=64) :: Lattice_type = 'THF42'  ! Value irrelevant: the 4+2 square lattice is always used
      Integer            :: L1 = 4   ! Length in direction a_1
      Integer            :: L2 = 4   ! Length in direction a_2
      !#PARAMETERS END#

      !#PARAMETERS START# VAR_THF42
      real(Kind=Kind(0.d0)) :: Ham_Td    = 1.d0      ! a0-b0 hopping t_d (D_a0 = t_d/4 (1+e^{-ikx})(1+e^{-iky}))
      real(Kind=Kind(0.d0)) :: Ham_Tp    = 1.d0      ! p-b0 hopping t_p (D_a1 = t_p/2 (1-e^{-iky})); lambda = t_p/t_d
      real(Kind=Kind(0.d0)) :: Ham_Tr    = 0.5d0     ! b1-ring hopping t_r (R_a1 = t_r (1-e^{+ikx}))
      real(Kind=Kind(0.d0)) :: Ham_T3    = 1.d0      ! a3-b1 on-site hybridization t_3
      real(Kind=Kind(0.d0)) :: Ham_chem  = 0.d0      ! Chemical potential (0 = half filling, sign-free)
      real(Kind=Kind(0.d0)) :: Ham_U     = 0.d0      ! On-site Hubbard U on every orbital: U/2 (n-1)^2
      real(Kind=Kind(0.d0)) :: Ham_Uc1a  = 0.d0      ! Cluster@1a interaction U_c/2 Q_1a^2
      real(Kind=Kind(0.d0)) :: Ham_Uc1b  = 0.d0      ! Cluster@1b interaction U_c/2 Q_1b^2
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
      ! Cluster charges: for cluster type nc (1 = @1a, 2 = @1b) and unit cell R,
      ! Q = sum_{s=1..Cl_N(nc)} Cl_W(nc,R,s) (n_{Cl_P(nc,R,s)} - 1)
      Integer, parameter :: N_cl_types = 2, N_cl_max = 7
      Integer :: Cl_N(N_cl_types)
      Integer, allocatable :: Cl_P(:,:,:)
      Real (Kind=Kind(0.d0)), allocatable :: Cl_W(:,:,:)
      Real (Kind=Kind(0.d0)) :: Ham_Ucl(N_cl_types)
      ! V_diag(I) = V_II = Ham_U + sum_{clusters c containing I} U_c w_I^2   (for the SigmaG observable)
      Real (Kind=Kind(0.d0)), allocatable :: V_diag(:)

    contains

      module Subroutine Ham_Alloc_THF42
        allocate(ham_THF42::ham)
      end Subroutine Ham_Alloc_THF42

! Dynamically generated on compile time from parameters list.
! Supplies the subroutines read_parameters and write_parameters_hdf5.
#include "Hamiltonian_THF42_read_write_parameters.F90"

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

          ! From dynamically generated file "Hamiltonian_THF42_read_write_parameters.F90"
          call read_parameters()

          If (Projector) then
             Write(error_unit,*) 'THF42: only the finite-temperature algorithm is supported (Projector = .false.)'
             Call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif
          If (Ham_U < 0.d0 .or. Ham_Uc1a < 0.d0 .or. Ham_Uc1b < 0.d0) then
             Write(error_unit,*) 'THF42: Ham_U, Ham_Uc1a, Ham_Uc1b must be >= 0 (charge decoupling, sign-free)'
             Call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          endif

          Ltrot  = nint(beta/dtau)
          Thtrot = 0
          N_SUN  = 2
          N_FL   = 1
          Ham_Ucl = [Ham_Uc1a, Ham_Uc1b]

          ! Setup the Bravais lattice and the orbitals
          Call  Ham_Latt

          ! Setup the hopping / single-particle part
          Call  Ham_Hop

          ! Setup the cluster charges and the interaction
          Call  Ham_Clusters
          Call  Ham_V
          Call  Ham_Vdiag

#ifdef MPI
          If (Irank_g == 0) then
#endif
             File_info = "info"
#if defined(TEMPERING)
             write(File_info,'(A,I0,A)') "Temp_",igroup,"/info"
#endif

             Open(newunit=unit_info, file=file_info, status="unknown", position="append")
             Write(unit_info,*) '====================================='
             Write(unit_info,*) 'Model is      : THF42 (4+2 fragile flat-band model, Model II)'
             Write(unit_info,*) 'L1, L2        : ', L1, L2
             Write(unit_info,*) '# of orbitals : ', Ndim
             Write(unit_info,*) 'Symm. decomp  : ', Symm
             Write(unit_info,*) 'Finite temperture version'
             Write(unit_info,*) 'Beta          : ', Beta
             Write(unit_info,*) 'dtau,Ltrot_eff: ', dtau,Ltrot
             Write(unit_info,*) 't_d, t_p      : ', Ham_Td, Ham_Tp
             Write(unit_info,*) 't_r, t_3      : ', Ham_Tr, Ham_T3
             Write(unit_info,*) 'Ham_U         : ', Ham_U
             Write(unit_info,*) 'Ham_Uc1a      : ', Ham_Uc1a
             Write(unit_info,*) 'Ham_Uc1b      : ', Ham_Uc1b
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
          Latt_unit%Orb_pos_p(1, :) = [0.d0, 0.d0]   ! a0
          Latt_unit%Orb_pos_p(2, :) = [0.5d0, 0.d0]  ! a1
          Latt_unit%Orb_pos_p(3, :) = [0.d0, 0.5d0]  ! a2
          Latt_unit%Orb_pos_p(4, :) = [0.d0, 0.d0]   ! a3
          Latt_unit%Orb_pos_p(5, :) = [0.5d0, 0.5d0] ! b0
          Latt_unit%Orb_pos_p(6, :) = [0.d0, 0.d0]   ! b1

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
!> Real-space bonds of h_AB(k) = ( D(k) | R(k) ).  With h_{no1,no2}(k) = sum_delta t_delta e^{-ik.delta}
!> (bond t_delta c^dag_{R,no1} c_{R-delta,no2}), the partner cell is R + n_1 a_1 + n_2 a_2, n = -delta.
!--------------------------------------------------------------------
        Subroutine Set_bonds

          Implicit none
          Integer :: nb

          N_bonds = 13
          Allocate(Bond_no(N_bonds,2), Bond_n(N_bonds,2), Bond_T(N_bonds))
          nb = 0
          ! a0 - b0 : Ham_Td/4 (1+e^{-ikx})(1+e^{-iky}) -> four bonds to the plaquettes around the corner
          nb = nb + 1; Bond_no(nb,:) = [1,5]; Bond_n(nb,:) = [ 0, 0]; Bond_T(nb) =  Ham_Td/4.d0
          nb = nb + 1; Bond_no(nb,:) = [1,5]; Bond_n(nb,:) = [-1, 0]; Bond_T(nb) =  Ham_Td/4.d0
          nb = nb + 1; Bond_no(nb,:) = [1,5]; Bond_n(nb,:) = [ 0,-1]; Bond_T(nb) =  Ham_Td/4.d0
          nb = nb + 1; Bond_no(nb,:) = [1,5]; Bond_n(nb,:) = [-1,-1]; Bond_T(nb) =  Ham_Td/4.d0
          ! a1 - b0 : Ham_Tp/2 (1-e^{-iky}) -> b0 above (+) and below (-) the p_y lobe
          nb = nb + 1; Bond_no(nb,:) = [2,5]; Bond_n(nb,:) = [ 0, 0]; Bond_T(nb) =  Ham_Tp/2.d0
          nb = nb + 1; Bond_no(nb,:) = [2,5]; Bond_n(nb,:) = [ 0,-1]; Bond_T(nb) = -Ham_Tp/2.d0
          ! a2 - b0 : Ham_Tp/2 (1-e^{-ikx}) -> b0 to the right (+) and left (-) of the p_x lobe
          nb = nb + 1; Bond_no(nb,:) = [3,5]; Bond_n(nb,:) = [ 0, 0]; Bond_T(nb) =  Ham_Tp/2.d0
          nb = nb + 1; Bond_no(nb,:) = [3,5]; Bond_n(nb,:) = [-1, 0]; Bond_T(nb) = -Ham_Tp/2.d0
          ! a1 - b1 : Ham_Tr (1-e^{+ikx}) -> the p_y lobes right (+) and left (-) of the corner (ring)
          nb = nb + 1; Bond_no(nb,:) = [2,6]; Bond_n(nb,:) = [ 0, 0]; Bond_T(nb) =  Ham_Tr
          nb = nb + 1; Bond_no(nb,:) = [2,6]; Bond_n(nb,:) = [ 1, 0]; Bond_T(nb) = -Ham_Tr
          ! a2 - b1 : -Ham_Tr (1-e^{+iky}) -> the p_x lobes above (-) and below (+) the corner (ring)
          nb = nb + 1; Bond_no(nb,:) = [3,6]; Bond_n(nb,:) = [ 0, 0]; Bond_T(nb) = -Ham_Tr
          nb = nb + 1; Bond_no(nb,:) = [3,6]; Bond_n(nb,:) = [ 0, 1]; Bond_T(nb) =  Ham_Tr
          ! a3 - b1 : on-site Ham_T3
          nb = nb + 1; Bond_no(nb,:) = [4,6]; Bond_n(nb,:) = [ 0, 0]; Bond_T(nb) =  Ham_T3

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
!> Builds the cluster charges Q_{R,1a}, Q_{R,1b} (site lists and weights).  Sites that coincide on
!> very small lattices are merged (weights added), so that every Op_V acts on distinct sites.
!--------------------------------------------------------------------
        Subroutine Ham_Clusters

          Implicit none

          Integer :: I, nc, n, m, Ns, N_raw
          Integer :: P_raw(N_cl_max)
          Real (Kind=Kind(0.d0)) :: W_raw(N_cl_max)

          Allocate(Cl_P(N_cl_types,Latt%N,N_cl_max), Cl_W(N_cl_types,Latt%N,N_cl_max))
          Cl_P = 0; Cl_W = 0.d0; Cl_N = 0
          Do nc = 1,N_cl_types
             Do I = 1,Latt%N
                select case (nc)
                case (1)  ! @1a: a0(R), a3(R), b1(R); a1(R), a1(R-a_1), a2(R), a2(R-a_2)
                   P_raw = [ Invlist(I,1), Invlist(I,4), Invlist(I,6), Invlist(I,2), Invlist(Latt%nnlist(I,-1,0),2), &
                        &    Invlist(I,3), Invlist(Latt%nnlist(I,0,-1),3) ]
                   W_raw = [ 1.d0, 1.d0, 1.d0, 0.5d0, 0.5d0, 0.5d0, 0.5d0 ]
                   N_raw = 7
                case (2)  ! @1b: b0(R); a1(R), a1(R+a_2), a2(R), a2(R+a_1)
                   P_raw(1:5) = [ Invlist(I,5), Invlist(I,2), Invlist(Latt%nnlist(I,0,1),2), &
                        &         Invlist(I,3), Invlist(Latt%nnlist(I,1,0),3) ]
                   W_raw(1:5) = [ 1.d0, 0.5d0, 0.5d0, 0.5d0, 0.5d0 ]
                   N_raw = 5
                end select
                ! merge coinciding sites
                Ns = 0
                Do n = 1,N_raw
                   m = findloc(Cl_P(nc,I,1:Ns), P_raw(n), dim=1)
                   If (m == 0) then
                      Ns = Ns + 1
                      Cl_P(nc,I,Ns) = P_raw(n)
                      Cl_W(nc,I,Ns) = W_raw(n)
                   else
                      Cl_W(nc,I,m) = Cl_W(nc,I,m) + W_raw(n)
                   endif
                Enddo
                Cl_N(nc) = Ns
             Enddo
          Enddo

        end Subroutine Ham_Clusters

!--------------------------------------------------------------------
!> @brief
!> Sets the interaction.  Every term is a perfect square U_k/2 (V_k)^2 of a charge
!>    V_k = sum_sigma [ sum_{s} w_s c^dag_{P_s,sigma} c_{P_s,sigma} + alpha ],  alpha = -1/2 sum_s w_s,
!> encoded as Op_V with O = diag(w), g = sqrt(-Dtau*U_k/2) (imaginary for U_k > 0), type = 2.
!> For a single site with w = 1 this is exactly Predefined_Int_U_SUN with N_SUN = 2.
!--------------------------------------------------------------------
        Subroutine Ham_V

          Implicit none

          Integer :: nf, I, nc, n, N_ops, nop

          N_ops = 0
          If (Ham_U > 0.d0) N_ops = N_ops + Ndim
          Do nc = 1,N_cl_types
             If (Ham_Ucl(nc) > 0.d0) N_ops = N_ops + Latt%N
          Enddo
          Allocate(Op_V(N_ops,N_FL))

          nf  = 1
          nop = 0
          If (Ham_U > 0.d0) then
             Do I = 1,Ndim
                nop = nop + 1
                Call Op_make(Op_V(nop,nf), 1)
                Op_V(nop,nf)%P(1)   = I
                Op_V(nop,nf)%O(1,1) = cmplx(1.d0, 0.d0, kind(0.D0))
                Op_V(nop,nf)%g      = SQRT(CMPLX(-DTAU*Ham_U/2.d0, 0.D0, kind(0.D0)))
                Op_V(nop,nf)%alpha  = cmplx(-0.5d0, 0.d0, kind(0.D0))
                Op_V(nop,nf)%type   = 2
                Call Op_set( Op_V(nop,nf) )
             Enddo
          endif
          Do nc = 1,N_cl_types
             If (Ham_Ucl(nc) <= 0.d0) cycle
             Do I = 1,Latt%N
                nop = nop + 1
                Call Op_make(Op_V(nop,nf), Cl_N(nc))
                Do n = 1,Cl_N(nc)
                   Op_V(nop,nf)%P(n)   = Cl_P(nc,I,n)
                   Op_V(nop,nf)%O(n,n) = cmplx(Cl_W(nc,I,n), 0.d0, kind(0.D0))
                Enddo
                Op_V(nop,nf)%g      = SQRT(CMPLX(-DTAU*Ham_Ucl(nc)/2.d0, 0.D0, kind(0.D0)))
                Op_V(nop,nf)%alpha  = cmplx(-0.5d0*sum(Cl_W(nc,I,1:Cl_N(nc))), 0.d0, kind(0.D0))
                Op_V(nop,nf)%type   = 2
                Call Op_set( Op_V(nop,nf) )
             Enddo
          Enddo

        end Subroutine Ham_V

!--------------------------------------------------------------------
!> @brief
!> Diagonal of the interaction matrix V of H_V = 1/2 sum_IJ V_IJ (n_I-1)(n_J-1),
!>    V_IJ = Ham_U delta_IJ + sum_{nc,R} Ham_Ucl(nc) w_I w_J  (I,J in cluster (nc,R), merged weights).
!--------------------------------------------------------------------
        Subroutine Ham_Vdiag

          Implicit none

          Integer :: nc, I, n

          Allocate(V_diag(Ndim))
          V_diag = Ham_U
          Do nc = 1,N_cl_types
             If (Ham_Ucl(nc) == 0.d0) cycle
             Do I = 1,Latt%N
                Do n = 1,Cl_N(nc)
                   V_diag(Cl_P(nc,I,n)) = V_diag(Cl_P(nc,I,n)) + Ham_Ucl(nc)*Cl_W(nc,I,n)**2
                Enddo
             Enddo
          Enddo

        end Subroutine Ham_Vdiag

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
                N = 1+N_cl_types;   Filename ="Pot_parts"     ! (on-site, cluster@1a, cluster@1b)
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
!>   <(n_I-1)(n_J-1)>          = 4 g_I g_J + 2 GRC(I,J,1) GR(I,J,1) - 2 g_I - 2 g_J + 1
!> so that <H_V> = sum_i U/2 <(n_i-1)^2> + sum_{R,c} U_c/2 sum_{s,t} w_s w_t <(n_s-1)(n_t-1)>.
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
          Complex (Kind=Kind(0.d0)) :: Zrho, Zkin, ZPot, ZP,ZS, ZPot_parts(1+N_cl_types)
          Complex (Kind=Kind(0.d0)) :: Zdocc(Latt_unit%Norb)
          Integer :: I, J, nf, nc, n, m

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

          ! Potential energy <H_V>, split into on-site and cluster parts
          ZPot_parts = cmplx(0.d0, 0.d0, kind(0.D0))
          Do I = 1,Ndim
             ZPot_parts(1) = ZPot_parts(1) + Ham_U/2.d0 * Znn(I,I)
          Enddo
          Do nc = 1,N_cl_types
             If (Ham_Ucl(nc) == 0.d0) cycle
             Do I = 1,Latt%N
                Do n = 1,Cl_N(nc)
                   Do m = 1,Cl_N(nc)
                      ZPot_parts(1+nc) = ZPot_parts(1+nc) + Ham_Ucl(nc)/2.d0 * Cl_W(nc,I,n)*Cl_W(nc,I,m) &
                           &                               * Znn(Cl_P(nc,I,n), Cl_P(nc,I,m))
                   Enddo
                Enddo
             Enddo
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
!> For one field configuration Wick's theorem gives F(tau) = M(tau) G(tau) exactly, with
!>    M_IJ = delta_IJ [ sum_L V_IL (nbar_L - 1) + V_II/2 ] - V_IJ rho_IJ,
!>    rho_IJ = <c^dag_J c_I>_tau = delta_IJ - GTT(I,J),   nbar_L = N_SUN rho_LL.
!> Stored (in the convention of "Green", which stores GT0 = -G):  SigmaG = M * GT0  (= -F),
!> so that Sigma(k,iv) = SigmaG(k,iv) * Green(k,iv)^{-1}  (orbital matrices).
!> See "Estimator for THF31/THF42" in the THF_AND_DMFT notes; checked by code/alf_bench/f_estimator_check.py.
!--------------------------------------------------------------------
        Subroutine Obs_tau_SigmaG_measure(NT, GT0, GTT, ZS, ZP, Obs)

          Implicit none

          Integer,                   Intent(In)    :: NT
          Complex (Kind=Kind(0.d0)), Intent(In)    :: GT0(Ndim,Ndim,N_FL), GTT(Ndim,Ndim,N_FL), ZS, ZP
          Type (Obser_Latt),         Intent(inout) :: Obs

          ! Local
          Complex (Kind=Kind(0.d0)), allocatable :: X(:,:), Zd(:), Znbar(:)
          Complex (Kind=Kind(0.d0)) :: ZQ, Zrho
          Integer :: I, J, nc, R, n, m, In, Im, no_I, no_J, imj

          ! Count and average sign
          If (NT == 0 ) then
             Obs%N        = Obs%N + 1
             Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))
          endif

          Allocate(X(Ndim,Ndim), Zd(Ndim), Znbar(Ndim))

          ! nbar_I = N_SUN rho_II;  Hartree + contact part of the diagonal of M (on-site U)
          Do I = 1,Ndim
             Znbar(I) = dble(N_SUN)*(1.d0 - GTT(I,I,1))
             Zd(I)    = Ham_U*(Znbar(I) - 1.d0) + 0.5d0*V_diag(I)
          Enddo
          ! Hartree part of the clusters: Zd(I) += U_c w_I Q_c,  Q_c = sum_m w_m (nbar_m - 1)
          Do nc = 1,N_cl_types
             If (Ham_Ucl(nc) == 0.d0) cycle
             Do R = 1,Latt%N
                ZQ = cmplx(0.d0, 0.d0, kind(0.D0))
                Do m = 1,Cl_N(nc)
                   ZQ = ZQ + Cl_W(nc,R,m)*(Znbar(Cl_P(nc,R,m)) - 1.d0)
                Enddo
                Do n = 1,Cl_N(nc)
                   Zd(Cl_P(nc,R,n)) = Zd(Cl_P(nc,R,n)) + Ham_Ucl(nc)*Cl_W(nc,R,n)*ZQ
                Enddo
             Enddo
          Enddo

          ! X = M * GT0:  diagonal part, including the on-site exchange -U rho_II
          Do I = 1,Ndim
             X(I,:) = (Zd(I) - Ham_U*(1.d0 - GTT(I,I,1)))*GT0(I,:,1)
          Enddo
          ! Cluster exchange: -U_c w_n w_m rho_{nm} GT0(m,:)
          Do nc = 1,N_cl_types
             If (Ham_Ucl(nc) == 0.d0) cycle
             Do R = 1,Latt%N
                Do n = 1,Cl_N(nc)
                   In = Cl_P(nc,R,n)
                   Do m = 1,Cl_N(nc)
                      Im   = Cl_P(nc,R,m)
                      Zrho = -GTT(In,Im,1)
                      If (In == Im) Zrho = Zrho + 1.d0
                      X(In,:) = X(In,:) - Ham_Ucl(nc)*Cl_W(nc,R,n)*Cl_W(nc,R,m)*Zrho*GT0(Im,:,1)
                   Enddo
                Enddo
             Enddo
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

          Deallocate(X, Zd, Znbar)

        end Subroutine Obs_tau_SigmaG_measure

    end submodule ham_THF42_smod
