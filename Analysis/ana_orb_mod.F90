!  ana_orb_mod -- orbital-resolved companion to ALF's ana_mod::ana_tau.
!
!  NOT part of upstream ALF.  Added on the DecoratedGrapheneClaude branch so
!  that the core analysis (ana_mod.F90, errors_mod.F90) stays untouched.
!
!  WHY:  ana_mod::ana_tau hands the bins to Errors::COV without Weights, and
!  that branch of COV (COVJS_C_BG_Weights) contracts the orbital indices to a
!  TRACE before doing any statistics.  Every time-displaced output of
!  ana.out / ana_hdf5.out (Y_kx_ky/g_dat, Y_R0/g_dat) is therefore Tr_orb Y,
!  and Y_tauJK is the full sum over (a,b).  The bins themselves carry the full
!  (a,b) matrix.
!
!  WHAT:  Cov_tau_orb first calls the ORIGINAL ana_tau (so every original
!  output file is produced, byte for byte), then repeats the same analysis
!  without the contraction, one orbital pair (a,b) at a time:
!
!     Y_kx_ky/g_dat_<a>_<b>   same k-points and header as g_dat
!     Y_R0/g_dat_<a>_<b>      local (r = 0) version
!     Y_tauJK_orb             chi_ab(q), all q
!
!  Columns of g_dat_<a>_<b>:  tau  Re<Y_ab>  err(Re)  Im<Y_ab>  err(Im)
!  (the original g_dat writes only tau, Re, err(Re)).  With N_Cov = 1 the
!  real-part covariance follows, as in the original.  Fortran list-directed
!  reads of three values per line (e.g. Max_SAC) still work on these files.
!
!  Statistics:  cov_pair below is COVJS_C_BG_Rebin_Weights restricted to one
!  (a,b) entry -- same skip/rebin, same sign reweighting, same jackknife, same
!  background treatment, with the background product BG_a*BG_b in place of
!  BG_n^2.  Consequence (used as a check):  sum_a <Y_aa> reproduces the
!  original traced mean exactly; errors do not add (correlated entries).
!
!  Conventions inherited unchanged from ana_tau:
!   * PH-type channels (PH, P_PH, PH_C) are averaged entry-wise over
!     (k,tau) and conj of (-k, beta-tau) and kept for tau in [0, beta/2].
!     For Hermitian O_a this identity holds entry by entry, since
!     C_ab(k,tau)^* = C_ba(k,tau) and C_ab(k,beta-tau) = C_ba(-k,tau).
!   * Only k with kx, ky >= 0 get a directory.  Extended_Zone outputs are
!     left to the original routine (they are a weighted orbital sum anyway).
!
!  Susceptibility error: the original prints sqrt() of the COMPLEX covariance
!  for both Re and Im.  Here err(Re) = sqrt(Re cov), err(Im) = sqrt(|Im cov|),
!  i.e. the separate real/imag jackknife errors.  Means are identical.

module ana_orb_mod
   Use Natural_Constants, only: Eps_small, Eps_convergence
   use iso_fortran_env,   only: error_unit
   Use Files_mod,         only: str_to_upper
   Use Errors,            only: ERRCALC
   Use Lattices_v3,       only: Unit_cell, Lattice, Inv_K
   Use ana_mod,           only: ana_tau, read_latt, read_latt_hdf5
   implicit none
   private
   public :: Cov_tau_orb, cov_pair

   integer, parameter :: dp = kind(0.d0)

contains

   subroutine Cov_tau_orb(name_obs, filename_h5)
      Character (len=*), intent(in) :: name_obs
      Character (len=*), intent(in), optional :: filename_h5

      Character (len=64) :: name_obs2
      Real    (dp), allocatable :: sgn(:)
      Complex (dp), pointer :: Bins_raw(:,:,:,:,:), Bins0_raw(:,:)
      Type (Lattice)   :: Latt
      Type (Unit_cell) :: Latt_unit
      real    (dp)     :: dtau
      Character (len=:), allocatable :: Channel
      Integer :: i

      i = len(trim(name_obs)) - 4
      name_obs2 = name_obs(:i)

      if (present(filename_h5)) then
         call read_latt_hdf5(filename_h5, name_obs, sgn, bins_raw, bins0_raw, Latt, Latt_unit, dtau, Channel)
      else
         call read_latt(name_obs, sgn, bins_raw, bins0_raw, Latt, Latt_unit, dtau, Channel)
      endif

      Write(6,*) 'Channel is ', Channel

      ! 1) the untouched original: g_dat, R0/g_dat, _tauJK (all orbital-contracted)
      call ana_tau(name_obs2, sgn, bins_raw, bins0_raw, Latt, Latt_unit, dtau, Channel)
      ! 2) the same analysis, one orbital pair at a time
      call ana_tau_orb(name_obs2, sgn, bins_raw, bins0_raw, Latt, Latt_unit, dtau, Channel)
   end subroutine Cov_tau_orb


   subroutine ana_tau_orb(name_obs, sgn, bins_raw, bins0_raw, Latt, Latt_unit, dtau, Channel)
      Character (len=*), intent(in) :: name_obs
      Real    (dp), allocatable, intent(in) :: sgn(:)
      Complex (dp), pointer    , intent(in) :: Bins_raw(:,:,:,:,:)   ! (k, tau, a, b, bin)
      Complex (dp), pointer    , intent(in) :: Bins0_raw(:,:)        ! (a, bin)
      Type (Lattice)           , intent(in) :: Latt
      Type (Unit_cell)         , intent(in) :: Latt_unit
      Real    (dp)             , intent(in) :: dtau
      Character (len=*)        , intent(in) :: Channel

      Logical :: PartHole, L_Back, Extended_Zone
      Character (len=128) :: File_out, command, dir_k
      Character (len=64)  :: xk1_str, xk2_str
      Real    (dp), parameter :: Zero = Eps_small
      Integer :: N_skip, N_rebin, N_Cov, N_Back, N_auto, N_BZ_Zones
      Integer :: Nbins, LT, Lt_eff, n_mk, Norb
      Integer :: nb, no, no1, no2, n, nt, ierr
      Complex (dp) :: Z
      Real    (dp), allocatable :: Phase(:), Xk_p(:,:), Xk_p1(:)
      Complex (dp), allocatable :: V_help_loc(:,:,:,:), Bins_help(:,:,:,:), V_help_suscep(:,:,:,:)
      Complex (dp), allocatable :: Background(:,:), Xmean(:), Xcov(:,:), X1(:), C1(:,:)

      NAMELIST /VAR_errors/ n_skip, N_rebin, N_Cov, N_Back, N_auto, N_BZ_Zones, Extended_Zone

      PartHole = .false.
      if (str_to_upper(Channel) == 'PH' .or. str_to_upper(Channel) == 'P_PH' .or. &
          str_to_upper(Channel) == 'PH_C') PartHole = .true.

      ! Same defaults and namelist as ana_mod::ana_tau
      N_skip = 1; N_rebin = 1; N_Back = 1; N_auto = 0; N_Cov = 0
      Extended_Zone = .false.; N_BZ_Zones = Latt_unit%Norb
      OPEN(UNIT=5, FILE='parameters', STATUS='old', ACTION='read', IOSTAT=ierr)
      IF (ierr /= 0) THEN
         Write(error_unit,*) 'unable to open <parameters>', ierr
         error stop 1
      END IF
      READ(5, NML=VAR_errors)
      CLOSE(5)

      Nbins = size(bins_raw,5) - N_skip
      LT    = size(bins_raw,2)
      if (Nbins/N_rebin < 2) then
         Write(error_unit,*) "Effective # of bins smaller than 2. Analysis impossible!"
         error stop 1
      endif

      if (PartHole .and. mod(Lt-1,2) == 0) then
         Lt_eff = (Lt-1)/2 + 1
      elseif (PartHole) then
         Lt_eff = Lt/2
      else
         Lt_eff = Lt
      endif

      Norb = Latt_unit%Norb
      Allocate( Phase(Nbins), Xk_p(2,Latt%N), Xk_p1(2), &
           &    V_help_loc(Lt_eff,Norb,Norb,Nbins), Bins_help(Lt_eff,Norb,Norb,Nbins), &
           &    Background(Norb,Nbins), Xmean(Lt_eff), Xcov(Lt_eff,Lt_eff) )

      do n = 1, Latt%N
         xk_p(:,n) = dble(Latt%listk(n,1))*Latt%b1_p + dble(Latt%listk(n,2))*Latt%b2_p
      enddo
      do nb = 1, Nbins
         Phase(nb) = sgn(nb+N_skip)
      enddo

      ! ---- time displaced, k-resolved ------------------------------------
      do nb = 1, Nbins
         do no = 1, Norb
            Background(no,nb) = bins0_raw(no,nb+N_skip)*sqrt(dble(Latt%N))
         enddo
      enddo
      V_help_loc = cmplx(0.d0, 0.d0, dp)

      do n = 1, Latt%N
         Xk_p1 = -xk_p(:,n)
         n_mk  = Inv_K(Xk_p1, Latt)
         do nb = 1, Nbins
            do no2 = 1, Norb
               do no1 = 1, Norb
                  do nt = 1, Lt_eff
                     if (PartHole) then
                        bins_help(nt,no1,no2,nb) = ( bins_raw(n,nt,no1,no2,nb+N_skip) + &
                             & conjg(bins_raw(n_mk,Lt-nt+1,no1,no2,nb+N_skip)) ) / cmplx(2.d0, 0.d0, dp)
                     else
                        bins_help(nt,no1,no2,nb) = bins_raw(n,nt,no1,no2,nb+N_skip)
                     endif
                     V_help_loc(nt,no1,no2,nb) = V_help_loc(nt,no1,no2,nb) + bins_help(nt,no1,no2,nb)
                  enddo
               enddo
            enddo
         enddo

         if (xk_p(1,n) >= -Zero .and. xk_p(2,n) >= -Zero) then
            L_back = ( sqrt(xk_p(1,n)**2 + xk_p(2,n)**2) < Eps_convergence .and. N_Back == 1 )
            write(xk1_str, "(F5.2)") abs(xk_p(1,n))
            write(xk2_str, "(F5.2)") abs(xk_p(2,n))
            write(dir_k, '(A,"_",A,"_",A)') trim(name_obs), trim(adjustl(xk1_str)), trim(adjustl(xk2_str))
            write(command, '("mkdir -p ",A)') trim(dir_k)
            CALL EXECUTE_COMMAND_LINE(command)
            do no1 = 1, Norb
               do no2 = 1, Norb
                  call cov_pair(bins_help, Phase, Xcov, Xmean, Background, L_back, N_rebin, no1, no2)
                  write(File_out, '(A,"/g_dat_",I0,"_",I0)') trim(dir_k), no1, no2
                  call write_gdat(File_out, Xmean, Xcov, Lt_eff, Nbins/N_rebin, &
                       &          real(lt-1,dp)*dtau, Norb, Channel, dtau, N_Cov)
               enddo
            enddo
         endif
      enddo

      ! ---- time displaced, r = 0 -----------------------------------------
      do nb = 1, Nbins
         do no = 1, Norb
            Background(no,nb) = bins0_raw(no,nb+N_skip)
         enddo
      enddo
      V_help_loc = V_help_loc/dble(Latt%N)
      L_Back = (N_Back == 1)
      write(command, '("mkdir -p ",A,"_R0")') trim(name_obs)
      CALL EXECUTE_COMMAND_LINE(command)
      do no1 = 1, Norb
         do no2 = 1, Norb
            call cov_pair(V_help_loc, Phase, Xcov, Xmean, Background, L_back, N_rebin, no1, no2)
            write(File_out, '(A,"_R0/g_dat_",I0,"_",I0)') trim(name_obs), no1, no2
            call write_gdat(File_out, Xmean, Xcov, Lt_eff, Nbins/N_rebin, &
                 &          real(lt-1,dp)*dtau, Norb, Channel, dtau, N_Cov)
         enddo
      enddo
      Deallocate(Xmean, Xcov, V_help_loc)

      ! ---- susceptibilities chi_ab(q) = int_0^beta C_ab(q,tau) -----------
      Allocate( V_help_suscep(1,Norb,Norb,Nbins), X1(1), C1(1,1) )
      Z = Latt%N*(Lt_eff-1)
      if (PartHole) Z = Z*cmplx(2.d0, 0.d0, dp)
      Z = sqrt(Z)
      do nb = 1, Nbins
         do no = 1, Norb
            Background(no,nb) = bins0_raw(no,nb+N_skip)*Z
         enddo
      enddo
      write(File_out, '(A,"_tauJK_orb")') trim(name_obs)
      Open(Unit=33, File=File_out, status="unknown")
      Write(33,'(A)') '# qx qy a b Re(chi_ab) err(Re) Im(chi_ab) err(Im)'
      do n = 1, Latt%N
         V_help_suscep = cmplx(0.d0, 0.d0, dp)
         do nb = 1, Nbins
            do nt = 1, Lt_eff-1
               do no = 1, Norb
                  do no1 = 1, Norb
                     V_help_suscep(1,no,no1,nb) = V_help_suscep(1,no,no1,nb) + cmplx(0.5d0, 0.d0, dp) * &
                          & ( bins_raw(n,nt,no,no1,nb+N_skip) + bins_raw(n,nt+1,no,no1,nb+N_skip) )
                  enddo
               enddo
            enddo
         enddo
         if (PartHole) V_help_suscep = V_help_suscep*cmplx(2.d0, 0.d0, dp)
         L_back = ( sqrt(Xk_p(1,n)**2 + Xk_p(2,n)**2) < Eps_convergence .and. N_Back == 1 )
         do no1 = 1, Norb
            do no2 = 1, Norb
               call cov_pair(V_help_suscep, Phase, C1, X1, Background, L_back, N_rebin, no1, no2)
               Write(33, '(2(E26.17E3),2(I4),4(E26.17E3))') Xk_p(1,n), Xk_p(2,n), no1, no2, &
                    & dble(X1(1))*dtau, sqrt(abs(dble(C1(1,1))))*dtau, &
                    & aimag(X1(1))*dtau, sqrt(abs(aimag(C1(1,1))))*dtau
            enddo
         enddo
      enddo
      Close(33)

      Deallocate( Phase, Xk_p, Xk_p1, Bins_help, Background, V_help_suscep, X1, C1 )
   end subroutine ana_tau_orb


   subroutine write_gdat(File_out, Xmean, Xcov, Lt_eff, nbins_eff, beta, Norb, Channel, dtau, N_Cov)
      Character (len=*), intent(in) :: File_out, Channel
      Complex (dp),      intent(in) :: Xmean(:), Xcov(:,:)
      Integer,           intent(in) :: Lt_eff, nbins_eff, Norb, N_Cov
      Real    (dp),      intent(in) :: beta, dtau
      Integer :: nt, nt1

      Open(Unit=10, File=File_out, status="unknown")
      ! header identical to the original g_dat
      Write(10, '(2(I11), E26.17E3, I11," ", A)') Lt_eff, nbins_eff, beta, Norb, trim(Channel)
      do nt = 1, Lt_eff
         Write(10, '(5(E26.17E3))') dble(nt-1)*dtau, dble(Xmean(nt)), sqrt(abs(dble(Xcov(nt,nt)))), &
              &                     aimag(Xmean(nt)), sqrt(abs(aimag(Xcov(nt,nt))))
      enddo
      If (N_Cov == 1) Then
         Do nt = 1, Lt_eff
            Do nt1 = 1, Lt_eff
               Write(10, '(E25.17E3)') dble(Xcov(nt,nt1))
            Enddo
         Enddo
      Endif
      close(10)
   end subroutine write_gdat


   subroutine cov_pair(Gr_in, Sgn, XCOV, XMEAN, Background, L_Back, Nrebin, na, nb_)
      ! Errors::COVJS_C_BG_Rebin_Weights (no Weights), for the single entry
      ! (na, nb_) instead of the trace.  Line-for-line the same jackknife.
      !   Gr_in(tau, n, m, bin) ; Sgn(bin) ; Background(n, bin)
      !   Xmean(tau) = <Gr(tau,na,nb_)>/<sign> - <BG_na><BG_nb_>/<sign>^2   (if L_Back)
      Complex (dp), intent(in)  :: Gr_in(:,:,:,:)
      Real    (dp), intent(in)  :: Sgn(:)
      Complex (dp), intent(in)  :: Background(:,:)
      Logical,      intent(in)  :: L_Back
      Integer,      intent(in)  :: Nrebin, na, nb_
      Complex (dp), intent(out) :: XMEAN(:), XCOV(:,:)

      Complex (dp), allocatable :: GR(:,:), BGa(:), BGb(:)
      Real    (dp), allocatable :: S1(:), HLP(:), HLP1(:,:), XMEAN_R(:)
      Complex (dp) :: Z, tmp, BGME_a, BGME_b, BGJ_a, BGJ_b
      Real    (dp) :: X, Y, XM, XERR, Xhelp, Yhelp
      Integer :: NTDM, NDATA, NDATA0, N, NC, NB, NT, NT1, NTH

      NTDM   = size(Gr_in,1)
      NDATA0 = size(Gr_in,4)
      NDATA  = NDATA0/Nrebin
      if (size(XCOV,1) /= size(XCOV,2) .or. size(XCOV,1) /= NTDM) then
         write(error_unit,*) 'cov_pair: XCOV has wrong shape'
         error stop 1
      endif

      ! rebin (identity for Nrebin = 1)
      allocate( GR(NTDM,NDATA), BGa(NDATA), BGb(NDATA), S1(NDATA) )
      GR = cmplx(0.d0, 0.d0, dp); BGa = GR(1,1); BGb = GR(1,1); S1 = 0.d0
      NC = 0
      do N = 1, NDATA
         do NB = 1, Nrebin
            NC = NC + 1
            S1(N)  = S1(N)  + Sgn(NC)
            GR(:,N) = GR(:,N) + Gr_in(:,na,nb_,NC)
            BGa(N) = BGa(N) + Background(na,NC)
            BGb(N) = BGb(N) + Background(nb_,NC)
         enddo
      enddo
      S1 = S1/dble(Nrebin)
      GR  = GR /cmplx(dble(Nrebin), 0.d0, dp)
      BGa = BGa/cmplx(dble(Nrebin), 0.d0, dp)
      BGb = BGb/cmplx(dble(Nrebin), 0.d0, dp)

      allocate( HLP(NDATA), HLP1(NTDM,NDATA), XMEAN_R(NTDM) )
      XMEAN = cmplx(0.d0, 0.d0, dp)
      XCOV  = cmplx(0.d0, 0.d0, dp)
      BGME_a = sum(BGa)
      BGME_b = sum(BGb)

      do NTH = 1, 2
         Z = cmplx(1.d0, 0.d0, dp)
         if (NTH == 2) Z = cmplx(0.d0, -1.d0, dp)
         do NT = 1, NTDM
            Xhelp = 0.d0
            Yhelp = 0.d0
            do NB = 1, NDATA
               Xhelp = Xhelp + dble(Z*GR(NT,NB))
               Yhelp = Yhelp + S1(NB)
            enddo
            do NB = 1, NDATA
               Y = Yhelp - S1(NB)
               BGJ_a = BGME_a - BGa(NB)
               BGJ_b = BGME_b - BGb(NB)
               tmp = cmplx(0.d0, 0.d0, dp)
               if (L_Back) tmp = BGJ_a*BGJ_b/Y
               X = Xhelp - dble(Z*GR(NT,NB)) - dble(Z*tmp)
               HLP1(NT,NB) = X/Y
               HLP (NB)    = X/Y
            enddo
            call ERRCALC(HLP, XM, XERR)
            XMEAN(NT)   = XMEAN(NT) + conjg(Z)*XM
            XMEAN_R(NT) = XM
         enddo
         do NT = 1, NTDM
            do NT1 = 1, NTDM
               X = 0.d0
               do NB = 1, NDATA
                  X = X + (HLP1(NT,NB)-XMEAN_R(NT))*(HLP1(NT1,NB)-XMEAN_R(NT1))
               enddo
               X = X/dble(NDATA)
               XCOV(NT,NT1) = XCOV(NT,NT1) + conjg(Z)*X*dble(NDATA)
            enddo
         enddo
      enddo

      deallocate( GR, BGa, BGb, S1, HLP, HLP1, XMEAN_R )
   end subroutine cov_pair

end module ana_orb_mod
