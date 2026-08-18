!
! =======================================================================
!
!                        MODULE tovSolverIo
!
! =======================================================================
!
!
!
! --------------------------NOTES----------------------------------------
!
!  Calculate the meta equation of state
!
!
! --------------------Public subroutines---------------------------------
!
!
! -----------------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 15-11-2021
! Latest revision - 15-11-2021
! -----------------------------------------------------------------------
!
module tovSolverIo
  !
  ! This is my **super** module and its description
  !
  use acc; use cst; use commType;
  use tovSolverCore
  use tovSolverType
  !
  implicit none
  !
  public &
       tovSolver_write_tov_loopden_py, &
       tovSolver_write_tov_loopden, &
       tovSolver_read_inputs, &
       tovSolver_read_eos_py, &
       tovSolver_read_eos, &
       tovSolver_setup_fname
  !
  private
  !
contains
  !
  ! *********************************************************************
  ! *********************************************************************
  !                     PUBLIC SUBROUTINES
  ! *********************************************************************
  ! *********************************************************************
  !
  !
  ! =====================================================================
  ! =====================================================================
  !   SOLVE THE TOV EQUATIONS LOOPING OVER THE CENTRAL DENSITY
  ! =====================================================================
  ! =====================================================================
  !
  subroutine tovSolver_write_tov_loopden_py(anbc, nnbc, eosform, eqdif, &
       & method, domi, dotd, dradmin, dradmax, brad, nbexit, pressMin, &
       & aom0, nbmax, rhomin, rhomax, rhocc, rhodrip, aeos, neos, atov, &
       & afail)
    !
    ! Description
    !
    use tovSolverEuler;
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    real (kind=pr), dimension(nnbc), intent(in) :: anbc
    integer,                         intent(in) :: nnbc
    character (len=common_length_3), intent(in) :: eosform
    character (len=common_length_6), intent(in) :: eqdif, method
    character (len=common_length_1), intent(in) :: domi, dotd
    real (kind=pr),                  intent(in) :: dradmin, dradmax, brad
    real (kind=pr),                  intent(in) :: nbexit, pressMin
    real (kind=pr),                  intent(in) :: aom0
    !
    real (kind=pr),                    intent(in) :: nbmax, rhomin, rhomax
    real (kind=pr),                    intent(in) :: rhocc, rhodrip
    real (kind=pr), dimension(neos,5), intent(in) :: aeos
    integer,                           intent(in) :: neos
    !
    ! ---------------------
    ! OUTPUT VARIABLE
    ! ---------------------
    !
    real (kind=pr), dimension(tovSolver_nden,tov_nvar), intent(out) :: atov
    integer,        dimension(2),                 intent(out) :: afail
    !
    ! ---------------------
    ! LOCAL VARIABLE
    ! ---------------------
    !
    TYPE (TY_TOV_inputs)  :: tovSolver_inp 
    TYPE (TY_TOV_eos)     :: tovSolver_eos
    TYPE (TY_TOV_spline)  :: tovSolver_spline
    !
    TYPE (TY_TOV_outputs)     :: tov
    TYPE (TY_TOVROT_outputs)  :: tov_rot
    TYPE (TY_TOVTD_outputs)   :: tov_td
    !
    logical :: lcrust, lcs2
    !
    real (kind=pr) :: nbc, nbcmax !, nbcstep, nbcmin
    integer        :: inbc, iden
    !
    real (kind=pr) :: xm, xr, xdis, dm
    real (kind=pr) :: xm0, xr0, pc0, rhoc0, dm0
    real (kind=pr) :: stab
    !
    !logical        :: l_massmax, l_stab, l_weird
    !
    integer        :: im, im0
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb) write(*,*)" - enter tovSolver_write_tov_loopden_py"
    !
    ! INPUTS
    !
    tovSolver_inp%eosform    = eosform
    !
    tovSolver_inp%eqdif    = eqdif
    tovSolver_inp%method   = method
    tovSolver_inp%domi    = domi
    tovSolver_inp%dotd    = dotd
    !
    tovSolver_inp%dradmax   = dradmax
    tovSolver_inp%dradmin   = dradmin
    tovSolver_inp%brad      = brad
    tovSolver_inp%nbc       = nbc
    tovSolver_inp%nbexit    = nbexit
    tovSolver_inp%pressMin  = pressMin
    !
    tovSolver_inp%aom0      = aom0
    !
    ! setup lcrust, lcs2 true/false triggering the calculation of crust thickness
    !
    if (tovSolver_inp%eosform.eq."com") then
       !
       lcrust=.true.
       lcs2=.true.
       !
    elseif (tovSolver_inp%eosform.eq."lor") then
       !
       lcrust=.false.
       lcs2=.false.
       !
    elseif (tovSolver_inp%eosform.eq."tov") then
       !
       lcrust=.true.
       lcs2=.true.
       !
    elseif (tovSolver_inp%eosform.eq."iof") then
       !
       lcrust=.true.
       lcs2=.false.
       !
    elseif (tovSolver_inp%eosform.eq."own") then
       !
       lcrust=.true.
       lcs2=.true.
       !
    else
       write(*,*) "eosform not understood"
       write(*,*) "tovSolver_inp%eosform:",tovSolver_inp%eosform,"."
       stop
    endif
    !
    ! EOS
    !
    tovSolver_eos%neos    = neos
    tovSolver_eos%nbmax   = nbmax
    tovSolver_eos%rhomin  = rhomin
    tovSolver_eos%rhomax  = rhomax
    tovSolver_eos%rhocc   = rhocc
    tovSolver_eos%rhodrip = rhodrip
    tovSolver_eos%eosform = eosform
    if (lverb) write(*,*)"iden, LogNba(iden), LogRho(iden), LogPre(iden)"
    do iden = 1, neos
       tovSolver_eos%EosLogNba(iden)      = aeos(iden,1)
       tovSolver_eos%EosLogRho(iden)      = aeos(iden,2)
       tovSolver_eos%EosLogPre(iden)      = aeos(iden,3)
       if (lcs2) tovSolver_eos%EosLogCs2(iden) = aeos(iden,4)
       tovSolver_eos%EosLogEnthalpy(iden) = aeos(iden,5)
!       if (lverb) write(*,*)iden,aeos(iden,:)
       if (lverb) write(*,*)iden,tovSolver_eos%EosLogNba(iden), &
            & tovSolver_eos%EosLogRho(iden),tovSolver_eos%EosLogPre(iden)
    enddo
    !
    ! spline EOS
    !
    call tovSolver_spline_eos(tovSolver_eos, lcs2, tovSolver_spline)
    !
    ! =====================
    ! LOOP OVER INPUT ARRAY: anbc
    ! =====================
    !
    ! Define boundaries for the loop over the density
    !
    nbcmax = 10**tovSolver_eos%EosLogNba( tovSolver_eos%neos )
    if (nbcmax.gt.2.0) nbcmax=2.0
    if (lverb) write(*,*)"  nbcmax ",nbcmax
    !
    if (lverb) then
       if (tovSolver_inp%domi.eq."y".and.tovSolver_inp%dotd.eq."y") then
          write(*,'(a5,10a15)')"i","nbc(fm-3)","RT(km)","errRT(km)", &
               & "M(Msol)","errM(Msol)","M_bar(Msol)","BE(Msol)", &
               & "I 10^45g.cm2", "Lambda"
       elseif (tovSolver_inp%domi.eq."y".and.tovSolver_inp%dotd.eq."n") then
          write(*,'(a5,10a15)')"i","nbc(fm-3)","RT(km)","errRT(km)", &
               & "M(Msol)","errM(Msol)","M_bar(Msol)","BE(Msol)","I 10^45g.cm2"
       elseif (tovSolver_inp%domi.eq."n".and.tovSolver_inp%dotd.eq."y") then
          write(*,'(a5,10a15)')"i","nbc(fm-3)","RT(km)","errRT(km)", &
               & "M(Msol)","errM(Msol)","M_bar(Msol)","BE(Msol)","Lambda"
       elseif (tovSolver_inp%domi.eq."n".and.tovSolver_inp%dotd.eq."n") then
          write(*,'(a5,10a15)')"i","nbc(fm-3)","RT(km)","errRT(km)", &
               & "M(Msol)","errM(Msol)","M_bar(Msol)","BE(Msol)"
       endif
    endif
    !
    xm0 = 0.01_pr
    dm  = 0._pr
    dm0 = 0._pr
    xr0 = 0._pr
    !l_massmax = .true.
    !
    pc0    = 0._pr
    rhoc0  = 0._pr
    !l_stab = .true.
    !
    afail(2) = 0 ! Reason for exit (=0: run up to nnbc)
    !l_weird = .true.
    !
    im0  = 1
    if (lverb) write(*,*)" nnbc",nnbc
    !
    loop_central_density: do inbc = 1, nnbc
       !
       nbc = anbc(inbc)
       !
       ! check that nbc do not exceed the EOS uper boundary (avoid extrapolation of the EOS)
       !if (lverb) write(*,*)"ifail1:",nbc
       if (nbc.gt.tovSolver_eos%nbmax) then
          afail(2) = 1 ! Reason for exit (=1: stop at the EOS upper boundary)
          exit
       endif
       !
       call tovSolver_setup_MR(tovSolver_inp, tovSolver_eos, tovSolver_spline, nbc, lcrust, lcs2, tov)
       xr = tov%radtot*CST_rshsol/1.d5
       xm = tov%m
       if (xm0.gt.0._pr) dm = xm - xm0
       xdis = dsqrt( (xm-xm0)**2 + 0.01*(xr-xr0)**2 )
       !if (lverb) write(*,*)"ifail2:",dm,dm0
       !
       ! Check the max mass (reach Mtov?):
       if (dm*dm0.lt.0._pr.and.dm0.gt.0._pr.and.xm.gt.0.2) then
          afail(2) = 2 ! Reason for exit (=2: reached Mtov)
          exit
       endif
       !
       ! Check stability
       stab = ( tov%Pc - pc0 ) / ( tov%rhoc - rhoc0 )
       !if (lverb) write(*,*)"ifail3:",stab
       if (stab.lt.0._pr) then
          afail(2) = 3 ! Reason for exit (=3: Violate stability condition)
          exit
       endif
       !
       ! Check sound speed
       !if (lverb) write(*,*)"ifail4:",tov%cs2c
       if (tov%cs2c.gt.1._pr) then
          afail(2) = 4 ! Reason for exit (=4: Violate causality)
          exit
       endif
       !
       ! if MI
       if (tovSolver_inp%domi.eq."y") then
          call tovSolver_setup_MI(tovSolver_inp, tov, tov_rot)
       endif
       !
       ! if TIDAL
       if (tovSolver_inp%dotd.eq."y") then
          call tovSolver_setup_TD(tovSolver_inp, tov, lcs2, tov_td)
       endif
       !
       ! write in terminal
       if (lverb) write(*,'(i5,10e15.5)') inbc,&
            nbc, tov%radtot*CST_rshsol/1.d5, tov%radtot_err*CST_rshsol/1.d5, &
            & tov%m, tov%m_err, tov%mbar, tov%be, tov_rot%migr/1.d45, tov_td%tdlda
       !     write(*,'(e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5)')&
       !          nbc, tov%radtot*CST_rshsol/1.d5, tov%radtot_err*CST_rshsol/1.d5, tov%m, tov%m_err,&
       !          tov_rot%mi/1.d45,tov_tid%lambda,tov%mbar,tov%be
       !          tov_tid%yR,tov_tid%yR_err,tov_tid%beta,tov_tid%k2,tov_tid%lambda,xp_c,xp_URCA
       !
       ! Write in array atov
       !
       atov(inbc,1) = nbc !xm
       atov(inbc,2) = tov%radtot*CST_rshsol/1.d5
       atov(inbc,3) = tov%radtot_err*CST_rshsol/1.d5
       atov(inbc,4) = tov%m
       atov(inbc,5) = tov%m_err
       atov(inbc,6) = tov%mbar
       atov(inbc,7) = tov%be
       atov(inbc,8) = tov_rot%migr/1.d45
       atov(inbc,9) = tov_rot%migr_err/1.d45
       atov(inbc,10) = tov_td%tdlda
       atov(inbc,11) = tov_td%tdlda_err
       !
       ! complementary properties from MR routine
       !
       atov(inbc,12) = tov%Pc
       atov(inbc,13) = tov%radcc   ! radius of the inner crust (initialisation)
       atov(inbc,14) = tov%raddrip  ! radius of the inner-outer crust transition (initialisation)
       atov(inbc,15) = tov%nbaryon ! Number of baryons
       atov(inbc,16) = tov%mp      ! proper mass
       atov(inbc,17) = tov%zsurf
       atov(inbc,18) = tov%pmin
       atov(inbc,19) = tov%rhoav
       atov(inbc,20) = tov%imax   
       !
       ! complementary properties from ROT routine
       !
       atov(inbc,21) = tov_rot%mi/1.d45
       atov(inbc,22) = tov_rot%mi_err/1.d45
       atov(inbc,23) = tov_rot%omega 
       !
       ! complementary properties from TD routine
       !
       atov(inbc,24) = tov_td%yR
       atov(inbc,25) = tov_td%yR_err
       atov(inbc,26) = tov_td%beta
       atov(inbc,27) = tov_td%beta_err
       atov(inbc,28) = tov_td%k2
       atov(inbc,29) = tov_td%k2_err
       !       
       im0 = im
       !
       ! Increment
       !
       xr0 = xr
       xm0 = xm
       dm0 = dm
       pc0 = tov%Pc
       rhoc0 = tov%rhoc
       !
       if (inbc.gt.tovSolver_nden) stop "increase tovSolver_nden"
       !
    end do loop_central_density
    !
    afail(1) = inbc-1
    if (dm.le.1.d-2) afail(1) = inbc-2
    !
    if (lverb) write(*,*)"exit condition:", afail(2)
    !
    if (lverb) write(*,*)" - exit tovSolver_write_tov_loopden_py"
    !
  end subroutine tovSolver_write_tov_loopden_py
  !
  !
  ! =====================================================================
  ! =====================================================================
  !
  ! =====================================================================
  ! =====================================================================
  !
  subroutine tovSolver_write_tov_loopden(atov, afail, i_path, i_name)
    !
    use tovSolverEuler;
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    character(len=50),    intent(in), optional  :: i_path
    character(len=20),    intent(in), optional  :: i_name
    !
    ! ---------------------
    ! OUTPUT VARIABLE
    ! ---------------------
    !
    real (kind=pr), dimension(tovSolver_nden,tov_nvar), intent(out) :: atov
    integer,        dimension(2),                       intent(out) :: afail
!     integer,                                            intent(out) :: ntov
    !
    ! ---------------------
    ! LOCAL VARIABLE
    ! ---------------------
    !
    TYPE (TY_TOV_eos)     :: tovSolver_eos
    TYPE (TY_TOV_inputs)  :: tovSolver_inp 
    TYPE (TY_TOV_spline)  :: tovSolver_spline

    TYPE (common_outfname) :: fname

    TYPE (TY_TOV_outputs)     :: tov
    TYPE (TY_TOVROT_outputs)  :: tov_rot
    TYPE (TY_TOVTD_outputs)   :: tov_td
    !
    logical :: lcrust, lcs2
    !
   real (kind=pr) :: nbc, nbcstep
    real (kind=pr) :: rsh
    integer        :: irad
    !
    real (kind=pr) :: nbcmax
    real (kind=pr) :: xm, xr, xdis, dm
    real (kind=pr) :: xm0, xr0, pc0, rhoc0, dm0
    real (kind=pr) :: stab
    !
    !logical        :: l_massmax, l_stab
    !
    integer        :: im, im0, inbc
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb) write(*,*)" - enter tovSolver_write_tov_loopden"
    !
    ! Read inputs
    !
    call tovSolver_read_inputs(tovSolver_inp)
    !
    ! you can use the default storage folder and name
    !
    if (present(i_path)) then
       call tovSolver_setup_fname(fname, i_path, i_name)
    else
       call tovSolver_setup_fname(fname)
    endif
    !
    ! Read eos
    !
    call tovSolver_read_eos(tovSolver_inp, tovSolver_eos)
    !
    ! setup lcrust, lcs2 true/false triggering the calculation of crust thickness
    !
    if (tovSolver_inp%eosform.eq."com") then
       !
       lcrust=.true.
       lcs2=.true.
       !
    elseif (tovSolver_inp%eosform.eq."lor") then
       !
       lcrust=.false.
       lcs2=.false.
       !
    elseif (tovSolver_inp%eosform.eq."tov") then
       !
       lcrust=.true.
       lcs2=.true.
       !
    elseif (tovSolver_inp%eosform.eq."iof") then
       !
       lcrust=.true.
       lcs2=.false.
       !
    elseif (tovSolver_inp%eosform.eq."own") then
       !
       lcrust=.true.
       lcs2=.true.
       !
    else
       write(*,*) "eosform not understood"
       write(*,*) "tovSolver_inp%eosform:",tovSolver_inp%eosform,"."
       stop
    endif
    !
    ! spline EOS
    !
    call tovSolver_spline_eos(tovSolver_eos, lcs2, tovSolver_spline)
    !
    ! write EOS after tov spline
    !
    call tovSolver_write_eos(fname, tovSolver_eos, tovSolver_spline)
    !
    ! =====================
    ! LOOP OVER CENTRAL DENSITY
    ! =====================
    !
    ! Define boundaries for the loop over the density
    !
    !
    ! Init. central density
    ! Max central density:
    !  nbc = CST_nsat + 0.06
    !nbc = CST_nsat/2.0 + 0.03
    !nbc = 0.05 ! in fm-3
    !nbc = 0.1 ! in fm-3
    nbc = tovSolver_inp%nbc
    nbcmax = tovSolver_inp%nbc
    if (nbc.le.1.d-10) then
       nbc = 0.2
       nbcmax = 10**tovSolver_eos%EosLogNba( tovSolver_eos%neos )
    endif
    if (nbcmax.gt.2.0) nbcmax=2.0
    if (lverb) write(*,*)"  nbcmax ",nbcmax
    !
    open (unit=80, file=trim(adjustl(fname%full))//"-tov.dat", status="unknown")
    write(80,*)"# Solution of the TOV EoS"
    !
    if (tovSolver_inp%domi.eq."y".and.tovSolver_inp%dotd.eq."y") then
       write(80,'(10(a15))')"# nbc(fm-3)","RT(km)","errRT(km)","M(Msol)", &
            & "errM(Msol)","M_bar(Msol)","BE(Msol)","I 10^45g.cm2","Lambda"
       write(*,'(10(a15))')"nbc(fm-3)","RT(km)","errRT(km)","M(Msol)", &
            & "errM(Msol)","M_bar(Msol)","BE(Msol)","I 10^45g.cm2",&
            "Lambda"
    elseif (tovSolver_inp%domi.eq."y".and.tovSolver_inp%dotd.eq."n") then
       write(80,'(10(a15))')"# nbc(fm-3)","RT(km)","errRT(km)","M(Msol)", &
            & "errM(Msol)","M_bar(Msol)","BE(Msol)","I 10^45g.cm2"
       write(*,'(10(a15))')"nbc(fm-3)","RT(km)","errRT(km)","M(Msol)", &
            & "errM(Msol)","M_bar(Msol)","BE(Msol)","I 10^45g.cm2"
    elseif (tovSolver_inp%domi.eq."n".and.tovSolver_inp%dotd.eq."y") then
       write(80,'(10(a15))')"# nbc(fm-3)","RT(km)","errRT(km)","M(Msol)", &
            & "errM(Msol)","M_bar(Msol)","BE(Msol)","Lambda"
       write(*,'(10(a15))')"nbc(fm-3)","RT(km)","errRT(km)","M(Msol)", &
            & "errM(Msol)","M_bar(Msol)","BE(Msol)","Lambda"
    elseif (tovSolver_inp%domi.eq."n".and.tovSolver_inp%dotd.eq."n") then
       write(80,'(10(a15))')"# nbc(fm-3)","RT(km)","errRT(km)","M(Msol)", &
            & "errM(Msol)","M_bar(Msol)","BE(Msol)"
       write(*,'(10(a15))')"nbc(fm-3)","RT(km)","errRT(km)","M(Msol)", &
            & "errM(Msol)","M_bar(Msol)","BE(Msol)"
    endif
    !
    xm0 = 0.01_pr
    dm  = 0._pr
    dm0 = 0._pr
    xr0 = 0._pr
!    l_massmax = .true.
    !
    pc0    = 0._pr
    rhoc0  = 0._pr
!    l_stab = .true.
    afail(2) = 0 ! Reason for exit (=0: run up to nnbc)
    !
    im0  = 1
    inbc = 1
    nbcstep = CST_nsat/30._pr
    !
    loop_central_density: do while (nbc <= nbcmax )
       !
       call tovSolver_setup_MR(tovSolver_inp, tovSolver_eos, tovSolver_spline, nbc, lcrust, lcs2, tov)
       xr = tov%radtot*CST_rshsol/1.d5
       xm = tov%m
       if (xm0.gt.0._pr) dm = xm - xm0
       xdis = dsqrt( (xm-xm0)**2 + 0.01*(xr-xr0)**2 )
       !
       ! Check the max mass (reach Mtov?):
       if (dm*dm0.lt.0._pr.and.dm0.gt.0._pr.and.xm.gt.0.2) then
          afail(2) = 2 ! Reason for exit (=2: reached Mtov)
          exit
       endif
       !
       ! Check stability
       stab = ( tov%Pc - pc0 ) / ( tov%rhoc - rhoc0 )
       if (stab.lt.0._pr) then
          afail(2) = 3 ! Reason for exit (=3: Violate stability condition)
          exit
       endif
       !
       ! Check sound speed
       if (tov%cs2c.gt.1._pr) then
          afail(2) = 4 ! Reason for exit (=4: Violate causality)
          exit
       endif
       !
       ! if MI
       if (tovSolver_inp%domi.eq."y") then
          call tovSolver_setup_MI(tovSolver_inp, tov, tov_rot)
       endif
       !
       ! if TIDAL
       if (tovSolver_inp%dotd.eq."y") then
          call tovSolver_setup_TD(tovSolver_inp, tov, lcs2, tov_td)
       endif
       !
       ! write in terminal
       write(*,'(i5,10e15.5)') inbc,&
            nbc, tov%radtot*CST_rshsol/1.d5, tov%radtot_err*CST_rshsol/1.d5, &
            & tov%m, tov%m_err, tov%mbar,tov%be, tov_rot%migr/1.d45, tov_td%tdlda
       !     write(*,'(e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5,1x,e14.5)')&
       !          nbc, tov%radtot*CST_rshsol/1.d5, tov%radtot_err*CST_rshsol/1.d5, tov%m, tov%m_err,&
       !          tov_rot%mi/1.d45,tov_tid%lambda,tov%mbar,tov%be
       !          tov_tid%yR,tov_tid%yR_err,tov_tid%beta,tov_tid%k2,tov_tid%lambda,xp_c,xp_URCA
       !
       ! Write in array atov
       !
       atov(inbc,1) = nbc !xm
       atov(inbc,2) = tov%radtot*CST_rshsol/1.d5
       atov(inbc,3) = tov%radtot_err*CST_rshsol/1.d5
       atov(inbc,4) = tov%m
       atov(inbc,5) = tov%m_err
       atov(inbc,6) = tov%mbar
       atov(inbc,7) = tov%be
       atov(inbc,8) = tov_rot%migr/1.d45
       atov(inbc,9) = tov_rot%migr_err/1.d45
       atov(inbc,10) = tov_td%tdlda
       atov(inbc,11) = tov_td%tdlda_err
       !
       ! complementary properties from MR routine
       !
       atov(inbc,12) = tov%Pc
       atov(inbc,13) = tov%radcc   ! radius of the inner crust (initialisation)
       atov(inbc,14) = tov%raddrip  ! radius of the inner-outer crust transition (initialisation)
       atov(inbc,15) = tov%nbaryon ! Number of baryons
       atov(inbc,16) = tov%mp      ! proper mass
       atov(inbc,17) = tov%zsurf
       atov(inbc,18) = tov%pmin
       atov(inbc,19) = tov%rhoav
       atov(inbc,20) = tov%imax   
       !
       ! complementary properties from ROT routine
       !
       atov(inbc,21) = tov_rot%mi/1.d45
       atov(inbc,22) = tov_rot%mi_err/1.d45
       atov(inbc,23) = tov_rot%omega 
       !
       ! complementary properties from TD routine
       !
       atov(inbc,24) = tov_td%yR
       atov(inbc,25) = tov_td%yR_err
       atov(inbc,26) = tov_td%beta
       atov(inbc,27) = tov_td%beta_err
       atov(inbc,28) = tov_td%k2
       atov(inbc,29) = tov_td%k2_err
       !       
       im0 = im
       !
       ! write in file
       write(80,'(30(e15.5))')atov(inbc,:)
       !write(80,'(30(e15.5))')&
       !     nbc, tov%radtot*CST_rshsol/1.d5, tov%radtot_err*CST_rshsol/1.d5, tov%m, tov%m_err, tov%mbar&
       !     tov%be, tov_rot%mi/1.d45, tov_td%lambda
       !
       ! Variable nbcStep
       !
       !     if (xdis.gt.0.003.and.xr.lt.20.0_pr) nbcStep = nbcStep * 0.95
       !     if (xdis.gt.0.005.and.xr.lt.20.0_pr) nbcStep = nbcStep * 0.8
       if (xdis.gt.0.05.and.xr.lt.20.0_pr) nbcstep = nbcstep * 0.7
       if (xdis.lt.0.05.and.xr.lt.20.0_pr) nbcstep = nbcstep * 1.4
       !
       ! Increase central density
       !
       nbc = nbc + nbcstep
       !
       ! Increment
       !
       xr0 = xr
       xm0 = xm
       dm0 = dm
       pc0 = tov%Pc
       rhoc0 = tov%rhoc
       !
       if (dm.gt.0._pr) inbc = inbc + 1
       if (inbc.gt.tovSolver_nden) stop "increase tovSolver_nden"
       !
    end do loop_central_density
    !
    close(80)
    !
    afail(1) = inbc-1
    if (dm.le.1.d-2) afail(1) = inbc-2
    !
    if (lverb) write(*,*)"exit condition:", afail(2)
    !
    if (lverb) write(*,*)" - exit tovSolver_write_tov_loopden"
    !
  end subroutine tovSolver_write_tov_loopden
  !
  ! =====================================================================
  ! =====================================================================
  ! Read inputs in file
  ! =====================================================================
  ! =====================================================================
  !
  subroutine tovSolver_read_inputs(tovSolver_inp)
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    TYPE (TY_TOV_inputs), intent(out) :: tovSolver_inp
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
   
    ! .....................
    ! get argument
    ! .....................
    !
    !integer :: num_args
    !character(len=20), dimension(:), allocatable :: args
    !
    ! .....................
    ! read input file
    ! .....................
    !
    character (len=common_length_max) :: eosfname
    character (len=common_length_3) :: eosform
    character (len=common_length_6) :: eqdif, method
    character (len=common_length_1) :: domi, dotd
    real (kind=pr)    :: dradmin, dradmax, brad
    real (kind=pr)    :: nbc, nbexit, pressMin
    real (kind=pr)    :: aom0
    namelist /eos/eosfname, eosform
    namelist /todo/eqdif, method, domi, dotd
    namelist /radius/dradmax, dradmin, brad
    namelist /loopden/nbc, nbexit, pressMin
    namelist /rot/aom0
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb) write(*,*)" - enter tovSolver_read_inputs"
    !
    !call system("ls -al ../inputs")
    !
    ! =====================
    ! READ INPUTS FROM FILE
    ! =====================
    !
    open(unit=10, file="inputs/tovSolver.in", status="old")
    read( unit = 10, nml = eos )
    read( unit = 10, nml = todo )
    read( unit = 10, nml = radius )
    read( unit = 10, nml = loopden )
    read( unit = 10, nml = rot )
    close(10)
    !
    tovSolver_inp%eosfname    = eosfname
    tovSolver_inp%eosform     = eosform
    !
    tovSolver_inp%eqdif    = eqdif
    tovSolver_inp%method   = method
    tovSolver_inp%domi     = domi
    tovSolver_inp%dotd     = dotd
    !
    tovSolver_inp%dradmax   = dradmax
    tovSolver_inp%dradmin   = dradmin
    tovSolver_inp%brad      = brad
    tovSolver_inp%nbc       = nbc
    tovSolver_inp%nbexit    = nbexit
    tovSolver_inp%pressMin  = pressMin
    !
    tovSolver_inp%aom0      = aom0
    !
    if (lverb) write(*,'(T4,a50)')eosfname
    if (lverb) write(*,'(T4,a50)')eosform
    if (lverb) write(*,'(T4,a32,f10.7,a3)')"Schwarzchild radius, rsh   = ",CST_rshsol/1.d5," km"
    if (lverb) write(*,'(T4,a32,d10.3,a10)')"Pressure at radius R       = ",tovSolver_inp%pressMin," dyn/cm2"
    if (lverb) write(*,'(T4,a32,f10.7,a15)')"Step max of the rad. mesh = ",tovSolver_inp%dradmax," in unit of rsh"
    if (lverb) write(*,'(T36,f10.3,a5)')tovSolver_inp%dradmax*CST_rshsol/100.d0," in m"
    if (lverb) write(*,'(T4,a32,f10.7,a15)')"Step min of the rad. mesh = ",tovSolver_inp%dradmin," in unit of rsh"
    if (lverb) write(*,'(T36,f10.3,a5)')tovSolver_inp%dradmin*CST_rshsol/100.d0," in m"
    if (lverb) write(*,'(T4,a32,f5.3,a5)')"Central baryon-density      = ",tovSolver_inp%nbc," fm-3"
    if (lverb) write(*,'(T36,f5.3,a18)')tovSolver_inp%nbc/0.16," in unit of nsat"
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
  end subroutine tovSolver_read_inputs
  !
  ! =====================================================================
  ! =====================================================================
  ! Read EOS in file
  ! =====================================================================
  ! =====================================================================
  !
  subroutine tovSolver_read_eos_py(eosfname, eosform, aeos, aout )
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    character (len=common_length_max), intent(in) :: eosfname
    character (len=common_length_3),   intent(in) :: eosform
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    real (kind=pr), dimension(common_nden,5), intent(out)  :: aeos
    real (kind=pr), dimension(6),             intent(out)  :: aout
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    real (kind=pr)    :: nbmax, rhomin, rhomax 
    ! crust-core energy-density
    real (kind=pr)    :: rhocc
    ! drip energy-density
    real (kind=pr)    :: rhodrip
    integer           :: neos
    !
    integer        :: i, iden, iden2, inbc
    integer        :: io_status
    real (kind=pr) :: nb, rho, pre, cs2, ye, ym
    real (kind=pr) :: Enthalpy
    !
    real (kind=pr), dimension(common_nden)    :: EosLogNba ! baryon density (fm-3)
    real (kind=pr), dimension(common_nden)    :: EosLogPre ! total pressure (dyn cm-2)
    real (kind=pr), dimension(common_nden)    :: EosLogRho ! total energy density (g cm-3)
    real (kind=pr), dimension(common_nden)    :: EosLogCs2 ! square of the total sound velocity (in c2)
    real (kind=pr), dimension(common_nden)    :: EosLogEnthalpy ! enthalpy per particle
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb) write(*,*)" - enter tovSolver_read_eos_py"
    !
    !call system("ls -al ../EOS/tov/")
    if (lverb) write(*,*)"eosfname:",trim(adjustl(eosfname)),":"
    if (lverb) write(*,*)"eosform:",trim(eosform),":"
    !
    ! =====================
    ! READ EOS FILE
    ! =====================
    !
    !write(*,*)"eosform:",trim(eosfname),":"
    open (unit=10, file=trim(eosfname), status="old", iostat=io_status)
    !
    ! read the headers of the files
    !
    if (eosform.eq."com") then
       !
       !
    elseif (eosform.eq."lor") then
       !loop of file and read eos
       do i=1,9
          read(10,*)
       enddo
       rhocc = 0.0
       rhodrip = 0.0
    elseif (eosform.eq."tov") then
       !loop of file and read eos
       read(10,*)
       read(10,*)
       read(10,*)rhomin, rhocc, rhodrip
       read(10,*)
       read(10,*)
       read(10,*)
    !tovSolver_tov%i_cc
    elseif (eosform.eq."iof") then
       !
       read(10,*)
       read(10,*)rhocc
       read(10,*)rhodrip
       !
    elseif (eosform.eq."own") then
       !
       !
    else
       write(*,*) "eosform not understood"
       write(*,*) "eosform:",eosform,"."
       stop
    endif
    !
    ! read the bulk contain of the file
    !
    if (eosform.eq."com") then
       !
       !
    elseif (eosform.eq."lor") then
       !
       iden = 1
       io_status = 0
       do while(io_status.eq.0)
          read(10,*,iostat=io_status) iden2, nb, rho, pre
          ! [nb] : fm-3, [rho] : g cm-3, [pre] : dyn cm-2
          if (lverb) write(*,'(a12,i6,10d14.4)')"from file:", iden, nb, rho, pre
          if (iden.eq.1) rhomin=rho
          EosLogNba(iden) = dlog10( nb )
          EosLogRho(iden) = dlog10( rho )
          EosLogPre(iden) = dlog10( pre )
          ! no cs2 given here
          !if (rho.ne.rho0) then
          !   cs2 = (pre-pre0)/(rho-rho0)/(3.d10**2) ! to be checked
          !else
          !   cs2 = cs20
          !endif
          !EosLogCs2(iden) = dlog10( cs2 )
          !Enthalpy = ( rho + pre ) / nb
          !EosLogEnthalpy(iden) = dlog10( Enthalpy )
          !if (lverb) write(*,'(a12,i6,10d14.4)')"from file:", iden, nb, rho, pre, cs2
          !pre0=pre
          !rho0=rho
          !cs20 = cs2
          aeos(iden,1) = EosLogNba(iden)
          aeos(iden,2) = EosLogRho(iden)
          aeos(iden,3) = EosLogPre(iden)
          !aeos(iden,4) = EosLogCs2(iden)
          !aeos(iden,5) = EosLogEnthalpy(iden)
          iden = iden + 1
       enddo
       !EosLogCs2(1) = EosLogCs2(2)
       !
    elseif (eosform.eq."tov") then
       iden = 1
       io_status = 0
       do while(io_status.eq.0)
          read(10,*,iostat=io_status) iden2, nb, rho, pre, cs2, ye, ym
          ! [nb] : fm-3, [rho] : g cm-3, [pre] : dyn cm-2, [cs2] : c2 
          if (lverb) write(*,'(a12,i6,10d14.4)')"from file:", iden, nb, rho, pre, cs2, ye, ym
          EosLogNba(iden) = dlog10( nb )
          EosLogRho(iden) = dlog10( rho )
          EosLogPre(iden) = dlog10( pre )
          EosLogCs2(iden) = dlog10( cs2 )
          Enthalpy = ( rho + pre ) / nb
          EosLogEnthalpy(iden)=dlog10( Enthalpy )
          aeos(iden,1) = EosLogNba(iden)
          aeos(iden,2) = EosLogRho(iden)
          aeos(iden,3) = EosLogPre(iden)
          aeos(iden,4) = EosLogCs2(iden)
          aeos(iden,5) = EosLogEnthalpy(iden)
          iden = iden + 1
       enddo
    elseif (eosform.eq."iof") then
       !
       iden = 1
       io_status = 0
       do while(io_status.eq.0)
          read(10,*,iostat=io_status) iden2, nb, rho, pre
          ! [nb] : fm-3, [rho] : g cm-3, [pre] : dyn cm-2
          if (lverb) write(*,'(a12,i6,10d14.4)')"from file:", iden, nb, rho, pre
          EosLogNba(iden) = dlog10( nb )
          EosLogRho(iden) = dlog10( rho )
          EosLogPre(iden) = dlog10( pre )
          aeos(iden,1) = EosLogNba(iden)
          aeos(iden,2) = EosLogRho(iden)
          aeos(iden,3) = EosLogPre(iden)
          iden = iden + 1
       enddo
       !
    elseif (eosform.eq."own") then
       !
       !
    endif
    !
    !if (lverb) write(*,*)"aeos:", iden, aeos(iden,:)
    close(10)
    if (lverb) write(*,'(a8,i6)')"iden:",iden
    neos = iden - 2
    nbmax = nb
    rhomax = rho
    if (lverb) write(*,'(a8,i6)')"neos:",neos
    if (lverb) write(*,'(a8,f14.6,a8)')"nbmax:",nbmax,"fm-3"
    if (lverb) write(*,'(a8,d14.2,a8)')"rhomin:",rhomin,"fm-3"
    if (lverb) write(*,'(a8,d14.2,a8)')"rhomax:",rhomax,"g cm-3"
    !
    ! Store the outputs
    !
    aout(1) = nbmax
    aout(2) = rhomin
    aout(3) = rhomax
    aout(4) = rhodrip
    aout(5) = rhocc
    aout(6) = real(neos)
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
    if (lverb) write(*,*)" - exit tovSolver_read_eos_py"
    !
  end subroutine tovSolver_read_eos_py
  !
  ! =====================================================================
  ! =====================================================================
  ! Read EOS in file
  ! =====================================================================
  ! =====================================================================
  !
  subroutine tovSolver_read_eos(tovSolver_inp, tovSolver_eos)
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    TYPE (TY_TOV_inputs), intent(in) :: tovSolver_inp
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    TYPE (TY_TOV_eos), intent(out) :: tovSolver_eos
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    ! crust-core energy-density
    real (kind=pr)    :: rhocc
    ! drip energy-density
    real (kind=pr)    :: rhodrip
    !
    integer        :: iden, iden2, i
    integer        :: io_status
    real (kind=pr) :: nb, rho, pre, cs2, ye, ym
    real (kind=pr) :: nbmax, rhomin, rhomax 
    real (kind=pr) :: Enthalpy
    !
    real (kind=pr), dimension(common_nden)    :: EosLogNba ! baryon density (fm-3)
    real (kind=pr), dimension(common_nden)    :: EosLogPre ! total pressure (dyn cm-2)
    real (kind=pr), dimension(common_nden)    :: EosLogRho ! total energy density (g cm-3)
    real (kind=pr), dimension(common_nden)    :: EosLogCs2 ! square of the total sound velocity (in c2)
    real (kind=pr), dimension(common_nden)    :: EosLogEnthalpy ! enthalpy per particle
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb) write(*,*)" - enter tovSolver_read_eos"
    !
    !call system("ls -al ../EOS_LYON/tov/")
    if (lverb) write(*,*)":",trim(tovSolver_inp%eosfname),":"
    !
    ! =====================
    ! READ EOS FILE
    ! =====================
    !
    open (unit=10, file=trim(tovSolver_inp%eosfname), status="old", iostat=io_status)
    !
    ! read the headers of the files
    !
    if (tovSolver_inp%eosform.eq."com") then
       !
       !
    elseif (tovSolver_inp%eosform.eq."lor") then
       !loop of file and read eos
       do i=1,9
          read(10,*)
       enddo
       rhocc = 0.0
       rhodrip = 0.0
    elseif (tovSolver_inp%eosform.eq."tov") then
       !loop of file and read eos
       read(10,*)
       read(10,*)
       read(10,*)rhomin, rhocc, rhodrip
       read(10,*)
       read(10,*)
       read(10,*)
    !tovSolver_tov%i_cc
    elseif (tovSolver_inp%eosform.eq."iof") then
       !
       read(10,*)
       read(10,*)rhocc
       read(10,*)rhodrip
       !
    elseif (tovSolver_inp%eosform.eq."own") then
       !
       !
    else
       write(*,*) "eosform not understood"
       write(*,*) "eosform:",tovSolver_inp%eosform,"."
       stop
    endif
    !
    ! read the bulk contain of the file
    !
    if (tovSolver_inp%eosform.eq."com") then
       !
       !
    elseif (tovSolver_inp%eosform.eq."lor") then
       !
       iden = 1
       io_status = 0
       do while(io_status.eq.0)
          read(10,*,iostat=io_status) iden2, nb, rho, pre
          ! [nb] : fm-3, [rho] : g cm-3, [pre] : dyn cm-2
          if (lverb) write(*,'(a12,i6,10d14.4)')"from file:", iden, nb, rho, pre
          if (iden.eq.1) rhomin=rho
          EosLogNba(iden) = dlog10( nb )
          EosLogRho(iden) = dlog10( rho )
          EosLogPre(iden) = dlog10( pre )
          ! no cs2 given here
          !if (rho.ne.rho0) then
          !   cs2 = (pre-pre0)/(rho-rho0)/(3.d10**2) ! to be checked
          !else
          !   cs2 = cs20
          !endif
          !EosLogCs2(iden) = dlog10( cs2 )
          !Enthalpy = ( rho + pre ) / nb
          !EosLogEnthalpy(iden) = dlog10( Enthalpy )
          !if (lverb) write(*,'(a12,i6,10d14.4)')"from file:", iden, nb, rho, pre, cs2
          !pre0=pre
          !rho0=rho
          !cs20 = cs2
          iden = iden + 1
       enddo
       !EosLogCs2(1) = EosLogCs2(2)
       !
    elseif (tovSolver_inp%eosform.eq."tov") then
       iden = 1
       io_status = 0
       do while(io_status.eq.0)
          read(10,*,iostat=io_status) iden2, nb, rho, pre, cs2, ye, ym
          ! [nb] : fm-3, [rho] : g cm-3, [pre] : dyn cm-2, [cs2] : c2 
          if (lverb) write(*,'(a12,i6,10d14.4)')"from file:", iden, nb, rho, pre, cs2, ye, ym
          EosLogNba(iden) = dlog10( nb )
          EosLogRho(iden) = dlog10( rho )
          EosLogPre(iden) = dlog10( pre )
          EosLogCs2(iden) = dlog10( cs2 )
          Enthalpy = ( rho + pre ) / nb
          EosLogEnthalpy(iden)=dlog10( Enthalpy )
          iden = iden + 1
       enddo
    elseif (tovSolver_inp%eosform.eq."iof") then
       !
       iden = 1
       io_status = 0
       do while(io_status.eq.0)
          read(10,*,iostat=io_status) iden2, nb, rho, pre
          ! [nb] : fm-3, [rho] : g cm-3, [pre] : dyn cm-2
          if (lverb) write(*,'(a12,i6,10d14.4)')"from file:", iden, nb, rho, pre
          EosLogNba(iden) = dlog10( nb )
          EosLogRho(iden) = dlog10( rho )
          EosLogPre(iden) = dlog10( pre )
          iden = iden + 1
       enddo
       !
    elseif (tovSolver_inp%eosform.eq."own") then
       !
       !
    endif
    !
    !if (lverb) write(*,*)"aeos:", iden, aeos(iden,:)
    close(10)
    if (lverb) write(*,'(a8,i6)')"iden:",iden
    tovSolver_eos%neos = iden - 2
    tovSolver_eos%nbmax = nb
    tovSolver_eos%rhomax = rho
    tovSolver_eos%rhomin = rhomin
    if (lverb) write(*,'(a8,i6)')"neos:",tovSolver_eos%neos
    if (lverb) write(*,'(a8,f14.6,a8)')"nbmax:",tovSolver_eos%nbmax,"fm-3"
    if (lverb) write(*,'(a8,d14.2,a8)')"rhomin:",tovSolver_eos%rhomin,"fm-3"
    if (lverb) write(*,'(a8,d14.2,a8)')"rhomax:",tovSolver_eos%rhomax,"g cm-3"

    if (lverb) write(*,*)"iden:",iden
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
  end subroutine tovSolver_read_eos
  !
  ! 
  !
  ! =====================================================================
  ! =====================================================================
  !
  ! =====================================================================
  ! =====================================================================
  !
  subroutine tovSolver_setup_fname(o_fname, i_path, i_name)
    !
    use version;
    !
    implicit none
    !
    ! input variables
    character(len=50),           intent(in), optional :: i_path
    character(len=20),           intent(in), optional :: i_name
    ! output variables
    type (common_outfname),  intent(out) :: o_fname
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter tovSolver_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/tovSolver/"
    endif
    !
    if (lverb) write(*,*)"   fname_path:",trim(o_fname%path),"."
    !
    ! Create output storage folder
    !
    call system("mkdir -p "//o_fname%path)
    !
    ! Set-up the output file name:
    !
    if (present(i_path)) then
       write(o_fname%name,*)trim(adjustl(i_name))
    else
       write(o_fname%name,*)"test"
       !       write(o_fname%name,*)trim(adjustl(i_coef_meta%mm_type))
    endif
    !
    if (lverb) write(*,*)"   fname_name:",adjustl(trim(o_fname%name)),"."
    !
    write(o_fname%full,*)trim(adjustl(o_fname%path))//trim(adjustl(o_fname%name))
    !
    if (lverb) write(*,*)"   fname_full:",trim(o_fname%full),"."
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine tovSolver_setup_fname
  !
  ! *********************************************************************
  ! *********************************************************************
  !                     PRIVATE SUBROUTINES
  ! *********************************************************************
  ! *********************************************************************
  !
  !
end module tovSolverIo
