
! =============================================================
!
!                        MODULE matterBarT0AllCoef
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!  Calculate the meta equation of state
!
!
! --------------------Public subroutines-----------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 05-02-2021
! Latest revision - 06-04-2021
! -------------------------------------------------------------

module matterBarT0AllCoef
  !
  use acc; use cst;
  use commType;
  !
  use matterBarT0AllType;
  !
  implicit none
  !
  public &
       matterBarT0All_convert_MM, &
       matterBarT0All_setup_coef
  !
  private
  !
contains
  !
  ! *************************************************************
  ! *************************************************************
  !                     PUBLIC SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  ! -------------------------------------------------------------
  ! This routine setup the parameters of the baryon model
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0All_convert_MM(mm_paramR, mm_param)
    !
    implicit none
    !
    ! input variables
    !
    real (kind=pr), dimension(matterBarT0All_Param_MM), intent(in)  :: mm_paramR
    !
    ! output variables
    !
    integer, dimension(matterBarT0All_Param_MM),        intent(out)  :: mm_param
    !
    if (lverb) write(*,*)"convert_MM(in):",mm_paramR(:)
    ! NEPsat
    mm_param(1) = nint( -100*mm_paramR(1) )
    mm_param(2) = nint( 10000*mm_paramR(2) )
    mm_param(3) = nint( 10*mm_paramR(3) )
    mm_param(4) = nint( 10*mm_paramR(4) )
    mm_param(5) = nint( mm_paramR(5) )
    ! NEPsym
    mm_param(6) = nint( 100*mm_paramR(6) )
    mm_param(7) = nint( 100*mm_paramR(7) )
    mm_param(8) = nint( 10*mm_paramR(8) )
    mm_param(9) = nint(  mm_paramR(9) )
    mm_param(10) = nint( mm_paramR(10) )
    ! MS
    mm_param(11) = nint( 10000*mm_paramR(11) )
    mm_param(12) = nint( 10000*mm_paramR(12) )
    ! NEPSym4
    mm_param(13) = nint( 100*mm_paramR(13) )
    mm_param(14) = nint( 100*mm_paramR(14) )
    mm_param(15) = nint( 10*mm_paramR(15) )
    mm_param(16) = nint( mm_paramR(16) )
    mm_param(17) = nint( mm_paramR(17) )
    ! LDC
    mm_param(18) = nint( 100*mm_paramR(18) )
    mm_param(19) = nint( 100*mm_paramR(19) )
    !
    if (lverb) write(*,*)"convert_MM(out):",mm_param(:)
    !
  end subroutine matterBarT0All_convert_MM
  !
  ! -------------------------------------------------------------
  ! This routine setup the parameters of the baryon model
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0All_setup_coef(coef, mfModel, pair_model, &
       & ffgtype, mm_type, mm_param, qyc_type, chempot_version,qyc_param, pair_type, pair_bcs, &
       & pair_param)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_3),               intent(in)            :: mfModel
    character(len=common_length_3),               intent(in)            :: pair_model
    character(len=common_length_2),               intent(in), optional  :: ffgtype
    character(len=common_length_4),               intent(in), optional  :: mm_type
    character(len=common_length_7),               intent(in), optional  :: qyc_type
    character (len=common_length_7),              intent(in), optional  :: chempot_version
    character(len=common_length_5),             intent(in), optional  :: pair_type
    character(len=common_length_3),             intent(in), optional  :: pair_bcs
!    real (kind=pr), dimension(matterBarT0All_Param_FFG),  intent(in), optional  :: ffg_param
    integer, dimension(matterBarT0All_Param_MM),          intent(in), optional  :: mm_param
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(in), optional  :: qyc_param
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(in), optional  :: pair_param
    !
    ! output variables
    !
    TYPE (matterBarT0All_coef),                            intent(out)  :: coef
    !
    ! local variables
    !
    integer                                              :: n
    real (kind=pr)                                       :: cc = 0.506
    real (kind=pr), dimension(0:2,0:matterBarT0All_nmax) :: VCOEF
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0All_setup_coef"
    !
    coef%mfModel   = mfModel
    coef%pair_model = pair_model
    !
    ! factorial
    !
    coef%facto(0) = 1
    do n = 1, 5
       coef%facto(n) = n * coef%facto(n-1)
    enddo
    !
    ! write on the screen the values of the input parameters
    !    
    if (lverb_inp) write(*,*)"  Input parameters (matterBarT0AllCoef.f95):"
    if (lverb_inp) write(*,*)"     mfModel   : ",mfModel
    if (lverb_inp) write(*,*)"     pair_model: ",pair_model
    !
    ! ======================================================
    ! Coefficients of the Mean-field
    ! ======================================================
    !
    if (lverb) write(*,*)"  MF model:"
    !
    select case (trim(adjustl(mfModel)))
       !
    case ("no_", "NO_")
       ! do nothing
    case ("ffg", "FFG")
       !
       if (present(ffgtype)) then
          if (lverb) write(*,*)"     ffgtype : ",ffgtype
          coef%ffgtype = ffgtype
          coef%ffg_mc2 = CST_mnuc2
          coef%ffg_deg = 2.0
       else
          stop "stop: ffgtype not given"
       endif
       !
    case ("mm_", "MM_", "qyc", "QYC")
       !
       if (present(mm_type)) then
          if (lverb) write(*,*)"     mm_type : ",mm_type
          if (lverb) write(*,'("     mm_param:",5i8)')mm_param(1:5)
          if (lverb) write(*,'("     mm_param:",5i8)')mm_param(6:10)
          if (lverb) write(*,'("     mm_param:",5i8)')mm_param(11:12)
          if (lverb) write(*,'("     mm_param:",5i8)')mm_param(13:17)
          if (lverb) write(*,'("     mm_param:",5i8)')mm_param(18:19)
          coef%mm_type = mm_type
       else
          write(*,*)"mfModel:",mfModel
          stop "stop (matterBarT0AllCoef): mfModel not given"
       endif
       ! Define the cut-off in order derivative (usually = 4)
       coef%mm_nmax = matterBarT0All_nmax ! cut-off in the density expansion
       ! iso-scalar
       coef%mm_nep(0,0) =-0.01   * mm_param(1)
       coef%mm_nsat     = 0.0001 * mm_param(2)
       coef%mm_nep(0,1) = coef%mm_nsat
       coef%mm_nep(0,2) = 0.1    * mm_param(3)
       coef%mm_nep(0,3) = 0.1    * mm_param(4)
       coef%mm_nep(0,4) = 1.0    * mm_param(5)
       ! quadratic isovector
       coef%mm_nep(1,0) = 0.01   * mm_param(6)
       coef%mm_nep(1,1) = 0.01   * mm_param(7)
       coef%mm_nep(1,2) = 0.1    * mm_param(8)
       coef%mm_nep(1,3) = 1.0    * mm_param(9)
       coef%mm_nep(1,4) = 1.0    * mm_param(10)
       coef%mm_ms       = 0.0001 * mm_param(11)
       coef%mm_dm       = 0.0001 * mm_param(12)
       ! non-quadratic terms:
       coef%mm_nep(2,0) = 0.01   * mm_param(13)
       coef%mm_nep(2,1) = 0.01   * mm_param(14)
       coef%mm_nep(2,2) = 0.1    * mm_param(15)
       coef%mm_nep(2,3) = 1.0    * mm_param(16)
       coef%mm_nep(2,4) = 1.0    * mm_param(17)
       ! b coefficient:
       !emp%xb = 10.0*log(2.0)
       coef%mm_bsat         = 0.01   * mm_param(18) 
       coef%mm_bsym         = 0.01   * mm_param(19)
       ! Landau mass
       coef%mm_kappas = 1.0 / coef%mm_ms - 1.0
       coef%mm_kappasym = 0._pr
       if (coef%mm_dm.ne.0._pr) coef%mm_kappasym = ( 1.0 - sqrt( 1.0 + (coef%mm_dm**2) * &
            & ( 1.0 + coef%mm_kappas )**2 ) ) / coef%mm_dm
       coef%mm_kappav = coef%mm_kappas - coef%mm_kappasym
       coef%mm_kappaNM = coef%mm_kappas + coef%mm_kappasym
       !
       coef%mm_mb   = coef%mm_kappas
       coef%mm_db   = coef%mm_kappasym
       !
       if (lverb) write(*,'(20f14.4)') coef%mm_nep(0,0), coef%mm_nep(0,1), &
            & coef%mm_nep(0,2), coef%mm_nep(0,3),coef%mm_nep(0,4), &
            & coef%mm_nep(1,:), coef%mm_ms, coef%mm_dm, coef%mm_nep(2,:), &
            & coef%mm_bsat,coef%mm_bsym
       !if (lverb) write(77,'(20f14.4)') coef%mm_nep(0,0), coef%mm_nep(0,1), &
       !     & coef%mm_nep(0,2) ,coef%mm_nep(0,3),coef%mm_nep(0,4), &
       !     & coef%mm_nep(1,:), coef%mm_ms, coef%mm_dm, coef%mm_nep(2,:), &
       !     & coef%mm_bsat, coef%mm_bsym

!       write(*,*)coef%mm_kappas/0.0001 , coef%mm_kappaNM/0.0001 
!       write(*,*)int(coef%mm_kappas/0.0001) , int(coef%mm_kappaNM/0.0001) 
!       stop
       !c0tau = CST_htm / 2. * o_coef%kappas / nsat
       !c1tau = CST_htm / 2. * ( o_coef%kappas - o_coef%kappav ) / nsat
       !c1 = o_coef%kappas / nsat
       !c2 = ( o_coef%kappas - o_coef%kappav ) / nsat
       !
       select case (trim(adjustl(mm_type)))
       case ("mmpo", "MMPO")
          if (lverb) write(*,*)"   Meta-EoS without kinetic energy term"
          coef%mm_TFGsat = 0._pr
          coef%mm_TFGSsat = 0._pr
       case ("mmnr", "MMNR")
          if (lverb) write(*,*)"   Meta-EoS with non-relativistic kinetic energy"
          coef%mm_TFGsat = 3. / 10. * CST_htm * ( 3.0 * CST_pi2 / 2.0 * coef%mm_nsat )**(2.0/3.0)
          coef%mm_TFGSsat = coef%mm_TFGsat * ( 1.0 + coef%mm_mb )
       case ("mmrl", "MMRL")
          if (lverb) write(*,*)"   Meta-EoS with relativistic kinetic energy"
          coef%mm_TFGsat = 3. / 10. * CST_htm * ( 3.0 * CST_pi2 / 2.0 * coef%mm_nsat )**(2.0/3.0) ! NR result only used as indicator
          coef%mm_TFGSsat = coef%mm_TFGsat * ( 1.0 + coef%mm_mb )
       end select

       if (lverb) write(*,'("     mm_nep:",5f12.2)')coef%mm_nep(0,:)
       if (lverb) write(*,'("     mm_nep:",5f12.2)')coef%mm_nep(1,:)
       if (lverb) write(*,'("     mm_nep:",5f12.2)')coef%mm_nep(2,:)
       if (lverb) write(*,'("     mm_ms :",5f12.2)')coef%mm_ms,coef%mm_dm
       if (lverb) write(*,'("     mm_b  :",5f12.2)')coef%mm_bsat,coef%mm_bsym
    !
    ! ======================================================
    ! Set up the coefficients of the metamodeling
    ! ======================================================
    !
       select case (trim(adjustl(mm_type)))
       case ("mmpo", "MMPO", "mmnr", "MMNR")
          call matterBarT0All_setup_coef_MMNR(coef,VCOEF)
       case ("mmrl", "MMRL")
          call matterBarT0All_setup_coef_MMRL(coef,VCOEF)
       case default
          write(*,*)"mm_type:",mm_type
          stop "stop (matterBarT0AllCoef.f95): mm_type not well defined"
       end select
       coef%mm_VCOEF(:,:) = VCOEF(:,:)
       !
       select case (trim(adjustl(mfModel)))
    !
    ! ======================================================
    ! Set up the quarkyonic coefficients 
    ! ======================================================
    !
       case ("qyc", "QYC")
          if (present(qyc_type)) then  
             if (lverb) write(*,*)"     qyc_type:",qyc_type
             if (lverb) write(*,*)"     qyc_param:",qyc_param(1:2)
             if (present(chempot_version)) then
                    if (lverb) write(*,*)"     chempot_version:",chempot_version
                    coef%chempot_version = chempot_version
             else
                     stop "qyc version was selected but not chempot_version was given"
             endif
             coef%qyc_type = qyc_type
             coef%qyc_LQYC = qyc_param(1)
             coef%qyc_kQYC = qyc_param(2)
             !GLOBAL_MM_COEF = mm_coef
          else
             stop "stop (matterBarT0AllCoef.f95): qyc_type was not given"
          end if
       end select
       !
    case ("sky", "SKY")
       !
       !
    case ("HEB")
       !
       !          call matterBarT0Heb_read_inputs(heb_coef,mm_emp)
       !
    case default
       !
       write(*,*)"mf model =",mfModel,"model not defined."
       stop "matterBarT0AllCoef.f95: mfModel unknown"
       !
    end select
    !
    ! ======================================================
    ! Coefficients of the pairing
    ! ======================================================
    !
    if (lverb) write(*,*)"  Pairing model:",pair_model
    !
    select case (trim(adjustl(pair_model)))
    case ("no_", "NO_")
       !
    case ("fit", "FIT")
       if (present(pair_type)) then
          if (lverb) write(*,*)"     pair_type:",pair_type
          if (lverb) write(*,*)"     pair_bcs :",pair_bcs
          if (lverb) write(*,'("     pair_param:",15f12.3)')pair_param(1:4)
          if (lverb) write(*,'("     pair_param:",15f12.3)')pair_param(5:8)
          coef%pair_type = pair_type
          coef%pair_bcs  = pair_bcs
       else
          stop "stop: pair_type not given"
       endif
       select case (trim(adjustl(pair_type)))
       case ("pair1", "PAIR1")
          ! Pairing gap parameter
          coef%pair_fk1 = pair_param(1); coef%pair_fp1 = pair_param(2);
          coef%pair_fk2 = pair_param(3); coef%pair_fp2 = pair_param(4)
          ! effective mass parameters
          coef%pair_kapsat = pair_param(5);  coef%pair_kapsym = pair_param(6)
          coef%pair_kapsat2 = pair_param(7); coef%pair_kapsym2 = pair_param(8)
       case ("pair2", "PAIR2")
          !
       end select
       select case (trim(adjustl(pair_bcs)))
       case ("bcs", "BCS")
          coef%pair_pol = 1._pr
       case ("pol", "POL")
          coef%pair_pol = dexp(-CST_pi*cc/2.0)
       end select
       !
    case ("micro", "MICRO")
       !
    case default
       !
       stop "stop: pair_model badly defined"
       !
    end select
    !
    if (lverb) write(*,*)" - exit matterBarT0All_setup_coef"
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0All_setup_coef
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  !
  ! -------------------------------------------------------------
  ! This routine calculate the meta-model coefficients from the
  ! empirical parameter defined in metaeos_emp -> i_emp
  ! -------------------------------------------------------------
  !
  ! non-relativistic case
  !
  !
  subroutine matterBarT0All_setup_coef_MMNR(coef,VCOEF)
    !
    implicit none
    !
    ! input variables
    TYPE (matterBarT0All_coef),                            intent(in)   :: coef
    ! output variables
    real (kind=pr), dimension(0:2,0:matterBarT0All_nmax),  intent(out)  :: VCOEF
    ! local variables
    real (kind=pr) :: ccs, ccv
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0All_setup_coef_MMNR"
    if (lverb) write(*,*)"   Meta-EoS with non-relativistic kinetic energy"
    !
    ccs = coef%mm_kappas
    VCOEF(0,0) = coef%mm_nep(0,0) -     coef%mm_TFGsat * ( 1 + ccs)
    VCOEF(0,1) =                  -     coef%mm_TFGsat * ( 2 + 5*ccs)
    VCOEF(0,2) = coef%mm_nep(0,2) - 2 * coef%mm_TFGsat * (-1 + 5*ccs)
    VCOEF(0,3) = coef%mm_nep(0,3) - 2 * coef%mm_TFGsat * ( 4 - 5*ccs)
    VCOEF(0,4) = coef%mm_nep(0,4) - 8 * coef%mm_TFGsat * (-7 + 5*ccs)
    !
    ccv = coef%mm_kappaNM
    VCOEF(1,0) = coef%mm_nep(1,0) -     coef%mm_TFGsat * ( 2**CST_p23*( 1+  ccv) - ( 1+  ccs) ) - coef%mm_nep(2,0)
    VCOEF(1,1) = coef%mm_nep(1,1) -     coef%mm_TFGsat * ( 2**CST_p23*( 2+5*ccv) - ( 2+5*ccs) ) - coef%mm_nep(2,1)
    VCOEF(1,2) = coef%mm_nep(1,2) - 2 * coef%mm_TFGsat * ( 2**CST_p23*(-1+5*ccv) - (-1+5*ccs) ) - coef%mm_nep(2,2)
    VCOEF(1,3) = coef%mm_nep(1,3) - 2 * coef%mm_TFGsat * ( 2**CST_p23*( 4-5*ccv) - ( 4-5*ccs) ) - coef%mm_nep(2,3)
    VCOEF(1,4) = coef%mm_nep(1,4) - 8 * coef%mm_TFGsat * ( 2**CST_p23*(-7+5*ccv) - (-7+5*ccs) ) - coef%mm_nep(2,4)
    !
    VCOEF(2,0) = coef%mm_nep(2,0)
    VCOEF(2,1) = coef%mm_nep(2,1)
    VCOEF(2,2) = coef%mm_nep(2,2)
    VCOEF(2,3) = coef%mm_nep(2,3)
    VCOEF(2,4) = coef%mm_nep(2,4)
    !
    if (lverb) write(*,'(a13,20f12.2)')"   coef(0,:):",VCOEF(0,:)
    if (lverb) write(*,'(a13,20f12.2)')"   coef(1,:):",VCOEF(1,:)
    if (lverb) write(*,'(a13,20f12.2)')"   coef(2,:):",VCOEF(2,:)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0All_setup_coef_MMNR

  !
  ! -------------------------------------------------------------
  ! This routine calculate the meta-model coefficients from the
  ! empirical parameter defined in metaeos_emp -> i_emp
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0All_setup_coef_MMRL(coef,VCOEF)
    !
    implicit none
    !
    ! input variables
    TYPE (matterBarT0All_coef),                           intent(in)   :: coef
    ! output variables
    real (kind=pr), dimension(0:2,0:matterBarT0All_nmax), intent(out)  :: VCOEF
    ! local variables
    integer :: n
    real (kind=pr) :: nsat
    real (kind=pr) :: c0tau, c1tau, c1, c2
    real (kind=pr) :: ccs, ccv, coefc
    real (kind=pr) :: gSM, gNM, dNM, dSM
    real (kind=pr) :: mspSM, msnSM, msNM, kFSM, kFNM, zNM, znSM, zpSM ! some constants in neutrons (NM) and symetric matter (SM)
    real (kind=pr) :: d, m, ms, z, kF, kappa, f, epsk ! useful variables
    real (kind=pr) :: d1n_ms, d2n_ms, d3n_ms, d4n_ms ! derivatives of ms with respect to density at constant asymetry 
    real (kind=pr) :: d1n_z, d2n_z, d3n_z, d4n_z ! derivatives of z with respect to density at constant asymetry 
    real (kind=pr) :: d1z_f, d2z_f, d3z_f, d4z_f ! derivatives of f with respect to z at constant effective mass
    real (kind=pr) :: d1n_f, d2n_f, d3n_f, d4n_f !derivatives of f with respect to density at constant asymetry
    real (kind=pr) :: d1n_epsk, d2n_epsk, d3n_epsk, d4n_epsk !derivatives of kinetic energy volumic density with respect to density at constant asymetry
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0All_setup_coef_MMRL"
    if (lverb) write(*,*)"   Meta-EoS with relativistic kinetic energy"
    !
    nsat = coef%mm_nep(0,1)
    coefC = 1.0_pr / (8.0_pr * CST_pi2 * CST_hbc**3)
    !
    !definitions of msSM, msNM, kFSM, kFNM,zNM,zSM 
    !       dSM = 4._pr
    !       dNM = 2._pr
    gSM = ( 1.0_pr + coef%mm_mb)
    gNM = ( 1.0_pr + coef%mm_mb + coef%mm_db )
    msNM = CST_mnc2/gNM
    msnSM = CST_mnc2/gSM
    mspSM = CST_mpc2/gSM
    kFSM = (3._pr*CST_pi2*nsat/2.0_pr)**CST_p13
    kFNM = (3._pr*CST_pi2*nsat)**CST_p13
    znSM = CST_hbc*kFSM/msnSM
    zpSM = CST_hbc*kFSM/mspSM
    zNM = CST_hbc*kFNM/msNM
    !       write(*,*)"essai",zNM,kFNM,msNM,CST_mnc2,gNM,o_coef%mb,o_coef%db
    !
    !allocation of some useful variables for symmetric matter
    ! for neutrons
    !       d = dSM
    ms = msnSM
    m = CST_mnc2
    !       ms = m
    z = znSM
    kF = kFSM
    kappa = coef%mm_mb
    f = z*(1._pr+2._pr*z**2)*dsqrt(1._pr+z**2) - dlog(z+dsqrt(1._pr+z**2))
    epsk = coefC * (ms)**4 * f - nsat/2._pr * m
    !       if (i_emp%ikin.eq.0) epsk = 0._pr
    !
    !derivatives of effective mass with respect to density at constant asymetry
    d1n_ms = -m*(kappa/nsat)*(1.0_pr/(1.0_pr + kappa))**2
    d2n_ms = m*2.0_pr*(kappa/nsat)**2*(1.0_pr/(1.0_pr + kappa))**3
    d3n_ms = -m*3.0_pr*2.0_pr*(kappa/nsat)**3*(1.0_pr/(1.0_pr + kappa))**4
    d4n_ms = m*4.0_pr*3.0_pr*2.0_pr*(kappa/nsat)**4*(1.0_pr/(1.0_pr + kappa))**5
    !
    !derivatives of z with respect to density at constant asymetry
    d1n_z = z/(3.0_pr*nsat) + (CST_hbc/m)*(kappa/nsat)*kF
    d2n_z = -z/(3.0_pr*nsat**2) + d1n_z/(3.0_pr*nsat) + &
         (CST_hbc/(3.0_pr*m))*(kappa/nsat**2)*kF
    d3n_z = 2.0_pr*z/(3.0_pr*nsat**3) - 2.0_pr*d1n_z/(3.0_pr*nsat**2) + &
         & d2n_z/(3.0_pr*nsat) &
         & - (2.0_pr*CST_hbc/(9.0_pr*m))*(kappa/nsat**3)*kF
    d4n_z = -2.0_pr*z/(nsat**4) + 2.0_pr*d1n_z/(nsat**3) - d2n_z/(nsat**2) &
         & + d3n_z/(3.0_pr*nsat) &
         & + (10.0_pr*CST_hbc/(27.0_pr*m))*(kappa/nsat**4)*kF
    !
    !derivatives of f with respect to z at constant effective mass
    d1z_f = 8._pr*z**2*(dsqrt(1._pr+z**2))
    d2z_f = 8._pr*z*((2._pr+3._pr*z**2)/dsqrt(1._pr+z**2))
    d3z_f = 8._pr*((2._pr+9._pr*z**2+6._pr*z**4)/(1._pr+z**2)**(3._pr/2._pr))
    d4z_f = 24._pr*z*(2._pr*z**4+5._pr*z**2+4._pr)/(1._pr+z**2)**(5._pr/2._pr)
    !
    !derivatives of f with respect to density at constant asymetry
    d1n_f = d1z_f*d1n_z 
    d2n_f = d2z_f*d1n_z**2 + d1z_f*d2n_z 
    d3n_f = d3z_f*d1n_z**3 + 3._pr*d2z_f*d1n_z*d2n_z + d1z_f*d3n_z
    d4n_f = d4z_f*d1n_z**4 + 6._pr*d3z_f*d1n_z**2*d2n_z + 3._pr*d2z_f*d2n_z**2 + 4._pr*d2z_f*d1n_z*d3n_z + d1z_f*d4n_z 
    !
    !derivatives of kinetic energy volumique density with respect to density at constant asymetry
    d1n_epsk = 4._pr*coefC*ms**3*d1n_ms*f + coefC*ms**4*d1n_f - m / 2._pr
    d2n_epsk = 12._pr*coefC*ms**2*d1n_ms**2*f + 4._pr*coefC*ms**3*(d2n_ms*f + &
         & 2._pr*d1n_ms*d1n_f) + coefC*ms**4*d2n_f
    d3n_epsk = 24._pr*coefC*ms*d1n_ms**3*f + 36._pr*coefC*ms**2*d1n_ms*(d2n_ms*f &
         & + d1n_ms*d1n_f) &
         & + 4._pr*coefC*ms**3*(d3n_ms*f + 3._pr*d2n_ms*d1n_f + 3._pr*d1n_ms*d2n_f) &
         & + coefC*ms**4*d3n_f
    d4n_epsk = 24._pr*coefC*d1n_ms**4*f + 24._pr*coefC*ms*(6._pr*d1n_ms**2*d2n_ms*f &
         & + 4._pr*d1n_ms**3*d1n_f) &
         & + 12._pr*coefC*ms**2*(3._pr*d2n_ms**2*f + 4._pr*d1n_ms*d3n_ms*f &
         & + 12._pr*d1n_ms*d2n_ms*d1n_f + 6._pr*d1n_ms**2*d2n_f) &
         & + 4._pr*coefC*ms**3*(d4n_ms*f + 4._pr*d3n_ms*d1n_f + 6._pr*d2n_ms*d2n_f &
         & + 4._pr*d1n_ms*d3n_f) + coefC*ms**4*d4n_f
    !
    !isoscalar coefficients
    VCOEF(0,0) = coef%mm_nep(0,0) - epsk/nsat
    VCOEF(0,1) =                  + 3._pr*(epsk/nsat - d1n_epsk)
    VCOEF(0,2) = coef%mm_nep(0,2) - 9._pr*(2._pr*epsk/nsat - 2._pr*d1n_epsk &
         & + nsat*d2n_epsk)
    VCOEF(0,3) = coef%mm_nep(0,3) + 27._pr*(6._pr*epsk/nsat - 6._pr*d1n_epsk &
         & + 3._pr*nsat*d2n_epsk &
         & - nsat**2*d3n_epsk)
    VCOEF(0,4) = coef%mm_nep(0,4) - 81._pr*(24._pr*epsk/nsat - 24._pr*d1n_epsk &
         & + 12._pr*nsat*d2n_epsk &
         & - 4._pr*nsat**2*d3n_epsk + nsat**3*d4n_epsk)
    !
    ! for protons
    !       d = dSM
    ms = mspSM
    m = CST_mpc2
    !       ms = m
    z = zpSM
    kF = kFSM
    kappa = coef%mm_mb
    f = z*(1._pr+2._pr*z**2)*dsqrt(1._pr+z**2) - dlog(z+dsqrt(1._pr+z**2))
    epsk = coefC * (ms)**4 * f - nsat/2._pr * m
    !
    !derivatives of effective mass with respect to density at constant asymetry
    d1n_ms = -m*(kappa/nsat)*(1.0_pr/(1.0_pr + kappa))**2
    d2n_ms = m*2.0_pr*(kappa/nsat)**2*(1.0_pr/(1.0_pr + kappa))**3
    d3n_ms = -m*3.0_pr*2.0_pr*(kappa/nsat)**3*(1.0_pr/(1.0_pr + kappa))**4
    d4n_ms = m*4.0_pr*3.0_pr*2.0_pr*(kappa/nsat)**4*(1.0_pr/(1.0_pr + kappa))**5
    !
    !derivatives of z with respect to density at constant asymetry
    d1n_z = z/(3.0_pr*nsat) + (CST_hbc/m)*(kappa/nsat)*kF
    d2n_z = -z/(3.0_pr*nsat**2) + d1n_z/(3.0_pr*nsat) + &
         & (CST_hbc/(3.0_pr*m))*(kappa/nsat**2)*kF
    d3n_z = 2.0_pr*z/(3.0_pr*nsat**3) - 2.0_pr*d1n_z/(3.0_pr*nsat**2) + &
         & d2n_z/(3.0_pr*nsat) &
         & - (2.0_pr*CST_hbc/(9.0_pr*m))*(kappa/nsat**3)*kF
    d4n_z = -2.0_pr*z/(nsat**4) + 2.0_pr*d1n_z/(nsat**3) - d2n_z/(nsat**2) &
         & + d3n_z/(3.0_pr*nsat) &
         & + (10.0_pr*CST_hbc/(27.0_pr*m))*(kappa/nsat**4)*kF
    !
    !derivatives of f with respect to z at constant effective mass
    d1z_f = 8._pr*z**2*(dsqrt(1._pr+z**2))
    d2z_f = 8._pr*z*((2._pr+3._pr*z**2)/dsqrt(1._pr+z**2))
    d3z_f = 8._pr*((2._pr+9._pr*z**2+6._pr*z**4)/(1._pr+z**2)**(3._pr/2._pr))
    d4z_f = 24._pr*z*(2._pr*z**4+5._pr*z**2+4._pr)/(1._pr+z**2)**(5._pr/2._pr)
    !
    !derivatives of f with respect to density at constant asymetry
    d1n_f = d1z_f*d1n_z 
    d2n_f = d2z_f*d1n_z**2 + d1z_f*d2n_z 
    d3n_f = d3z_f*d1n_z**3 + 3._pr*d2z_f*d1n_z*d2n_z + d1z_f*d3n_z
    d4n_f = d4z_f*d1n_z**4 + 6._pr*d3z_f*d1n_z**2*d2n_z + 3._pr*d2z_f*d2n_z**2 &
         & + 4._pr*d2z_f*d1n_z*d3n_z + d1z_f*d4n_z 
    !
    !derivatives of kinetic energy volumique density with respect to density at constant asymetry
    d1n_epsk = 4._pr*coefC*ms**3*d1n_ms*f + coefC*ms**4*d1n_f - m / 2._pr
    d2n_epsk = 12._pr*coefC*ms**2*d1n_ms**2*f + 4._pr*coefC*ms**3*(d2n_ms*f &
         & + 2._pr*d1n_ms*d1n_f) + coefC*ms**4*d2n_f
    d3n_epsk = 24._pr*coefC*ms*d1n_ms**3*f + 36._pr*coefC*ms**2*d1n_ms*(d2n_ms*f &
         & + d1n_ms*d1n_f) &
         & + 4._pr*coefC*ms**3*(d3n_ms*f + 3._pr*d2n_ms*d1n_f + 3._pr*d1n_ms*d2n_f) &
         & + coefC*ms**4*d3n_f
    d4n_epsk = 24._pr*coefC*d1n_ms**4*f + 24._pr*coefC*ms*(6._pr*d1n_ms**2*d2n_ms*f &
         & + 4._pr*d1n_ms**3*d1n_f) &
         & + 12._pr*coefC*ms**2*(3._pr*d2n_ms**2*f + 4._pr*d1n_ms*d3n_ms*f &
         & + 12._pr*d1n_ms*d2n_ms*d1n_f + 6._pr*d1n_ms**2*d2n_f) &
         & + 4._pr*coefC*ms**3*(d4n_ms*f + 4._pr*d3n_ms*d1n_f + 6._pr*d2n_ms*d2n_f &
         & + 4._pr*d1n_ms*d3n_f) + coefC*ms**4*d4n_f
    !
    !isoscalar coefficients
    VCOEF(0,0) = VCOEF(0,0) - epsk/nsat
    VCOEF(0,1) = VCOEF(0,1) + 3._pr*(epsk/nsat - d1n_epsk)
    !if (lverb) write(*,*)"   param K prot (IS):",9._pr*(2._pr*epsk/nsat &
    !     & - 2._pr*d1n_epsk + nsat*d2n_epsk),&
    !     & 2._pr*epsk/nsat,- 2._pr*d1n_epsk,nsat*d2n_epsk
    VCOEF(0,2) = VCOEF(0,2) - 9._pr*(2._pr*epsk/nsat - 2._pr*d1n_epsk &
         & + nsat*d2n_epsk)
    VCOEF(0,3) = VCOEF(0,3) + 27._pr*(6._pr*epsk/nsat - 6._pr*d1n_epsk &
         & + 3._pr*nsat*d2n_epsk &
         & - nsat**2*d3n_epsk)
    VCOEF(0,4) = VCOEF(0,4) - 81._pr*(24._pr*epsk/nsat - 24._pr*d1n_epsk &
         & + 12._pr*nsat*d2n_epsk &
         & - 4._pr*nsat**2*d3n_epsk + nsat**3*d4n_epsk)
    !
    if (lverb) write(*,*)"   VCOEF (IS)"
    if (lverb) write(*,*)"   ",VCOEF(0,0),VCOEF(0,1),VCOEF(0,2),&
         & VCOEF(0,3),VCOEF(0,4),epsk
    !       write(*,*)
    !
    !
    !reallocation of variables for neutron matter
    ! 
    ! for neutrons
    !       d = dNM
    ms = msNM
    m = CST_mnc2
    !       ms = m
    z = zNM
    kF = kFNM
    kappa = coef%mm_mb + coef%mm_db 
    f = z*(1._pr+2._pr*z**2)*dsqrt(1._pr+z**2) - dlog(z+dsqrt(1._pr+z**2))
    epsk = coefC * (ms)**4 * f - nsat * m
    !write(*,*)"here",z,kF,f,epsk
    !       if (i_emp%ikin.eq.0) epsk = 0._pr
    !
    !derivatives of effective mass with respect to density at constant asymetry
    d1n_ms = -m*(kappa/nsat)*(1.0_pr/(1.0_pr + kappa))**2
    d2n_ms = m*2.0_pr*(kappa/nsat)**2*(1.0_pr/(1.0_pr + kappa))**3
    d3n_ms = -m*3.0_pr*2.0_pr*(kappa/nsat)**3*(1.0_pr/(1.0_pr + kappa))**4
    d4n_ms = m*4.0_pr*3.0_pr*2.0_pr*(kappa/nsat)**4*(1.0_pr/(1.0_pr + kappa))**5
    !
    !derivatives of z with respect to density at constant asymetry
    d1n_z = z/(3.0_pr*nsat) + (CST_hbc/m)*(kappa/nsat)*kF
    d2n_z = -z/(3.0_pr*nsat**2) + d1n_z/(3.0_pr*nsat) &
         & + (CST_hbc/(3.0_pr*m))*(kappa/nsat**2)*kF
    d3n_z = 2.0_pr*z/(3.0_pr*nsat**3) - 2.0_pr*d1n_z/(3.0_pr*nsat**2) &
         & + d2n_z/(3.0_pr*nsat) &
         & - (2.0_pr*CST_hbc/(9.0_pr*m))*(kappa/nsat**3)*kF
    d4n_z = -2.0_pr*z/(nsat**4) + 2.0_pr*d1n_z/(nsat**3) - d2n_z/(nsat**2) &
         & + d3n_z/(3.0_pr*nsat) &
         & + (10.0_pr*CST_hbc/(27.0_pr*m))*(kappa/nsat**4)*kF
    !
    !derivatives of f with respect to z at constant effective mass
    d1z_f = 8._pr*z**2*(dsqrt(1._pr+z**2))
    d2z_f = 8._pr*z*((2._pr+3._pr*z**2)/dsqrt(1._pr+z**2))
    d3z_f = 8._pr*((2._pr+9._pr*z**2+6._pr*z**4)/(1._pr+z**2)**(3._pr/2._pr))
    d4z_f = 24._pr*z*(2._pr*z**4+5._pr*z**2+4._pr)/(1._pr+z**2)**(5._pr/2._pr)
    !
    !derivatives of f with respect to density at constant asymetry
    d1n_f = d1z_f*d1n_z 
    d2n_f = d2z_f*d1n_z**2 + d1z_f*d2n_z 
    d3n_f = d3z_f*d1n_z**3 + 3._pr*d2z_f*d1n_z*d2n_z + d1z_f*d3n_z
    d4n_f = d4z_f*d1n_z**4 + 6._pr*d3z_f*d1n_z**2*d2n_z + 3._pr*d2z_f*d2n_z**2 &
         & + 4._pr*d2z_f*d1n_z*d3n_z + d1z_f*d4n_z 
    !
    !derivatives of kinetic energy volumique density with respect to density at constant asymetry
    d1n_epsk = 4._pr*coefC*ms**3*d1n_ms*f + coefC*ms**4*d1n_f - m
    d2n_epsk = 12._pr*coefC*ms**2*d1n_ms**2*f + 4._pr*coefC*ms**3*(d2n_ms*f &
         & + 2._pr*d1n_ms*d1n_f) + coefC*ms**4*d2n_f
    d3n_epsk = 24._pr*coefC*ms*d1n_ms**3*f + 36._pr*coefC*ms**2*d1n_ms*(d2n_ms*f &
         & + d1n_ms*d1n_f) &
         & + 4._pr*coefC*ms**3*(d3n_ms*f + 3._pr*d2n_ms*d1n_f + 3._pr*d1n_ms*d2n_f) &
         & + coefC*ms**4*d3n_f
    d4n_epsk = 24._pr*coefC*d1n_ms**4*f + 24._pr*coefC*ms*(6._pr*d1n_ms**2*d2n_ms*f &
         & + 4._pr*d1n_ms**3*d1n_f) &
         & + 12._pr*coefC*ms**2*(3._pr*d2n_ms**2*f + 4._pr*d1n_ms*d3n_ms*f &
         & + 12._pr*d1n_ms*d2n_ms*d1n_f + 6._pr*d1n_ms**2*d2n_f) &
         & + 4._pr*coefC*ms**3*(d4n_ms*f + 4._pr*d3n_ms*d1n_f + 6._pr*d2n_ms*d2n_f &
         & + 4._pr*d1n_ms*d3n_f) + coefC*ms**4*d4n_f
    !
    !isovector coefficients
    VCOEF(1,0) = coef%mm_nep(0,0) + coef%mm_nep(1,0) - epsk/nsat - VCOEF(0,0) - coef%mm_nep(2,0)
    VCOEF(1,1) = coef%mm_nep(1,1) + 3._pr*(epsk/nsat - d1n_epsk) - VCOEF(0,1) - coef%mm_nep(2,1)
    VCOEF(1,2) = coef%mm_nep(0,2) + coef%mm_nep(1,2) - 9._pr*(2._pr*epsk/nsat &
         & - 2._pr*d1n_epsk + nsat*d2n_epsk) - VCOEF(0,2) - coef%mm_nep(2,2)
    VCOEF(1,3) = coef%mm_nep(0,3) + coef%mm_nep(1,3) + 27._pr*(6._pr*epsk/nsat &
         & - 6._pr*d1n_epsk + 3._pr*nsat*d2n_epsk - nsat**2*d3n_epsk) - VCOEF(0,3) - coef%mm_nep(2,3)
    VCOEF(1,4) = coef%mm_nep(0,4) + coef%mm_nep(1,4) - 81._pr*(24._pr*epsk/nsat &
         & - 24._pr*d1n_epsk + 12._pr*nsat*d2n_epsk - 4._pr*nsat**2*d3n_epsk + nsat**3*d4n_epsk) &
         & - VCOEF(0,4) - coef%mm_nep(2,4)

    if (lverb) write(*,*)"   VCOEF (IV)"
    if (lverb) write(*,*)"   ",VCOEF(1,0),VCOEF(1,1),VCOEF(1,2),&
         & VCOEF(1,3),VCOEF(1,4)
    if (lverb) write(*,*)"   test epsk"
    if (lverb) write(*,*)"   ",epsk,f,d1n_f,d2n_f,d3n_f,d4n_f,z
    !
    ! non-quadratic contribution
    VCOEF(2,0) = coef%mm_nep(2,0)
    VCOEF(2,1) = coef%mm_nep(2,1)
    VCOEF(2,2) = coef%mm_nep(2,2)
    VCOEF(2,3) = coef%mm_nep(2,3)
    VCOEF(2,4) = coef%mm_nep(2,4)
    !
    if (lverb) write(*,'(a13,20f12.2)')"   coef(0,:):",VCOEF(0,:)
    if (lverb) write(*,'(a13,20f12.2)')"   coef(1,:):",VCOEF(1,:)
    if (lverb) write(*,'(a13,20f12.2)')"   coef(2,:):",VCOEF(2,:)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0All_setup_coef_MMRL
  !
  !
end module matterBarT0AllCoef
