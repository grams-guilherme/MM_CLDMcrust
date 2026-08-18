!
! ==============================================================
!
!                        MODULE matterBetaT0Io
!
! ==============================================================
!
!
!
! --------------------------NOTES-------------------------------
!
!  Calculate the meta equation of state
!
!
! --------------------Public subroutines------------------------
!
!
! --------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 27-03-2021
! Latest revision - 06-04-2021
! --------------------------------------------------------------
!
module matterBetaT0Io
  !
  use acc; use cst;
  use commType;
  use matterBetaT0Type;
  use matterBetaT0Coef;
  use matterBetaT0Core;
  !
  use matterBarT0AllIo;
  use matterBarT0AllCoef;
  use matterBarT0AllType;
  !
  use matterLepT0Core;
  use matterLepT0Type;
  !
  implicit none
  !
  public &
       matterBetaT0_write_beta_py, &
       matterBetaT0_write_beta, &
	   matterBetaT0_read_inputs
  !
  private
  !
contains
  !
  ! ************************************************************
  ! ************************************************************
  !                     PUBLIC SUBROUTINES
  ! ************************************************************
  ! ************************************************************
  !
  ! ------------------------------------------------------------
  ! This routine calculate the meta-model EoS for densities
  ! given in aDen.
  ! ------------------------------------------------------------
  !
  subroutine matterBetaT0_write_beta_py(mf_model, ffg_type, mm_type, mm_paramR, &
       & qyc_type, qyc_paramR, pair_model, pair_type, pair_bcs, pair_paramR, &
       & beta_muon, beta_neutrino, nDen, aDen, aOut, aOutL)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_max),             intent(in)  :: mf_model
    character(len=common_length_max),             intent(in)  :: ffg_type
    character(len=common_length_max),             intent(in)  :: mm_type
    character(len=common_length_max),             intent(in)  :: qyc_type
    real (kind=pr), dimension(matterBarT0All_Param_MM),   intent(in)  :: mm_paramR
!    integer, dimension(matterBarT0All_Param_MM), intent(in)  :: mm_eparam
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(in)  :: qyc_paramR
!    integer, dimension(matterBarT0All_Param_Qyc) :: qyc_eparam
    character(len=common_length_max),             intent(in)  :: pair_model
    character(len=common_length_max),             intent(in)  :: pair_type
    character(len=common_length_max),             intent(in)  :: pair_bcs
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(in)  :: pair_paramR
    character(len=common_length_max),             intent(in)  :: beta_muon
    character(len=common_length_max),             intent(in)  :: beta_neutrino
    integer,                                      intent(in)  :: nDen
    real (kind=pr), dimension(nDen),              intent(in)  :: aDen
    !
    ! output variables
    !
    real (kind=pr), dimension(nDen,72), intent(out) :: aOut
    real (kind=pr), dimension(nDen,36), intent(out) :: aOutL
    !
    ! local variables
    !
    integer, dimension(matterBarT0All_Param_MM)  :: mm_param
    !integer, dimension(matterBarT0All_Param_Qyc) :: qyc_param
    !
    TYPE (matterBarT0All_coef)    :: coefbar
    TYPE (matterLepT0_coef)       :: coeflep
    !
    TYPE (matterBetaT0_den)       :: denbeta
    TYPE (matterBarT0All_thermo)  :: mattall
    TYPE (matterLepT0_thermo)     :: mattlep
    TYPE (matterBetaT0_thermo)    :: mattbeta
    !
    real (kind=pr) :: n_nuc, d_nuc
    integer        :: iden
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    call matterBarT0All_convert_MM(mm_paramR, mm_param)
    !mm_param(:) = int( mm_eparamR(:) )
    !qyc_param(:) = int( qyc_eparamR(:) )
    !
    if (lverb) write(*,*)" - enter matterBetaT0_write_AM_py"
    !
    ! set up coefficients
    !
    call matterBetaT0_setup_coef(coefbar, coeflep, mf_model, pair_model, ffg_type=ffg_type, &
         & mm_type=mm_type,mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_paramR, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_paramR)
    call matterLepT0_setup_coef(coeflep)
    !
    ! Calculate EOS
    !
    if (lverb) write(*,*)"nDen:",nDen
    !
    if (lverb) write(*,*)"   Asymmetric matter"
    ! The header for the output here :
    if (lverb) write(*,'(a4,22a12)')"iden", "n_nuc", "d_nuc", "kF_nuc", &
         & "n_n", "n_p", "kF_n", "kF_p", "rho_nuc", "E/A_nuc", "Esym_nuc", "Esym2_nuc", &
         & "mu_n", "mu_p", "mu_np", "P_nuc", "K_nuc", "u_n", "u_p", "h_nuc", "cs^2_nuc"
    !
    do iden = 1, nDen
       !
       ! set the densities from the input array aDen
       !
       n_nuc = aDen(iden)
       d_nuc = denbeta%d_nuc
       if (iden.eq.1) d_nuc=0.9
       !
       call matterBetaT0_setup_matter(n_nuc, d_nuc, beta_muon, beta_neutrino, coefbar, coeflep, denbeta, mattall, mattlep, mattbeta)
       !
       if (lverb) write(*,'(i4,20f12.4)')iden, denbeta%n_nuc, denbeta%d_nuc, denbeta%kF_nuc, &
            & denbeta%n_n, denbeta%n_p, denbeta%kF_n, denbeta%kF_p, &
            & mattbeta%rho_nuc, mattbeta%e2a_nuc, mattbeta%esym_nuc, mattbeta%esym2_nuc,  &
            & mattbeta%mu_n, mattbeta%mu_p, mattbeta%mu_np, mattbeta%pre_nuc, mattbeta%k_nuc, mattbeta%umf_n, &
            & mattbeta%umf_p, mattbeta%h_nuc, mattbeta%cs2_nuc
       !
       aOut(iden,1)  = denbeta%n_sat
       aOut(iden,2)  = denbeta%n_nuc
       aOut(iden,3)  = denbeta%d_nuc
       aOut(iden,4)  = denbeta%kF_nuc
       aOut(iden,5)  = denbeta%n_n
       aOut(iden,6)  = denbeta%n_p
       aOut(iden,7)  = denbeta%kF_n
       aOut(iden,8)  = denbeta%kF_p
       aOut(iden,9)  = denbeta%EF_n
       aOut(iden,10) = denbeta%EF_p
       aOut(iden,11) = denbeta%gF_n
       aOut(iden,12) = denbeta%gF_p
       aOut(iden,13) = denbeta%delta
       aOut(iden,14) = denbeta%n_q
       aOut(iden,15) = denbeta%d_q
       aOut(iden,16) = denbeta%n_u
       aOut(iden,17) = denbeta%n_d
       aOut(iden,18) = denbeta%n_s
       aOut(iden,19) = denbeta%kF_u
       aOut(iden,20) = denbeta%kF_d
       aOut(iden,21) = denbeta%kF_s
       aOut(iden,22) = denbeta%n_b
       aOut(iden,23) = denbeta%d_b
       aOut(iden,24) = mattbeta%ms_n
       aOut(iden,25) = mattbeta%ms_p
       aOut(iden,26) = mattbeta%umf_n
       aOut(iden,27) = mattbeta%umf_p
       aOut(iden,28) = mattbeta%mu_n
       aOut(iden,29) = mattbeta%mu_p
       aOut(iden,30) = mattbeta%mu_np
       aOut(iden,31) = mattbeta%mu_u
       aOut(iden,32) = mattbeta%mu_d
       aOut(iden,33) = mattbeta%mu_s
       aOut(iden,34) = mattbeta%nu_n
       aOut(iden,35) = mattbeta%nu_p
       aOut(iden,36) = mattbeta%nu_np
       aOut(iden,37) = mattbeta%nu_u
       aOut(iden,38) = mattbeta%nu_d
       aOut(iden,39) = mattbeta%nu_s
       aOut(iden,40) = mattbeta%EF_n
       aOut(iden,41) = mattbeta%EF_p
       aOut(iden,42) = mattbeta%gap_n
       aOut(iden,43) = mattbeta%gap_p
       aOut(iden,44) = mattbeta%gap_lowd_n
       aOut(iden,45) = mattbeta%gap_lowd_p
       aOut(iden,46) = mattbeta%rho_nuc
       aOut(iden,47) = mattbeta%rho_b
       aOut(iden,48) = mattbeta%rho_q
       aOut(iden,49) = mattbeta%e2a_nuc
       aOut(iden,50) = mattbeta%e2a_b
       aOut(iden,51) = mattbeta%e2a_q
       aOut(iden,52) = mattbeta%e2v_nuc
       aOut(iden,53) = mattbeta%e2v_b
       aOut(iden,54) = mattbeta%e2v_q
       aOut(iden,55) = mattbeta%esym_nuc
       aOut(iden,56) = mattbeta%esym2_nuc
       aOut(iden,57) = mattbeta%esym_b
       aOut(iden,58) = mattbeta%esym2_b
       aOut(iden,59) = mattbeta%esym_q
       aOut(iden,60) = mattbeta%esym2_q
       aOut(iden,61) = mattbeta%pre_nuc
       aOut(iden,62) = mattbeta%pre_b
       aOut(iden,63) = mattbeta%pre_q
       aOut(iden,64) = mattbeta%h_nuc
       aOut(iden,65) = mattbeta%h_b
       aOut(iden,66) = mattbeta%h_q
       aOut(iden,67) = mattbeta%k_nuc
       aOut(iden,68) = mattbeta%k_b
       aOut(iden,69) = mattbeta%k_q
       aOut(iden,70) = mattbeta%cs2_nuc
       aOut(iden,71) = mattbeta%cs2_b
       aOut(iden,72) = mattbeta%cs2_q
       !
       ! and add the lepton contribution
       !
       aOutL(iden,1) = denbeta%n_lep
       aOutL(iden,2) = denbeta%n_e
       aOutL(iden,3) = denbeta%n_muon
       aOutL(iden,4) = denbeta%n_nue
       aOutL(iden,5) = denbeta%n_numuon
       aOutL(iden,6) = denbeta%kF_e
       aOutL(iden,7) = denbeta%kF_muon
       aOutL(iden,8) = denbeta%kF_nue
       aOutL(iden,9) = denbeta%kF_numuon
       aOutL(iden,10) = mattlep%rho_lep
       aOutL(iden,11) = mattlep%rho_e
       aOutL(iden,12) = mattlep%rho_muon
       aOutL(iden,13) = mattlep%rho_nue
       aOutL(iden,14) = mattlep%rho_numuon
       aOutL(iden,15) = mattlep%e2v_lep
       aOutL(iden,16) = mattlep%e2v_e
       aOutL(iden,17) = mattlep%e2v_muon
       aOutL(iden,18) = mattlep%e2v_nue
       aOutL(iden,19) = mattlep%e2v_numuon
       aOutL(iden,20) = mattlep%e2n_lep
       aOutL(iden,21) = mattlep%e2n_e
       aOutL(iden,22) = mattlep%e2n_muon
       aOutL(iden,23) = mattlep%e2n_nue
       aOutL(iden,24) = mattlep%e2n_numuon
       aOutL(iden,25) = mattlep%pre_lep
       aOutL(iden,26) = mattlep%pre_e
       aOutL(iden,27) = mattlep%pre_muon
       aOutL(iden,28) = mattlep%pre_nue
       aOutL(iden,29) = mattlep%pre_numuon
       aOutL(iden,30) = mattlep%mu_e
       aOutL(iden,31) = mattlep%mu_muon
       aOutL(iden,32) = mattlep%mu_nue
       aOutL(iden,33) = mattlep%mu_numuon
       aOutL(iden,34) = mattlep%h_lep
       aOutL(iden,35) = mattlep%k_lep
       aOutL(iden,36) = mattlep%cs2_lep
       !
       if (denbeta%n_b.gt.0.2.and.(mattbeta%cs2_b.gt.1.0.or.mattbeta%cs2_b.le.0.0)) exit
       !
       if (denbeta%n_b.gt.2.0) exit
       !
    enddo
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBetaT0_write_beta_py
  !
  !
  !
  ! -------------------------------------------------------------
  ! This routine calculate the EoS by looping over the
  ! density.
  ! -------------------------------------------------------------
  !
  subroutine matterBetaT0_write_beta(i_path,i_name)
    !
    character(len=50), intent(in), optional       :: i_path
    character(len=20), intent(in), optional       :: i_name
    !
    ! local variables
    !
    character(len=common_length_max)             :: mf_model
    character(len=common_length_max)             :: pair_model
    character(len=common_length_2)             :: ffgtype
    character(len=common_length_max)             :: mm_type
    character(len=common_length_max)             :: qyc_type
    character(len=common_length_max)             :: pair_type
    character(len=common_length_max)             :: pair_bcs
    integer, dimension(matterBarT0All_Param_MM)          :: mm_param
    real (kind=pr), dimension(matterBarT0All_Param_Qyc)  :: qyc_param
    real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pair_param
    character(len=common_length_max)             :: beta_muon
    character(len=common_length_max)             :: beta_neutrino
    !
    ! local variables
    !
    TYPE (matterBarT0All_coef)    :: coefbar
    TYPE (matterLepT0_coef)       :: coeflep
    TYPE (matterBetaT0_den)       :: denbeta
    TYPE (matterBarT0All_thermo)  :: mattall
    TYPE (matterLepT0_thermo)     :: mattlep
    TYPE (matterBetaT0_thermo)    :: mattbeta
    !
    type (matterBetaT0_outfname)  :: fname
    !
    real (kind=pr) :: n_nuc, d_nuc
    real (kind=pr) :: n_step
    integer        :: id, iden
    real (kind=pr) :: ptest
    !
    character (len=50) :: cbase
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBetaT0_write_beta"
    !
    ! Read inputs
    !
    call matterBetaT0_read_inputs(mf_model, pair_model, ffgtype, &
       & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, &
       & pair_param, beta_muon, beta_neutrino)
    !
    ! set up coefficients
    !
    call matterBarT0All_setup_coef(coefbar, mf_model, pair_model, ffgtype=ffgtype, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_param, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_param)
    call matterLepT0_setup_coef(coeflep)
    !
    ! you can use the default storage folder and name
    !
    if (present(i_path)) then
       call matterBetaT0_setup_fname(beta_muon, fname, i_path, i_name)
    else
       call matterBetaT0_setup_fname(beta_muon, fname)
    endif
    !
    ! densities (nucleons)
    !
    open(70,file=adjustl(trim(fname%full)//"-den-bar.dat"),status="unknown")
    write(70,'(a1,a40,f10.3)')"#","Asymmetric quarkyonic matter at beta equilibrium"
    write(70,'(a6,20a14)')"# iden","n_B","d_nuc","xmuon","kFnuc","n_nuc","n_n","n_p","n_e",&
         & "n_muon","n_q","n_qu","n_qd"
    !
    ! thermodynamical properties (Baryons)
    !
    open(80,file=adjustl(trim(fname%full)//"-thermo-bar.dat"),status="unknown")
    write(80,'(a1,a40,f10.3)')"#","Asymmetric nucleonic matter  at beta equilibrium"
    write(80,'(a6,20a14)')"# iden","n_B","d_nuc","rho_B","E/A","mu_n",&
         & "mu_np","P_B","K_B","(vs/c)^2"
    !
    ! thermodynamical properties (Electrons)
    !
    open(81,file=adjustl(trim(fname%full)//"-thermo-el.dat"),status="unknown")
    write(81,'(a1,a40,f10.3)')"#","Electron contribution to asymmetric nucleonic matter  at beta equilibrium"
    write(81,'(a4,20a14)')"iden","density","delta","x_muon","n_e","mu","E/A","E/A UR","P","P UR","K","K UR"
    !
    ! thermodynamical properties (Muons)
    !
    open(82,file=adjustl(trim(fname%full)//"-thermo-muons.dat"),status="unknown")
    write(82,'(a1,a40,f10.3)')"#","Muon contribution to asymmetric nucleonic matter  at beta equilibrium"
    write(82,'(a4,20a14)')"iden","density","delta","x_muon","n_muon","mu","E/A","E/A UR","P","P UR","K","K UR"
    !
    ! thermodynamical properties (All)
    !
    open(90,file=adjustl(trim(fname%full)//"-thermo-all.dat"),status="unknown")
    write(90,'(a1,a40,f10.3)')"#","All (Baryons+Leptons) contributions to asymmetric nucleonic matter  at beta equilibrium"
    write(90,'(a4,20a14)')"iden","density","delta","x_muon","E/A","P","cs^2"
    !
    ! density step
    n_step = CST_nsat / 5._pr
    iden = 0
    !
    do 
       !
       iden = iden + 1
       if (iden.gt.common_nden) then
          write(*,*)"iden:",iden
          write(*,*)"common_nden",common_nden
          stop ("code interrupted: increase common_nden")
       endif
       !
       n_nuc = iden * n_step
       d_nuc = denbeta%d_nuc
       if (iden.eq.1) d_nuc=0.9
       !
       ! Calculate Baryon properties
       !
       call matterBetaT0_setup_matter(n_nuc, d_nuc, beta_muon, beta_neutrino, coefbar, &
            & coeflep, denbeta, mattall, mattlep, mattbeta)
       !
       ptest = -denbeta%n_b*mattbeta%e2a_b + denbeta%n_n * mattbeta%mu_n + denbeta%n_p * mattbeta%mu_p
       !
       if (lverb) write(*,'(i4,13f14.4)')iden, denbeta%n_b, denbeta%n_e, &
            & mattlep%mu_e, mattlep%e2v_e, mattlep%pre_e, denbeta%n_muon, &
            & mattlep%mu_muon, mattlep%e2v_muon, mattlep%pre_muon
!       if (matterBetaT0_lverb) write(*,'(i4,13f14.4)')iden, denbeta%n_b, mattbeta%e2v_b, &
!            & mattbeta%pre_b, ptest, mattbeta%cs2_b, mattbeta%esym_b, mattbeta%esym2_b, mattbeta%k_b, &
!            & mattbeta%mu_n, mattbeta%mu_p, mattbeta%umf_n
       !
       write(70,'(i6,20f14.3)')iden,denbeta%n_b, denbeta%d_nuc, denbeta%x_muon, &
            & denbeta%kF_nuc, denbeta%n_nuc, &
            & denbeta%n_n, denbeta%n_p, denbeta%n_e, denbeta%n_muon
       !
       write(80,'(i6,20f14.3)')iden,denbeta%n_b, denbeta%d_nuc, &
            & mattall%rho_b, mattall%e2v_b, mattall%mu_n, mattall%mu_p, mattall%pre_b, &
            & mattall%k_b, mattall%cs2_b
       !
       write(81,'(i4,20f14.4)')iden, denbeta%n_b, denbeta%d_nuc, denbeta%x_muon, denbeta%n_e, &
            & mattlep%mu_e, mattlep%e2v_e, mattlep%pre_e
       !
       write(82,'(i4,20f14.4)')iden, denbeta%n_b, denbeta%d_nuc, denbeta%x_muon, denbeta%n_muon, &
            & mattlep%mu_muon, mattlep%e2v_muon, mattlep%pre_muon
       !
       write(90,'(i4,20f14.4)')iden, denbeta%n_b, denbeta%d_nuc, denbeta%x_muon, &
            & mattbeta%e2a_b, mattbeta%pre_b, mattbeta%cs2_b
       !
       if (denbeta%n_b.gt.0.2.and.(mattbeta%cs2_b.gt.1.0.or.mattbeta%cs2_b.le.0.0)) exit
       !
       if (denbeta%n_b.gt.2.0) exit
       !
    enddo
    !
    close(70); close(80); close(81); close(82); close(90);
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBetaT0_write_beta
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************

  !
  ! ======================================================
  ! ======================================================
  !
  ! Read inputs in file or as arguments
  !
  ! ======================================================
  ! ======================================================
  !
  subroutine matterBetaT0_read_inputs(mf_model, pair_model, ffgtype, &
       & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, &
       & pair_param, beta_muon, beta_neutrino)
    !
    implicit none
    !
    ! ------------------------------
    ! Output variables
    ! ------------------------------
    !
    character(len=common_length_max),             intent(out)  :: mf_model
    character(len=common_length_max),             intent(out)  :: pair_model
    character(len=common_length_2),             intent(out)  :: ffgtype
    character(len=common_length_max),             intent(out)  :: mm_type
    character(len=common_length_max),             intent(out)  :: qyc_type
    character(len=common_length_max),             intent(out)  :: pair_type
    character(len=common_length_max),             intent(out)  :: pair_bcs
!    real (kind=pr), dimension(matterBarT0All_Param_FFG),  intent(out)  :: ffg_param
    integer, dimension(matterBarT0All_Param_MM),          intent(out)  :: mm_param
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(out)  :: qyc_param
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(out)  :: pair_param
    character(len=common_length_max),             intent(out)  :: beta_muon
    character(len=common_length_max),             intent(out)  :: beta_neutrino
    !
    ! ------------------------------
    ! Local variables
    ! ------------------------------
    !
    ! .....................
    ! get argument
    ! .....................
    !
    integer :: num_args, ix
    character(len=common_length_max), dimension(:), allocatable :: args
    !
    ! .....................
    ! read input file
    ! .....................
    !
    character(len=common_length_max) :: set_beta_muon, set_beta_neutrino
    namelist /nml_matterBetaT0/set_beta_muon, set_beta_neutrino
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBetaT0_read_inputs"
    !
    ! count the number of arguments passed to the code
    !
    num_args = command_argument_count()
    !
    ! check that eosT0Bar_param_max (the parameter defining the
    ! maximum number of input parameters is larger than the
    ! number of parameters passed to the code
    !
    if (num_args.gt.matterBetaT0ArgMax) then
       !
       write(*,*)" code : matterBetaT0Matter.f95"
       write(*,*)" issue: number of parameters given to the code"
       write(*,*)
       write(*,*)" reason:"
       write(*,*)"    The number of parameters given as argument"
       write(*,*)"    exceed the maximum number of parameters."
       write(*,*)
       write(*,*)" solution:"
       write(*,*)"    Go to matterBetaT0Type.f95 and increase the"
       write(*,*)"    value of the parameter matterBetaT0ArgMax"
       write(*,*)
       write(*,*)" Code stopped"
       stop
       !
    endif
    !
    if (num_args.eq.0) then
       !
       if (lverb) &
            & write(*,*)"  read args from input file: inputs/matterBetaT0.in"
       !
       open(unit=10, file="inputs/matterBetaT0.in", status="old")
       read( unit = 10, nml = nml_matterBetaT0 )
       beta_muon     = set_beta_muon
       beta_neutrino = set_beta_neutrino
       close(10)
       !
    else if (num_args.ge.1) then
       !
       if (lverb) write(*,*)"  read args from prompt"
       !
       allocate(args(num_args))
       !

       do ix = 1, num_args
          call get_command_argument(ix,args(ix))
       end do
       !
       ! args contains the name of the considered model for the baryons
       !    - args(1): with_muon
       !
       read(args(1),'(a20)')beta_muon
       read(args(2),'(a20)')beta_neutrino
       !
       deallocate(args)
       !
    else
       !
       write(*,*)" code: matterBetaT0Io.f95"
       write(*,*)" issue: arguments"
       write(*,*)
       write(*,*)" Possible reasons:"
       write(*,*)"    - No argument : take default arguments defined in inputs/matterBetaT0.in"
       write(*,*)"    - 1 argument : argument passed is wrong (more than 20 characters)"
       write(*,*)"    - more than 1 argument : the code accept 0 or 1 argument only"
       write(*,*)
       write(*,*)" Exemples:"
       write(*,*)"    - ./matterBetaT0.e "
       write(*,*)"    - ./matterBetaT0.e with_muon"
       write(*,*)
       write(*,*)" Code stopped"
       stop
       !
    end if
    !
    if (lverb) write(*,*)" - finalize matterBetaT0_read_inputs"
    !
    ! write on the screen the values of the input parameters
    !
    if (lverb) write(*,*)"   Input parameters:"
    if (lverb) write(*,*)"   muon :",adjustl(trim(beta_muon))
    write(*,*)"   muon :",adjustl(trim(beta_muon))
    !
    ! ======================================================
    ! Set up input for the baryon component
    ! ======================================================
    !
    call matterBarT0All_read_inputs(mf_model, pair_model, ffgtype, &
         & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, pair_param)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - end of matterBetaT0_read_inputs"
    !
  end subroutine matterBetaT0_read_inputs
  !
  !
  subroutine matterBetaT0_setup_fname(i_beta_muon, o_fname, i_path, i_name)
    !
    use version;
    !
    implicit none
    !
    ! output variables
    character(len=common_length_max), intent(in) :: i_beta_muon
    character(len=50),           intent(in), optional    :: i_path
    character(len=20),           intent(in), optional    :: i_name
    ! output variables
    type (matterBetaT0_outfname),  intent(out)         :: o_fname
    !
    if (lverb) write(*,*)" - enter matterBetaT0_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/matterBetaT0/"
    endif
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
       write(o_fname%name,*)trim(adjustl(i_beta_muon))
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
  end subroutine matterBetaT0_setup_fname
  !
  !
end module matterBetaT0Io
