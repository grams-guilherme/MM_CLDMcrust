!
! ==============================================================
!
!                        MODULE matterTotT0Io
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
! Date: 01-12-2021
! Latest revision - 01-12-2021
! --------------------------------------------------------------
!
module matterTotT0Io
  !
  use acc; use cst; use commType;
  use matterTotT0Type;
  use matterTotT0Coef;
  use matterTotT0Core;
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
       matterTotT0_write_AM_py, &
       matterTotT0_write_AM, &
           matterTotT0_read_inputs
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
  subroutine matterTotT0_write_AM_py(mfModel, ffgtype, mm_type, mm_paramR, &
       & qyc_type,chempot_version, qyc_paramR, pair_model, pair_type, pair_bcs, pair_paramR, &
       & fmuon, fneutrino, fbnuc, fblep, nDen, aDen, aOut, aOutL)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_3),             intent(in)  :: mfModel
    character(len=common_length_2),             intent(in)  :: ffgtype
    character(len=common_length_4),             intent(in)  :: mm_type
    character(len=common_length_7),             intent(in)  :: qyc_type
    character(len=common_length_7),             intent(in)  :: chempot_version
    real (kind=pr), dimension(matterBarT0All_Param_MM), intent(in)  :: mm_paramR
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(in)  :: qyc_paramR
    character(len=common_length_3),             intent(in)  :: pair_model
    character(len=common_length_5),             intent(in)  :: pair_type
    character(len=common_length_3),             intent(in)  :: pair_bcs 
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(in)  :: pair_paramR
    character(len=common_length_1),               intent(in)  :: fmuon
    character(len=common_length_1),               intent(in)  :: fneutrino
    character(len=common_length_1),               intent(in)  :: fbnuc
    character(len=common_length_1),               intent(in)  :: fblep
    integer,                                      intent(in)  :: nDen
    real (kind=pr), dimension(nDen,3),            intent(in)  :: aDen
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
    TYPE (matterTotT0_den)        :: dentot
    TYPE (matterBarT0All_thermo)  :: mattall
    TYPE (matterLepT0_thermo)     :: mattlep
    TYPE (matterTotT0_thermo)     :: matttot
    !
    real (kind=pr) :: n_nuc, d_nuc, y_e, y_muon
    integer        :: iden
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterTotT0_write_AM_py"
    !
    if (lverb.and.fmuon.eq."n") write(*,*)"   no muons"
    if (lverb.and.fmuon.eq."y") write(*,*)"   with muons"
    if (lverb.and.fbnuc.eq."n") write(*,*)"   no beta equilibrium for nucleons, ye=",y_e
    if (lverb.and.fbnuc.eq."y") write(*,*)"   beta equilibrium for nucleons"
    if (lverb.and.fblep.eq."n") write(*,*)"   no beta equilibrium for leptons, ye=",y_e
    if (lverb.and.fblep.eq."y") write(*,*)"   beta equilibrium for leptons"
    !
    call matterBarT0All_convert_MM(mm_paramR, mm_param)
    !mm_param(:) = int( mm_paramR(:) )
    !qyc_param(:) = int( qyc_paramR(:) )
    !
    ! set up coefficients
    !
    call matterTotT0_setup_coef(coefbar, coeflep, mfModel, pair_model, ffg_type=ffgtype, &
         & mm_type=mm_type,mm_param=mm_param, qyc_type=qyc_type, chempot_version=chempot_version, qyc_param=qyc_paramR, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_paramR)
    !
    ! Calculate EOS
    !
    if (lverb) write(*,*)"nDen:",nDen
    !
    if (lverb) write(*,*)"   Asymmetric matter"
    !
    ! The header for the output here :
    if (lverb) write(*,'(a4,22a12)')"iden", "n_nuc", "d_nuc", "kF_nuc", &
         & "n_n", "n_p", "kF_n", "kF_p", "rho_nuc", "E/A_nuc", "Esym_nuc", "Esym2_nuc", &
         & "nu_n", "nu_p", "nu_np", "P_nuc", "K_nuc", "u_n", "u_p", "h_nuc", "cs^2_nuc"
    !
    do iden = 1, nDen
       !
       ! set the densities from the input array aDen
       !
       n_nuc  = aDen(iden,1)
       y_e    = aDen(iden,2) ! y_e = n_e / n_b
       y_muon = aDen(iden,3) ! y_muon = n_muon / n_b
       d_nuc = 1._pr - 2._pr * ( y_e + y_muon )
       !
       ! start from previous solution:
       !
       if (fbnuc.eq."y") then
          if (iden.eq.1) then
             d_nuc=0.9_pr
             y_e = 0.1_pr
          else
             d_nuc = dentot%d_nuc
             y_e = dentot%y_e
          endif
       endif
       if (fblep.eq."y") then
          y_muon = dentot%y_muon
          if (iden.eq.1) y_muon=0.0_pr
       endif
       !
       call matterTotT0_setup_matter(n_nuc, d_nuc, y_e, y_muon, fmuon, fneutrino, &
            & fbnuc, fblep, coefbar, coeflep, dentot, mattall, mattlep, matttot)
       !
       if (lverb) write(*,'(i4,20f12.4)')iden, dentot%n_nuc, dentot%d_nuc, dentot%kF_nuc, &
            & dentot%n_n, dentot%n_p, dentot%kF_n, dentot%kF_p, &
            & matttot%rho_nuc, matttot%e2a_nuc, matttot%esym_nuc, matttot%esym2_nuc,  &
            & matttot%nu_n, matttot%nu_p, matttot%nu_np, matttot%pre_nuc, matttot%k_nuc, &
            & matttot%umf_n, matttot%umf_p, matttot%h_nuc, matttot%cs2_nuc
       !

       aOut(iden,1)  = dentot%n_sat
       aOut(iden,2)  = dentot%n_nuc
       aOut(iden,3)  = dentot%d_nuc
       aOut(iden,4)  = dentot%kF_nuc
       aOut(iden,5)  = dentot%n_n
       aOut(iden,6)  = dentot%n_p
       aOut(iden,7)  = dentot%kF_n
       aOut(iden,8)  = dentot%kF_p
       aOut(iden,9)  = dentot%EF_n
       aOut(iden,10) = dentot%EF_p
       aOut(iden,11) = dentot%gF_n
       aOut(iden,12) = dentot%gF_p
       aOut(iden,13) = dentot%delta
       aOut(iden,14) = dentot%n_q
       aOut(iden,15) = dentot%d_q
       aOut(iden,16) = dentot%n_u
       aOut(iden,17) = dentot%n_d
       aOut(iden,18) = dentot%n_s
       aOut(iden,19) = dentot%kF_u
       aOut(iden,20) = dentot%kF_d
       aOut(iden,21) = dentot%kF_s
       aOut(iden,22) = dentot%n_b
       aOut(iden,23) = dentot%d_b
       aOut(iden,24) = matttot%ms_n
       aOut(iden,25) = matttot%ms_p
       aOut(iden,26) = matttot%umf_n
       aOut(iden,27) = matttot%umf_p
       aOut(iden,28) = matttot%mu_n
       aOut(iden,29) = matttot%mu_p
       aOut(iden,30) = matttot%mu_np
       aOut(iden,31) = matttot%mu_u
       aOut(iden,32) = matttot%mu_d
       aOut(iden,33) = matttot%mu_s
       aOut(iden,34) = matttot%nu_n
       aOut(iden,35) = matttot%nu_p
       aOut(iden,36) = matttot%nu_np
       aOut(iden,37) = matttot%nu_u
       aOut(iden,38) = matttot%nu_d
       aOut(iden,39) = matttot%nu_s
       aOut(iden,40) = matttot%gap_n
       aOut(iden,41) = matttot%gap_p
       aOut(iden,42) = matttot%gap_lowd_n
       aOut(iden,43) = matttot%gap_lowd_p
       aOut(iden,44) = matttot%rho_nuc
       aOut(iden,45) = matttot%rho_b
       aOut(iden,46) = matttot%rho_q
       aOut(iden,47) = matttot%e2a_nuc
       aOut(iden,48) = matttot%e2a_b
       aOut(iden,49) = matttot%e2a_q
       aOut(iden,50) = matttot%e2v_nuc
       aOut(iden,51) = matttot%e2v_b
       aOut(iden,52) = matttot%e2v_q
       aOut(iden,53) = matttot%esym_nuc
       aOut(iden,54) = matttot%esym2_nuc
       aOut(iden,55) = matttot%esym_b
       aOut(iden,56) = matttot%esym2_b
       aOut(iden,57) = matttot%esym_q
       aOut(iden,58) = matttot%esym2_q
       aOut(iden,59) = matttot%pre_nuc
       aOut(iden,60) = matttot%pre_b
       aOut(iden,61) = matttot%pre_q
       aOut(iden,62) = matttot%h_nuc
       aOut(iden,63) = matttot%h_b
       aOut(iden,64) = matttot%h_q
       aOut(iden,65) = matttot%k_nuc
       aOut(iden,66) = matttot%k_b
       aOut(iden,67) = matttot%k_q
       aOut(iden,68) = matttot%cs2_nuc
       aOut(iden,69) = matttot%cs2_b
       aOut(iden,70) = matttot%cs2_q
       !
       ! and add the lepton contribution
       !
       aOutL(iden,1) = dentot%n_lep
       aOutL(iden,2) = dentot%n_e
       aOutL(iden,3) = dentot%n_muon
       aOutL(iden,4) = dentot%n_nue
       aOutL(iden,5) = dentot%n_numuon
       aOutL(iden,6) = dentot%kF_e
       aOutL(iden,7) = dentot%kF_muon
       aOutL(iden,8) = dentot%kF_nue
       aOutL(iden,9) = dentot%kF_numuon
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
       !if (dentot%n_b.gt.0.2.and.(matttot%cs2_b.gt.1.0.or.matttot%cs2_b.le.0.0)) exit
       !
       !if (dentot%n_b.gt.2.0) exit
       !
    enddo
    !
    ! Write here the calculation of the sound speed at beta equilibrium (if it is required)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - exit matterTotT0_write_AM_py"
    !
  end subroutine matterTotT0_write_AM_py
  !
  !
  !
  ! -------------------------------------------------------------
  ! This routine calculate the EoS by looping over the
  ! density.
  ! -------------------------------------------------------------
  !
  subroutine matterTotT0_write_AM(i_path,i_name)
    !
    character(len=50), intent(in), optional       :: i_path
    character(len=20), intent(in), optional       :: i_name
    !
    ! local variables
    !
    character(len=common_length_3)             :: mfModel
    character(len=common_length_3)             :: pair_model
    character(len=common_length_2)             :: ffgtype
    character(len=common_length_4)             :: mm_type
    character(len=common_length_7)             :: qyc_type
    character(len=common_length_7)             :: chempot_version
    character(len=common_length_5)             :: pair_type
    character(len=common_length_3)             :: pair_bcs
    integer, dimension(matterBarT0All_Param_MM)          :: mm_param
    real (kind=pr), dimension(matterBarT0All_Param_Qyc)  :: qyc_param
    real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pair_param
    character(len=common_length_1)             :: fmuon
    character(len=common_length_1)             :: fneutrino
    character(len=common_length_1)             :: fbnuc
    character(len=common_length_1)             :: fblep
    !
    ! local variables
    !
    TYPE (matterBarT0All_coef)    :: coefbar
    TYPE (matterLepT0_coef)       :: coeflep
    TYPE (matterTotT0_den)       :: dentot
    TYPE (matterBarT0All_thermo)  :: mattall
    TYPE (matterLepT0_thermo)     :: mattlep
    TYPE (matterTotT0_thermo)    :: matttot
    !
    type (common_outfname)  :: fname
    !
    real (kind=pr) :: n_nuc, d_nuc, y_e, y_muon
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
    if (lverb) write(*,*)" - enter matterTotT0_write"
    !
    ! Read inputs
    !
    call matterTotT0_read_inputs(mfModel, pair_model, ffgtype, &
       & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, &
       & pair_param, fmuon, fneutrino, fbnuc, fblep)
    chempot_version = "thermo_" ! Not supported by read inputs
    ! set up coefficients
    !
    !call matterBarT0All_setup_coef(coefbar, mf_model, pair_model, ffgtype=ffgtype, &
    !     & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_param, &
    !     & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_param)
    call matterTotT0_setup_coef(coefbar, coeflep, mfModel, pair_model, ffg_type=ffgtype, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type,chempot_version = chempot_version, qyc_param=qyc_param, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_param)
    call matterLepT0_setup_coef(coeflep)
    !
    ! you can use the default storage folder and name
    !
    if (present(i_path)) then
       call matterTotT0_setup_fname(fmuon, fname, i_path, i_name)
    else
       call matterTotT0_setup_fname(fmuon, fname)
    endif
    !
    ! densities (nucleons)
    !
    open(70,file=adjustl(trim(fname%full)//"-den-bar.dat"),status="unknown")
    write(70,'(a1,a40,f10.3)')"#","Asymmetric quarkyonic matter"
    write(70,'(a6,20a14)')"# iden","n_B","d_nuc","ymuon","kFnuc","n_nuc","n_n","n_p","n_e",&
         & "n_muon","n_q","n_qu","n_qd"
    !
    ! thermodynamical properties (Baryons)
    !
    open(80,file=adjustl(trim(fname%full)//"-thermo-bar.dat"),status="unknown")
    write(80,'(a1,a40,f10.3)')"#","Asymmetric nucleonic matter"
    write(80,'(a6,20a14)')"# iden","n_B","d_nuc","rho_B","E/A","mu_n",&
         & "mu_np","P_B","K_B","(vs/c)^2"
    !
    ! thermodynamical properties (Electrons)
    !
    open(81,file=adjustl(trim(fname%full)//"-thermo-el.dat"),status="unknown")
    write(81,'(a1,a40,f10.3)')"#","Electron contribution to asymmetric nucleonic matter"
    write(81,'(a4,20a14)')"iden","density","delta","y_muon","n_e","mu","E/A","E/A UR",&
         & "P","P UR","K","K UR"
    !
    ! thermodynamical properties (Muons)
    !
    open(82,file=adjustl(trim(fname%full)//"-thermo-muons.dat"),status="unknown")
    write(82,'(a1,a40,f10.3)')"#","Muon contribution to asymmetric nucleonic matter"
    write(82,'(a4,20a14)')"iden","density","delta","y_muon","n_muon","mu","E/A","E/A UR",&
         & "P","P UR","K","K UR"
    !
    ! thermodynamical properties (All)
    !
    open(90,file=adjustl(trim(fname%full)//"-thermo-all.dat"),status="unknown")
    write(90,'(a1,a40,f10.3)')"#","All (Baryons+Leptons) contributions to asymmetric nucleonic matter"
    write(90,'(a4,20a14)')"iden","density","delta","y_muon","E/A","P","cs^2"
    !
    if (lverb) write(*,'(a4,13a14)')"iden","n_b","n_e", "mu_n", "mu_p",&
         & "mu_e", "e2v_b", "e2v_e", "pre_b", "pre_e"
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
       y_e = 0.1
       y_muon = 0.0
       d_nuc = 1._pr - 2._pr * ( y_e + y_muon )
       !
       ! start from previous solution:
       !
       if (fbnuc.eq."y".and.fblep.eq."y") then
          d_nuc = dentot%d_nuc
          y_e = dentot%y_e
          y_muon = dentot%y_muon
          if (iden.eq.1) then
             d_nuc  = 0.9_pr
             y_e    = 0.1_pr
             y_muon = 0.0_pr
          endif
       elseif (fbnuc.eq."n".and.fblep.eq."y") then
          y_muon = dentot%y_muon
          if (iden.eq.1) then
             y_muon = 0.0_pr
          endif
       elseif (fbnuc.eq."y".and.fblep.eq."n") then
          d_nuc = dentot%d_nuc
          if (iden.eq.1) then
             d_nuc  = 0.9_pr
          endif
       endif
       !
       ! Calculate Baryon properties
       !
       call matterTotT0_setup_matter(n_nuc, d_nuc, y_e, y_muon, fmuon, fneutrino, fbnuc, fblep, &
            & coefbar, coeflep, dentot, mattall, mattlep, matttot)
       !
       ptest = -dentot%n_b*matttot%e2a_b + dentot%n_n * matttot%mu_n + dentot%n_p * matttot%mu_p
       !
       if (lverb) write(*,'(i4,13f14.3)')iden, dentot%n_b, dentot%n_e, &
            & matttot%mu_n, matttot%mu_p, mattlep%mu_e, matttot%e2a_b, mattlep%e2v_e, &
            & matttot%pre_b, mattlep%pre_e
!       if (lverb) write(*,'(i4,13f14.4)')iden, dentot%n_b, matttot%e2v_b, &
!            & matttot%pre_b, ptest, matttot%cs2_b, matttot%esym_b, matttot%esym2_b, matttot%k_b, &
!            & matttot%mu_n, matttot%mu_p, matttot%umf_n
       !
       write(70,'(i6,20f14.3)')iden,dentot%n_b, dentot%d_nuc, dentot%y_muon, &
            & dentot%kF_nuc, dentot%n_nuc, &
            & dentot%n_n, dentot%n_p, dentot%n_e, dentot%n_muon
       !
       write(80,'(i6,20f14.3)')iden,dentot%n_b, dentot%d_nuc, &
            & mattall%rho_b, mattall%e2v_b, mattall%mu_n, mattall%mu_p, mattall%pre_b, &
            & mattall%k_b, mattall%cs2_b
       !
       write(81,'(i4,20f14.4)')iden, dentot%n_b, dentot%d_nuc, dentot%y_muon, dentot%n_e, &
            & mattlep%mu_e, mattlep%e2v_e, mattlep%pre_e
       !
       write(82,'(i4,20f14.4)')iden, dentot%n_b, dentot%d_nuc, dentot%y_muon, dentot%n_muon, &
            & mattlep%mu_muon, mattlep%e2v_muon, mattlep%pre_muon
       !
       write(90,'(i4,20f14.4)')iden, dentot%n_b, dentot%d_nuc, dentot%y_muon, &
            & matttot%e2a_b, matttot%pre_b, matttot%cs2_b
       !
       if (dentot%n_b.gt.0.2.and.(matttot%cs2_b.gt.1.0.or.matttot%cs2_b.le.0.0)) exit
       !
       if (dentot%n_b.gt.2.0) exit
       !
    enddo
    !
    close(70); close(80); close(81); close(82); close(90);
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - exit matterTotT0_write"
    !
  end subroutine matterTotT0_write_AM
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
  subroutine matterTotT0_read_inputs(mf_model, pair_model, ffgtype, &
       & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, &
       & pair_param, fmuon, fneutrino, fbnuc, fblep)
    !
    implicit none
    !
    ! ------------------------------
    ! Output variables
    ! ------------------------------
    !
    character(len=common_length_3),             intent(out)  :: mf_model
    character(len=common_length_3),             intent(out)  :: pair_model
    character(len=common_length_2),             intent(out)  :: ffgtype
    character(len=common_length_4),             intent(out)  :: mm_type
    character(len=common_length_7),             intent(out)  :: qyc_type
    character(len=common_length_5),             intent(out)  :: pair_type
    character(len=common_length_3),             intent(out)  :: pair_bcs
!    real (kind=pr), dimension(matterBarT0All_Param_FFG),  intent(out)  :: ffg_param
    integer, dimension(matterBarT0All_Param_MM),          intent(out)  :: mm_param
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(out)  :: qyc_param
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(out)  :: pair_param
    character(len=common_length_1),             intent(out)  :: fmuon
    character(len=common_length_1),             intent(out)  :: fneutrino
    character(len=common_length_1),             intent(out)  :: fbnuc
    character(len=common_length_1),             intent(out)  :: fblep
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
    character(len=common_length_1), dimension(:), allocatable :: args
    !
    ! .....................
    ! read input file
    ! .....................
    !
    character(len=common_length_1) :: set_muon, set_neutrino, set_beta_nuc, set_beta_lep
    namelist /nml_matterTotT0/set_muon, set_neutrino, set_beta_nuc, set_beta_lep
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterTotT0_read_inputs"
    !
    ! count the number of arguments passed to the code
    !
    num_args = command_argument_count()
    !
    ! check that eosT0Bar_param_max (the parameter defining the
    ! maximum number of input parameters is larger than the
    ! number of parameters passed to the code
    !
    if (num_args.gt.matterTotT0ArgMax) then
       !
       write(*,*)" code : matterTotT0Matter.f95"
       write(*,*)" issue: number of parameters given to the code"
       write(*,*)
       write(*,*)" reason:"
       write(*,*)"    The number of parameters given as argument"
       write(*,*)"    exceed the maximum number of parameters."
       write(*,*)
       write(*,*)" solution:"
       write(*,*)"    Go to matterTotT0Type.f95 and increase the"
       write(*,*)"    value of the parameter matterTotT0ArgMax"
       write(*,*)
       write(*,*)" Code stopped"
       stop
       !
    endif
    !
    if (num_args.eq.0) then
       !
       if (lverb) &
            & write(*,*)"  read args from input file: inputs/matterTotT0.in"
       !
       open(unit=10, file="inputs/matterTotT0.in", status="old")
       read( unit = 10, nml = nml_matterTotT0 )
       fmuon     = set_muon
       fneutrino = set_neutrino
       fbnuc     = set_beta_nuc
       fblep     = set_beta_lep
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
       read(args(1),'(a1)')fmuon
       read(args(2),'(a1)')fneutrino
       read(args(1),'(a1)')fbnuc
       read(args(1),'(a1)')fblep
       !
       deallocate(args)
       !
    else
       !
       write(*,*)" code: matterTotT0Io.f95"
       write(*,*)" issue: arguments"
       write(*,*)
       write(*,*)" Possible reasons:"
       write(*,*)"    - No argument : take default arguments defined in inputs/matterTotT0.in"
       write(*,*)"    - 1 argument : argument passed is wrong (more than 20 characters)"
       write(*,*)"    - more than 1 argument : the code accept 0 or 1 argument only"
       write(*,*)
       write(*,*)" Exemples:"
       write(*,*)"    - ./matterTotT0.e "
       write(*,*)"    - ./matterTotT0.e with_muon"
       write(*,*)
       write(*,*)" Code stopped"
       stop
       !
    end if
    !
    ! write on the screen the values of the input parameters
    !
    if (lverb_inp) write(*,*)"   Input parameters:"
    if (lverb_inp) write(*,*)"     muon     :",fmuon
    if (lverb_inp) write(*,*)"     neutrino :",fneutrino
    if (lverb_inp) write(*,*)"     beta nuc :",fbnuc
    if (lverb_inp) write(*,*)"     beta lep :",fblep
    if (lverb) write(*,*)"   inputs :",fmuon,fneutrino,fbnuc,fblep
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
    if (lverb) write(*,*)" - exit of matterTotT0_read_inputs"
    !
  end subroutine matterTotT0_read_inputs
  !
  !
  subroutine matterTotT0_setup_fname(i_fmuon, o_fname, i_path, i_name)
    !
    use version;
    !
    implicit none
    !
    ! output variables
    character(len=common_length_1), intent(in) :: i_fmuon
    character(len=50),              intent(in), optional    :: i_path
    character(len=20),              intent(in), optional    :: i_name
    ! output variables
    type (common_outfname),         intent(out)         :: o_fname
    !
    if (lverb) write(*,*)" - enter matterTotT0_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/matterTotT0/"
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
       if (i_fmuon.eq."y") then
          write(o_fname%name,*)"wmuons"
       elseif (i_fmuon.eq."n") then
          write(o_fname%name,*)"nmuons"
       else
          stop "in matterTotT0_setup_fname: i_fname not understood"
       endif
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
    if (lverb) write(*,*)" - exit matterTotT0_setup_fname"
    !
  end subroutine matterTotT0_setup_fname
  !
  !
end module matterTotT0Io
