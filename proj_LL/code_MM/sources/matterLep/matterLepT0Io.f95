! =============================================================
!
!                        MODULE MatterLepT0Io
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!  Compute the Lepton equation of state.
!
!
! --------------------Public subroutines-----------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 27-03-2021
! Latest revision - 27-03-2021
! -------------------------------------------------------------
!
module matterLepT0Io
  !
  use acc; use cst; use commType;
  use matterLepT0Core;
  use matterLepT0Coef;
  use matterLepT0Type;
  !
  implicit none
  !
  public &
       matterLepT0_write_AM_py, &
       matterLepT0_write_AM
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
  ! This routine calculate the Lep EoS for densities given
  ! in aDen.
  ! -------------------------------------------------------------
  !
  subroutine matterLepT0_write_AM_py( fmuon, fneutrino, nDen, aDen, aOut )
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_1),    intent(in)  :: fmuon
    character(len=common_length_1),    intent(in)  :: fneutrino
    integer,                           intent(in)  :: nDen
    real (kind=pr), dimension(nDen,4), intent(in)  :: aDen
    !
    ! output variables
    !
    real (kind=pr), dimension(nDen,36), intent(out) :: aOut
    !
    ! local variables
    !
    type (matterLepT0_coef)      :: coeflep
    TYPE (matterLepT0_den)       :: denLep
    TYPE (matterLepT0_thermo)    :: mattlep
    !
    real (kind=pr) :: n_e, n_muon
    real (kind=pr) :: n_nue, n_numuon
    integer        :: iden
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterLepT0_write_AM_py"
    !
    if (fmuon.ne."y".and.fmuon.ne."n") stop "fmuon"
    if (fneutrino.ne."y".and.fneutrino.ne."n") stop "fneutrino"
    !
    ! set up coefficients
    !
    call matterLepT0_setup_coef(coeflep)
    !
    if (lverb) write(*,*)"nDen:",nDen
    !
    if (lverb) write(*,*)"   Asymmetric matter"
    ! The header for the output here :
    if (lverb) write(*,'(a4,30a12)')"iden","n_e","n_muon","n_nue","n_numuon",&
         & "rho_e","rho_muon","rho_nue","rho_numuon", &
         & "P_e","P_muon","P_nue","P_numuon",&
         & "mu_e","mu_muon","mu_nue","mu_numuon",&
         & "h_lep", "k_lep", "cs^2_lep"
    !
    aOut(:,:) = 0.0_pr
    !
    do iden = 1, nDen
       !
       ! set the densities from the input array aDen
       !
       n_e      = aDen(iden,1)
       n_muon   = aDen(iden,2)
       n_nue    = aDen(iden,3)
       n_numuon = aDen(iden,4)
       !
       call matterLepT0_setup_matter(fmuon, fneutrino, n_e, n_muon, n_nue, &
            & n_numuon, coeflep, denLep, mattlep)
       !write(6,'(i4,16f14.4,a3)')iden, denFFG%n_nuc, denFFG%d_nuc, denFFG%kF_nuc, denFFG%n_n, denFFG%n_p, &
       !     & eosb0%rho_nuc, eosb0%e2a_nuc, eosb0%esym_nuc, eosb0%esym2_nuc, eosb0%mu_n, eosb0%mu_p, &
       !     & eosb0%pre_nuc, eosb0%K_nuc, eosb0%umf_n, eosb0%umf_p, eosb0%cs2_nuc, ' \n'
       if (lverb) write(*,'(i4,20f12.4)')iden, denLep%n_e, denLep%n_muon, &
            & denLep%n_nue, denLep%n_numuon, &
            & mattlep%rho_e, mattlep%rho_muon, mattlep%rho_nue, mattlep%rho_numuon, &
            & mattlep%pre_e, mattlep%pre_muon, mattlep%pre_nue, mattlep%pre_numuon, &
            & mattlep%mu_e, mattlep%mu_muon, mattlep%mu_nue, mattlep%mu_numuon, &
            & mattlep%h_lep, mattlep%k_lep, mattlep%cs2_lep
       !
       aOut(iden,1) = denLep%n_lep
       aOut(iden,2) = denLep%n_e
       aOut(iden,3) = denLep%n_muon
       aOut(iden,4) = denLep%n_nue
       aOut(iden,5) = denLep%n_numuon
       aOut(iden,6) = denLep%kF_e
       aOut(iden,7) = denLep%kF_muon
       aOut(iden,8) = denLep%kF_nue
       aOut(iden,9) = denLep%kF_numuon
       !
       aOut(iden,10) = mattlep%rho_lep
       aOut(iden,11) = mattlep%rho_e
       aOut(iden,12) = mattlep%rho_muon
       aOut(iden,13) = mattlep%rho_nue
       aOut(iden,14) = mattlep%rho_numuon
       aOut(iden,15) = mattlep%e2v_lep
       aOut(iden,16) = mattlep%e2v_e
       aOut(iden,17) = mattlep%e2v_muon
       aOut(iden,18) = mattlep%e2v_nue
       aOut(iden,19) = mattlep%e2v_numuon
       aOut(iden,20) = mattlep%e2n_lep
       aOut(iden,21) = mattlep%e2n_e
       aOut(iden,22) = mattlep%e2n_muon
       aOut(iden,23) = mattlep%e2n_nue
       aOut(iden,24) = mattlep%e2n_numuon
       aOut(iden,25) = mattlep%pre_lep
       aOut(iden,26) = mattlep%pre_e
       aOut(iden,27) = mattlep%pre_muon
       aOut(iden,28) = mattlep%pre_nue
       aOut(iden,29) = mattlep%pre_numuon
       aOut(iden,30) = mattlep%mu_e
       aOut(iden,31) = mattlep%mu_muon
       aOut(iden,32) = mattlep%mu_nue
       aOut(iden,33) = mattlep%mu_numuon
       aOut(iden,34) = mattlep%h_lep
       aOut(iden,35) = mattlep%k_lep
       aOut(iden,36) = mattlep%cs2_lep
       !
       !if (mattlep%cs2_lep.gt.1.0.or.mattlep%cs2_lep.lt.0.0) exit
       !
       !if (denLep%n_lep.gt.2.0) exit
       !
    enddo
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterLepT0_write_AM_py
  !
  ! -------------------------------------------------------------
  ! This routine calculate the FFG EoS by looping over the
  ! density.
  ! -------------------------------------------------------------
  !
  subroutine matterLepT0_write_AM(i_fmuon, i_fneutrino, i_path, i_name)
    !
    implicit none
    !
    character(len=common_length_1), intent(in)    :: i_fmuon
    character(len=common_length_1), intent(in)    :: i_fneutrino
    character(len=50), intent(in), optional       :: i_path
    character(len=20), intent(in), optional       :: i_name
    !
    ! local variables
    !
    type (matterLepT0_coef)      :: coeflep
    type (matterLepT0_outfname)  :: fname
    TYPE (matterLepT0_den)       :: denLep
    TYPE (matterLepT0_thermo)    :: mattlep
    !
    real (kind=pr) :: n_step
    real (kind=pr) :: n_e, n_muon
    real (kind=pr) :: n_nue, n_numuon
    !
    integer        :: iden
    !
    character (len=50) :: cbase
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterLepT0_write_AM"
    !
    ! set up coefficients
    !
    call matterLepT0_setup_coef(coeflep)
    !
    ! you can use the default storage folder and name
    !
    if (present(i_path)) then
       call matterLepT0_setup_fname(fname,i_path,i_name)
    else
       call matterLepT0_setup_fname(fname)
    endif
    !
    ! set-up the asymmetry parameter
    !
    write(cbase,*)trim(adjustl(fname%full))
    if (lverb) write(*,*)" - cbase:",trim(cbase),"."
    !
    if (lverb) write(*,*)"   Lepton matter with electrons and muons"
    !
    ! densities
    !
    open(70,file=adjustl(trim(cbase)//"-den.dat"),status="unknown")
    write(70,'(a1,a40,f10.3)')"#","Lepton matter with electrons and muons"
    write(70,'(a6,20a14)')"# iden","n_e","n_muon","n_nue","n_numuon",&
         & "kF_e","kF_muon","kF_nue","kF_numuon"
    !
    ! thermodynamical properties (Leptons)
    !
    open(80,file=adjustl(trim(cbase)//"-thermo.dat"),status="unknown")
    write(80,'(a1,a40,f10.3)')"#","Lepton matter with electrons and muons"
    write(80,'(a6,20a14)')"# iden","n_e","n_muon","n_nue","n_numuon",&
         & "rho_e","rho_muon","rho_nue","rho_numuon", &
         & "P_e","P_muon","P_nue","P_numuon",&
         & "mu_e","mu_muon","mu_nue","mu_numuon",&
         & "cs^2_e","cs^2_muon","cs^2_nue","cs^2_numuon"
    !
    if (lverb) write(*,'(a4,30a14)')"iden","n_e","n_muon","n_nue","n_numuon",&
         & "rho_e","rho_muon","rho_nue","rho_numuon", &
         & "P_e","P_muon","P_nue","P_numuon",&
         & "mu_e","mu_muon","mu_nue","mu_numuon",&
         & "h_lep", "k_lep", "cs^2_lep"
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
       n_e = iden * n_step
       n_muon = 0.1 * n_e
       n_nue = 0.0_pr
       n_numuon = 0.0_pr
       !
       call matterLepT0_setup_matter(i_fmuon, i_fneutrino, n_e, n_muon, n_nue, &
            & n_numuon, coeflep, denLep, mattlep)
       !
       if (lverb) write(*,'(i4,20f14.4)')iden, denLep%n_e, denLep%n_muon, &
            & denLep%n_nue, denLep%n_numuon, &
            & mattlep%rho_e, mattlep%rho_muon, mattlep%rho_nue, mattlep%rho_numuon, &
            & mattlep%pre_e, mattlep%pre_muon, mattlep%pre_nue, mattlep%pre_numuon, &
            & mattlep%mu_e, mattlep%mu_muon, mattlep%mu_nue, mattlep%mu_numuon, &
            & mattlep%h_lep, mattlep%k_lep, mattlep%cs2_lep
       !
       write(70,'(i6,20f14.3)')iden, denLep%n_e, denLep%n_muon, denLep%n_nue, denLep%n_numuon, &
            & denLep%kF_e, denLep%kF_muon,  denLep%kF_nue, denLep%kF_numuon
       write(80,'(i6,20f14.3)')iden, denLep%n_e, denLep%n_muon,  denLep%n_nue, denLep%n_numuon, &
            & mattlep%rho_e, mattlep%rho_muon, mattlep%rho_nue, mattlep%rho_numuon, &
            & mattlep%pre_e, mattlep%pre_muon, mattlep%pre_nue, mattlep%pre_numuon, &
            & mattlep%mu_e, mattlep%mu_muon, mattlep%mu_nue, mattlep%mu_numuon, &
            & mattlep%h_lep, mattlep%k_lep, mattlep%cs2_lep
       !
       if (mattlep%cs2_lep.gt.1.0.or.mattlep%cs2_lep.lt.0.0) exit
       !
       if (denLep%n_lep.gt.2.0) exit
       !
    enddo
    !
    close(70); close(80);
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterLepT0_write_AM
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  ! -------------------------------------------------------------
  ! This routine setup the output file name
  ! -------------------------------------------------------------
  !
  subroutine matterLepT0_setup_fname(o_fname,i_path,i_name)
    !
    use version;
    !
    implicit none
    !
    ! output variables
    character(len=50), intent(in), optional :: i_path
    character(len=20), intent(in), optional :: i_name
    type (matterLepT0_outfname),  intent(out)  :: o_fname
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterLepT0_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/matterLepT0/"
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
       write(o_fname%name,*)"lep"
    endif
    !
    if (lverb) write(*,*)"   fname_name: ",trim(o_fname%name),"."
    !
    write(o_fname%full,*)trim(adjustl(o_fname%path))//trim(adjustl(o_fname%name))
!    write(o_fname%full,'(a28,a7)')o_fname%path,o_fname%name
    !
    if (lverb) write(*,*)"   fname_full:",trim(o_fname%full),"."
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterLepT0_setup_fname
  !
  !
end module matterLepT0Io
