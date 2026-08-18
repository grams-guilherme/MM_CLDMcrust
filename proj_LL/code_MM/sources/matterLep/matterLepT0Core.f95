!
! =============================================================
!
!                        MODULE MATTERLEPT0Core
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

module matterLepT0Core

  use acc; use cst; use commType;
  use matterLepT0Type;
  use matterLepT0Coef;
  use matterLepT0Den;
  use matterFFGT0Core;
!  use matterFFGT0Type;

  implicit none
 
  public &
       matterLepT0_setup_density, &
       matterLepT0_setup_matter

  private

contains
  !
  ! *************************************************************
  ! *************************************************************
  !                     PUBLIC SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  subroutine matterLepT0_setup_matter(i_fmuon, i_fneutrino, i_n_e, i_n_muon, i_n_nue, i_n_numuon, &
       & i_coef, o_den, o_mattlep)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_1),   intent(in)  :: i_fmuon
    character(len=common_length_1),   intent(in)  :: i_fneutrino
    real (kind=pr),                   intent(in)  :: i_n_e, i_n_muon
    real (kind=pr),                   intent(in)  :: i_n_nue, i_n_numuon
    type (matterLepT0_coef),          intent(in)  :: i_coef
    !
    ! output variables
    !
    type (matterLepT0_den),      intent(out) :: o_den
    type (matterLepT0_thermo),   intent(out) :: o_mattlep
    !
    ! local variables
    !
    character(len=common_length_max) :: type
    real (kind=pr), dimension(2)          :: param
    type (matterFFGT0_coef)               :: coef
    type (matterFFGT0_den)                :: den
    type (matterFFGT0_thermo)             :: mattel, mattmuon
    type (matterFFGT0_thermo)             :: mattnuel, mattnumuon
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    call matterLepT0_setup_density(i_fmuon, i_fneutrino, i_n_e, i_n_muon, i_n_nue, i_n_numuon, o_den)
    !
    ! Electrons
    !
!    if (o_den%n_e.gt.0.0_pr) then
       call matterFFGT0_setup_coef(i_coef%e_type, i_coef%e_param, coef)
       call matterFFGT0_setup_matter(o_den%n_e, coef, den, mattel)
       !call matterFFGT0_setup_matter(o_den%n_e, coef,  mattel)
 !   endif
    !
    ! muons
    !
  !  if (o_den%n_muon.gt.0.0_pr) then
       call matterFFGT0_setup_coef(i_coef%muon_type, i_coef%muon_param, coef)
       call matterFFGT0_setup_matter(o_den%n_muon, coef,  den,  mattmuon)
   ! endif
    !
    ! neutrino electrons
    !
    !if (o_den%n_nue.gt.0.0_pr) then
       call matterFFGT0_setup_coef(i_coef%nue_type, i_coef%nue_param, coef)
       call matterFFGT0_setup_matter(o_den%n_nue, coef, den,   mattnuel)
    !endif
    !
    ! neutrino muons
    !
    !if (o_den%n_numuon.gt.0.0_pr) then
       call matterFFGT0_setup_coef(i_coef%numuon_type, i_coef%numuon_param, coef)
       call matterFFGT0_setup_matter(o_den%n_numuon, coef, den,  mattnumuon)
    !endif
    !
!    write(*,*)'lept Matter:',o_den%n_e,o_den%n_nue,mattmuon%rho,mattnuel%pre

    !write(*,*)'matterLepT0_setup_matter:',o_den%n_e,o_den%x_e, mattel%e2n
    ! sum neutron and proton contributions
    !
    o_mattlep%e2n_e      = o_den%x_e * mattel%e2n
    o_mattlep%e2n_muon   = o_den%x_muon * mattmuon%e2n
    o_mattlep%e2n_nue    = o_den%x_nue * mattnuel%e2n
    o_mattlep%e2n_numuon = o_den%x_numuon * mattnumuon%e2n
    o_mattlep%e2n_lep    = o_mattlep%e2n_e + o_mattlep%e2n_muon + &
         & o_mattlep%e2n_nue + o_mattlep%e2n_numuon
    o_mattlep%e2v_e      = mattel%e2v
    o_mattlep%e2v_muon   = mattmuon%e2v
    o_mattlep%e2v_nue    = mattnuel%e2v
    o_mattlep%e2v_numuon = mattnumuon%e2v
    o_mattlep%e2v_lep    = o_mattlep%e2v_e + o_mattlep%e2v_muon + &
         & o_mattlep%e2v_nue + o_mattlep%e2v_numuon
    o_mattlep%rho_e      = mattel%rho
    o_mattlep%rho_muon   = mattmuon%rho
    o_mattlep%rho_nue    = mattnuel%rho
    o_mattlep%rho_numuon = mattnumuon%rho
    o_mattlep%rho_lep    = o_mattlep%rho_e + o_mattlep%rho_muon + &
         & o_mattlep%rho_nue + o_mattlep%rho_numuon

    o_mattlep%pre_e      = mattel%pre
    o_mattlep%pre_muon   = mattmuon%pre
    o_mattlep%pre_nue    = mattnuel%pre
    o_mattlep%pre_numuon = mattnumuon%pre
    o_mattlep%pre_lep    = o_mattlep%pre_e + o_mattlep%pre_muon + &
         & o_mattlep%pre_nue + o_mattlep%pre_numuon
         
    o_mattlep%mu_e      = mattel%mu
    o_mattlep%mu_muon   = mattmuon%mu
    o_mattlep%mu_nue    = mattnuel%mu
    o_mattlep%mu_numuon = mattnumuon%mu
    o_mattlep%nu_e      = mattel%nu
    o_mattlep%nu_muon   = mattmuon%nu
    o_mattlep%nu_nue    = mattnuel%nu
    o_mattlep%nu_numuon = mattnumuon%nu
    o_mattlep%h_lep     = o_den%x_e * mattel%h + o_den%x_muon * mattmuon%h + &
         & o_den%x_nue * mattnuel%h + o_den%x_numuon * mattnumuon%h
    o_mattlep%k_lep     = o_den%x_e * mattel%k + o_den%x_muon * mattmuon%k + & ! Incompressibility at constant particle fractions
         & o_den%x_nue * mattnuel%k + o_den%x_numuon * mattnumuon%k
    o_mattlep%cs2_lep   = o_mattlep%k_lep / ( 9.0_pr * o_mattlep%h_lep )  ! Sound speed at constant particle fractions
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterLepT0_setup_matter
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  !  
end module matterLepT0Core
