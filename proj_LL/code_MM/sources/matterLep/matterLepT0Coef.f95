!
! =============================================================
!
!                        MODULE MATTERLEPT0Coef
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

module matterLepT0Coef

  use acc; use cst;
  use matterLepT0Type;

  implicit none
 
  public &
       matterLepT0_setup_coef

  private

contains
  !
  ! *************************************************************
  ! *************************************************************
  !                     PUBLIC SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  subroutine matterLepT0_setup_coef(coeflep)
    !
    implicit none
    !
    ! output variables
    !
    type (matterLepT0_coef),      intent(out) :: coeflep
    !
    ! local variables
    !
    real (kind=pr)                        :: masseps = 1.d-10
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    ! Electrons
    !
!    coeflep%e_type = "ur"
    coeflep%e_type = "rl"
    coeflep%e_param = (/ CST_mec2, 2.0_pr /)
    !
    ! muons
    !
!    coeflep%muon_type = "ur"
    coeflep%muon_type = "rl"
    coeflep%muon_param = (/ CST_mmuonc2, 2.0_pr /)
    !
    ! neutrino electrons
    !
    coeflep%nue_type = "rl"
    coeflep%nue_param = (/ masseps, 1.0_pr /)
    !
    ! neutrino muons
    !
    coeflep%numuon_type = "rl"
    coeflep%numuon_param = (/ masseps, 1.0_pr /)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterLepT0_setup_coef
  !
  !  
end module matterLepT0Coef
