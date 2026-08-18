
! =============================================================
!
!                        MODULE matterLepT0Den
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

module matterLepT0Den
  !
  use acc; use cst; use commType
  !
  use matterLepT0Type;
  !
  implicit none
  !
  public &
       matterLepT0_setup_density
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
  !
  ! -------------------------------------------------------------
  ! This routine calculate the FFG density object variable o_denFFG
  ! for of the densities given as input : i_den, i_dn.
  ! Results in o_denFFG
  ! -------------------------------------------------------------
  !
  !
  ! -------------------------------------------------------------
  ! lepton densities: charged leptons and neutrinos
  ! -------------------------------------------------------------
  !
  subroutine matterLepT0_setup_density(fmuon, fneutrino, n_e, n_muon, n_nue, n_numuon, o_den)
    !
    implicit none
    !
    ! input variables
    character(len=common_length_1), intent(in)  :: fmuon
    character(len=common_length_1), intent(in)  :: fneutrino
    real (kind=pr),         intent(in)  :: n_e, n_muon, n_nue, n_numuon
    ! output variables
    type (matterLepT0_den), intent(out)  :: o_den
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    select case (trim(fmuon))
    case ("n")
       o_den%n_muon    = 0.0_pr
    case ("y")
       o_den%n_muon    = n_muon
    case default
       write(*,*)'In matterLepT0_setup_density, "fmuon" not well defined'
       stop
    end select
    !
    select case (trim(fneutrino))
    case ("n")
       o_den%n_le     = n_e
       o_den%n_lmuon  = n_muon
       o_den%n_nue     = 0.0_pr
       o_den%n_numuon  = 0.0_pr
    case ("y")
       o_den%n_le     = n_e + n_nue
       o_den%n_lmuon  = n_muon + n_numuon
       o_den%n_nue    = n_nue
       o_den%n_numuon = n_numuon
    case default
       write(*,*)'In matterLepT0_setup_density, "fneutrino" not well defined'
       stop
    end select
    !
    o_den%n_e       = n_e
  !  o_den%n_muon    = n_muon
!    o_den%n_nue     = n_nue
!    o_den%n_numuon  = n_numuon
    o_den%n_lep     = n_e + n_muon + o_den%n_nue + o_den%n_numuon
    o_den%n_q       = o_den%n_lep 
    if (o_den%n_lep.gt.0._pr) then
	    o_den%x_e       = n_e / o_den%n_lep
	    o_den%x_muon    = o_den%n_muon / o_den%n_lep
	    o_den%x_nue     = o_den%n_nue / o_den%n_lep
	    o_den%x_numuon  = o_den%n_numuon / o_den%n_lep
    else
	    o_den%x_e       = 0.0_pr
	    o_den%x_muon    = 0.0_pr
	    o_den%x_nue     = 0.0_pr
	    o_den%x_numuon  = 0.0_pr
    endif
    o_den%kf_e       = ( 3.0_pr * CST_pi2 * o_den%n_e )**CST_p13
    o_den%kf_muon    = ( 3.0_pr * CST_pi2 * o_den%n_muon )**CST_p13
    o_den%kf_nue     = ( 3.0_pr * CST_pi2 * o_den%n_nue )**CST_p13
    o_den%kf_numuon  = ( 3.0_pr * CST_pi2 * o_den%n_numuon )**CST_p13
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterLepT0_setup_density
  !
  !
end module matterLepT0Den
