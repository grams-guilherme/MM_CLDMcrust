!
! =============================================================
!
!                        MODULE MATTERTotT0Coef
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

module matterTotT0Coef
  !
  use acc; use cst;
  use commType;
  use matterBarT0AllCoef;
  use matterBarT0AllType;
  use matterLepT0Coef;
  use matterLepT0Type;
  !
  implicit none
  !
  public &
       matterTotT0_setup_coef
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
  subroutine matterTotT0_setup_coef(coefbar, coeflep, mf_model, pair_model, ffg_type, &
       & mm_type, mm_param, qyc_type, chempot_version,qyc_param, pair_type, pair_bcs, pair_param)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_3),             intent(in)            :: mf_model
    character(len=common_length_3),             intent(in)            :: pair_model
    character(len=common_length_2),             intent(in), optional  :: ffg_type
    character(len=common_length_4),             intent(in), optional  :: mm_type
    character(len=common_length_7),             intent(in), optional  :: qyc_type
    character(len=common_length_7),             intent(in), optional  :: chempot_version
    character(len=common_length_5),             intent(in), optional  :: pair_type
    character(len=common_length_3),             intent(in), optional  :: pair_bcs
    integer, dimension(matterBarT0All_Param_MM),          intent(in), optional  :: mm_param
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(in), optional  :: qyc_param
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(in), optional  :: pair_param
    !
    ! output variables
    !
    type (matterBarT0All_coef),  intent(out)  :: coefbar
    type (matterLepT0_coef),     intent(out)  :: coeflep
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterTotT0_setup_coef"
    !
    call matterBarT0All_setup_coef(coefbar, mf_model, pair_model, ffgtype=ffg_type, mm_type=mm_type, &
         & mm_param=mm_param, qyc_type=qyc_type, chempot_version=chempot_version,qyc_param=qyc_param, pair_type=pair_type, &
         & pair_bcs=pair_bcs, pair_param=pair_param)
    call matterLepT0_setup_coef(coeflep)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - exit matterTotT0_setup_coef"
    !
  end subroutine matterTotT0_setup_coef
  !
  !  
end module matterTotT0Coef
