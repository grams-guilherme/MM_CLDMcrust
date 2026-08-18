
! =============================================================
!
!                        MODULE matterBarT0AllCore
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

module matterBarT0AllCore
  !
  use acc; use cst;
  use commType;
  !
  use matterBarT0AllType;
  use matterBarT0FFGCore;
  !use matterBarT0HebMod;
  use matterBarT0MMIo;
  use matterBarT0MMCore;
  use matterBarT0QycIo;
  use matterBarT0QycCore;
  use matterBarT0PairIo;
  use matterBarT0PairFitCore;
  !
  implicit none
  !
  public &
       matterBarT0All_setup_matter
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
  ! This routine calculate the meta equation of state for given
  ! values of the densities given in denFFG
  ! Results in o_eosb0
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0All_setup_matter(n_nuc, d_nuc, i_opt_beta, &
       & i_coef, den, mattmf, mattpair, mattall)
    !
    implicit none
    !
    ! input variables
    real (kind=pr),             intent(in)  :: n_nuc
    real (kind=pr),             intent(in)  :: d_nuc
    logical,                    intent(in)  :: i_opt_beta
    TYPE (matterBarT0All_coef), intent(in)  :: i_coef
    ! output variables
    type (matterBarT0All_den),     intent(out) :: den
    type (matterBarT0All_thermo),  intent(out) :: mattmf
    type (matterBarT0All_thermo),  intent(out) :: mattpair
    type (matterBarT0All_thermo),  intent(out) :: mattall
    !
    ! local variables
    !
    type (matterBarT0All_thermo2) :: mattmf2
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    ! ======================================================
    ! Mean-field
    ! ======================================================
    !
    select case (trim(adjustl(i_coef%mfModel)))
       !
    case ("no_", "NO_")
       ! do nothing
    case ("ffg", "FFG")
       !
       !write(*,*)"  call matterBarT0FFG_compute_eos_bar(n_nuc,d_nuc,i_coef,den,mattmf)"
       call matterBarT0FFG_setup_matter(n_nuc, d_nuc, i_coef, den, mattmf)
       !
    case ("mm_", "MM_")
       !
       !write(*,*)"  call matterBarT0MM_compute_eos_bar(n_nuc,d_nuc,i_opt_beta,i_coef,den,mattmf,mattmf2)"
       call matterBarT0MM_setup_matter(n_nuc, d_nuc, i_opt_beta, i_coef, den, mattmf, mattmf2)
       !
    case ("SKY")
       !
       !
    case ("HEB")
       !
       !
    case ("qyc", "QYC")
       !
       !write(*,*)"  call matterBarT0Qyc_compute_eos_bar(n_nuc,d_nuc,i_opt_beta,i_coef,den,mattmf)"
       call matterBarT0Qyc_setup_matter(n_nuc, d_nuc, i_opt_beta, i_coef, den, mattmf)
       !
    case default
       !
       stop "matterBarT0AllCore.f95: model unkowned"
       !
    end select
    !
    ! ======================================================
    ! Pairing
    ! ======================================================
    !
    select case (trim(adjustl(i_coef%pair_model)))
       !
    case ("no_", "NO_")
       ! do nothing
    mattpair%umf_n      = 0._pr 
    mattpair%umf_p      = 0._pr
    mattpair%mu_n       = 0._pr
    mattpair%mu_p       = 0._pr
    mattpair%mu_np      = 0._pr
    mattpair%nu_n       = 0._pr
    mattpair%nu_p       = 0._pr
    mattpair%nu_np      = 0._pr
    mattpair%rho_nuc    = 0._pr
    mattpair%rho_b      = 0._pr
    mattpair%e2a_nuc    = 0._pr
    mattpair%e2a_b      = 0._pr
    mattpair%e2v_nuc    = 0._pr
    mattpair%e2v_b      = 0._pr
    mattpair%esym_nuc   = 0._pr
    mattpair%esym2_nuc  = 0._pr
    mattpair%esym_b     = 0._pr
    mattpair%esym2_b    = 0._pr
    mattpair%pre_nuc    = 0._pr
    mattpair%pre_b      = 0._pr
    mattpair%k_nuc      = 0._pr
    mattpair%k_b        = 0._pr
    mattpair%h_nuc      = 0._pr
    mattpair%h_b        = 0._pr
       !
    case ("fit", "FIT")
       !
       !write(*,*)"  call matterBarT0PairFit_compute_eos_bar(n_nuc,d_nuc,i_coef,den,mattpair)"
       call matterBarT0PairFit_setup_matter(n_nuc, d_nuc, i_coef, den, mattpair)
       !
    case ("micro", "MICRO")
       !
    end select
    !
    ! ======================================================
    ! Add mean-field + pairing
    ! ======================================================
    !
    call matterBarT0All_setup_matter_all(mattmf, mattpair, mattall)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0All_setup_matter
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  subroutine matterBarT0All_setup_matter_all(mattmf, mattpair, mattAll)
    !
    implicit none
    !
    ! input variables
    type (matterBarT0All_thermo), intent(in)  :: mattmf
    type (matterBarT0All_thermo), intent(in)  :: mattpair
    ! output variables
    type (matterBarT0All_thermo),  intent(out) :: mattAll
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    mattAll%ms_n       = mattmf%ms_n
    mattAll%ms_p       = mattmf%ms_p
    mattAll%umf_n      = mattmf%umf_n + mattpair%umf_n
    mattAll%umf_p      = mattmf%umf_p + mattpair%umf_p
    mattAll%mu_n       = mattmf%mu_n + mattpair%mu_n
    mattAll%mu_p       = mattmf%mu_p + mattpair%mu_p
    mattAll%mu_np      = mattmf%mu_np + mattpair%mu_np
    mattAll%mu_u       = mattmf%mu_u
    mattAll%mu_d       = mattmf%mu_d
    mattAll%mu_s       = mattmf%mu_s
    mattAll%nu_n       = mattmf%nu_n + mattpair%nu_n
    mattAll%nu_p       = mattmf%nu_p + mattpair%nu_p
    mattAll%nu_np      = mattmf%nu_np + mattpair%nu_np
    mattAll%mut_np     = mattmf%mut_np 
    mattAll%mu_pot_np  = mattmf%mu_pot_np 
    mattAll%nu_u       = mattmf%nu_u
    mattAll%nu_d       = mattmf%nu_d
    mattAll%nu_s       = mattmf%nu_s
    mattAll%gap_n      = mattpair%gap_n
    mattAll%gap_p      = mattpair%gap_p
    mattAll%gap_lowd_n = mattpair%gap_lowd_n
    mattAll%gap_lowd_p = mattpair%gap_lowd_p
    mattAll%rho_nuc    = mattmf%rho_nuc + mattpair%rho_nuc
    mattAll%rho_b      = mattmf%rho_b + mattpair%rho_b
    mattAll%rho_q      = mattmf%rho_q
    mattAll%e2a_nuc    = mattmf%e2a_nuc + mattpair%e2a_nuc
    mattAll%e2a_b      = mattmf%e2a_b + mattpair%e2a_b
    mattAll%e2a_q      = mattmf%e2a_q
    mattAll%e2v_nuc    = mattmf%e2v_nuc + mattpair%e2v_nuc
    mattAll%e2v_b      = mattmf%e2v_b + mattpair%e2v_b
    mattAll%e2v_q      = mattmf%e2v_q
    mattAll%esym_nuc   = mattmf%esym_nuc + mattpair%esym2_nuc
    mattAll%esym2_nuc  = mattmf%esym2_nuc + mattpair%esym2_nuc
    mattAll%esym_b     = mattmf%esym_b + mattpair%esym_b
    mattAll%esym2_b    = mattmf%esym2_b + mattpair%esym2_b
    mattAll%esym_q     = mattmf%esym_q
    mattAll%esym2_q    = mattmf%esym2_q
    mattAll%pre_nuc    = mattmf%pre_nuc + mattpair%pre_nuc
    mattAll%pre_b      = mattmf%pre_b + mattpair%pre_b
    mattAll%pre_q      = mattmf%pre_q
    mattAll%k_nuc      = mattmf%k_nuc + mattpair%k_nuc
    mattAll%k_b        = mattmf%k_b + mattpair%k_b
    mattAll%h_nuc      = mattmf%h_nuc + mattpair%h_nuc
    mattAll%k_q        = mattmf%k_q
    mattAll%h_b        = mattmf%h_b + mattpair%h_b
    mattAll%h_q        = mattmf%h_q
    mattAll%cs2_nuc    = mattAll%k_nuc / ( 9.0_pr * mattAll%h_nuc )
    mattAll%cs2_b      = mattAll%k_b   / ( 9.0_pr * mattAll%h_b )
    mattAll%cs2_q      = mattAll%k_q   / ( 9.0_pr * mattAll%h_q )
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0All_setup_matter_all
  !
  !
end module matterBarT0AllCore
