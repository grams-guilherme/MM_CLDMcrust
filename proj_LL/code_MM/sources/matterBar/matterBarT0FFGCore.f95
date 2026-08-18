!
! =============================================================
!
!                        MODULE matterBarT0Core
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!  Compute the free Fermi gas (FFG) equation of state.
!
!
! --------------------Public subroutines-----------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 14-02-2021
! Latest revision - 14-02-2021
! -------------------------------------------------------------
!
module matterBarT0FFGCore
  !
  use acc; use cst;
  use commType;
  use matterBarT0AllType;
  use matterBarT0AllDen;
  use matterFFGT0Type;
  !
  implicit none
  !
  public &
       matterBarT0FFG_setup_matter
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
  ! This routine calculate the FFG equation of state for given
  ! values of the densities given as input : i_den, i_dn.
  ! Results in o_denFFG, o_eosb0
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0FFG_setup_matter(i_n_nuc, i_d_nuc, i_coef, o_den, o_mattffg)
    !
    use matterFFGT0Core; 
    !
    implicit none
    !
    ! input variables
    real (kind=pr),             intent(in)    :: i_n_nuc
    real (kind=pr),             intent(in)    :: i_d_nuc
    type (matterBarT0All_coef), intent(in)    :: i_coef
    ! output variables
    type (matterBarT0All_den),    intent(out) :: o_den
    type (matterBarT0All_thermo), intent(out) :: o_mattffg
    ! local variables
    type (matterFFGT0_coef)                   :: ffg_coef
    real (kind=pr)                            :: nsat
    !
    TYPE (matterFFGT0_den)                    :: den_n, den_p
    TYPE (matterFFGT0_thermo)                 :: mattffgn, mattffgp
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    !if (matterBarT0All_lverb) write(*,*)" - enter matterBarT0FFG_compute_bar"
    !
    nsat = CST_nsat
    call matterBarT0All_setup_density(i_n_nuc, i_d_nuc, nsat, o_den)
    !
    ffg_coef%ffgtype = adjustl(trim(i_coef%ffgtype))
    ffg_coef%mc2 = i_coef%ffg_mc2
    ffg_coef%deg = i_coef%ffg_deg
    !
    call matterFFGT0_setup_matter(o_den%n_n, ffg_coef, den_n, mattffgn)
    call matterFFGT0_setup_matter(o_den%n_p, ffg_coef, den_p, mattffgp)
    ! sum neutron and proton contributions
    o_mattffg%ms_n       = 1.0_pr
    o_mattffg%ms_p       = 1.0_pr
    o_mattffg%umf_n      = 0.0_pr
    o_mattffg%umf_p      = 0.0_pr
    o_mattffg%mu_n       = mattffgn%mu
    o_mattffg%mu_p       = mattffgp%mu
    o_mattffg%mu_np      = mattffgn%mu - mattffgp%mu
    o_mattffg%mu_u       = 0._pr
    o_mattffg%mu_d       = 0._pr
    o_mattffg%mu_s       = 0._pr
    o_mattffg%nu_n       = mattffgn%nu
    o_mattffg%nu_p       = mattffgp%nu
    o_mattffg%nu_np      = mattffgn%nu - mattffgp%nu
    o_mattffg%nu_u       = 0._pr
    o_mattffg%nu_d       = 0._pr
    o_mattffg%nu_s       = 0._pr
    o_mattffg%EF_n       = mattffgn%EF
    o_mattffg%EF_p       = mattffgp%EF
    o_mattffg%gap_n      = 0.0_pr
    o_mattffg%gap_p      = 0.0_pr
    o_mattffg%gap_lowd_n = 0.0_pr
    o_mattffg%gap_lowd_p = 0.0_pr
    o_mattffg%rho_nuc    = mattffgn%rho + mattffgp%rho
    o_mattffg%rho_b      = o_mattffg%rho_nuc
    o_mattffg%rho_q      = 0._pr
    o_mattffg%e2a_nuc    = 0.5*(1+i_d_nuc)*mattffgn%e2n + 0.5*(1-i_d_nuc)*mattffgp%e2n
    o_mattffg%e2a_b      = o_mattffg%e2a_nuc
    o_mattffg%e2a_q      = 0._pr
    o_mattffg%e2v_nuc    = mattffgn%e2v + mattffgp%e2v
    o_mattffg%e2v_b      = o_mattffg%e2v_nuc
    o_mattffg%e2v_q      = 0._pr
    o_mattffg%esym_nuc   = CST_hbc**2/(2*CST_mnuc2)*o_den%tau_SM / i_n_nuc * ( 2**CST_p23 - 1.0_pr )
    o_mattffg%esym2_nuc  = CST_hbc**2/(2*CST_mnuc2)*o_den%tau_SM / i_n_nuc * 5.0_pr / 9.0_pr
    o_mattffg%esym_b     = o_mattffg%esym_nuc
    o_mattffg%esym2_b    = o_mattffg%esym2_nuc
    o_mattffg%esym_q     = 0._pr
    o_mattffg%esym2_q    = 0._pr
    o_mattffg%pre_nuc    = 0.5*(1+i_d_nuc)*mattffgn%pre + 0.5*(1-i_d_nuc)*mattffgp%pre
    o_mattffg%pre_b      = o_mattffg%pre_nuc
    o_mattffg%pre_q      = 0._pr
    o_mattffg%h_nuc      = 0.5*(1+i_d_nuc)*mattffgn%h   + 0.5*(1-i_d_nuc)*mattffgp%h
    o_mattffg%h_b        = o_mattffg%h_nuc
    o_mattffg%h_q        = 0._pr
    o_mattffg%k_nuc      = 0.5*(1+i_d_nuc)*mattffgn%k   + 0.5*(1-i_d_nuc)*mattffgp%k
    o_mattffg%k_b        = o_mattffg%k_nuc
    o_mattffg%k_q        = 0._pr
    o_mattffg%cs2_nuc    = o_mattffg%k_nuc / ( 9.0_pr * o_mattffg%h_nuc )
    o_mattffg%cs2_b      = o_mattffg%cs2_nuc
    o_mattffg%cs2_q      = 0._pr
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0FFG_setup_matter
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  ! -------------------------------------------------------------
  ! This routine calculate the non-elativistic FFG EoS
  ! for the densities given as input in i_den.
  ! Results in o_mattffg
  ! -------------------------------------------------------------
  !
  ! For Fermi gas Energy
  subroutine matterBarT0FFG_setup_matter_NR(i_den,o_mattffg)
    !
    implicit none
    !
    ! input variables
    type (matterBarT0All_den),  intent(in)  :: i_den
    ! output variables
    type (matterBarT0All_thermo),  intent(out) :: o_mattffg
    !
    ! local variables
    !
    real (kind=pr)                   :: ffg, d1_ffg, d2_ffg
    real (kind=pr)                   :: ffg_sym
    ! 1+3x
    real (kind=pr) :: up3x, up3xp23
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    ! *******************
    ! Baryons at T = 0
    ! *******************
    ffg   = ( 1.0 + i_den%d_nuc )**CST_p53 + ( 1.0 - i_den%d_nuc )**CST_p53
    d1_ffg  = 5.0/3.0 * ( ( 1.0 + i_den%d_nuc )**CST_p23 - ( 1.0 - i_den%d_nuc )**CST_p23 )
    d2_ffg  = 10.0/9.0 * ( ( 1.0 + i_den%d_nuc )**CST_m13 + (1.0 - i_den%d_nuc )**CST_m13 )
    ffg_sym = 20/9._pr
    !
    ! -------------------
    ! 1+3x, (1+3x)^2/3
    ! -------------------
    !
    up3x = ( 1.0_pr + 3 * i_den%xx )
    up3xp23 = ( 1.0_pr + 3 * i_den%xx )**CST_p23
    !
    ! -------------------
    ! energy per particle
    ! -------------------
    !
    ! kinetic energy : Fermi Gas
    o_mattffg%e2a_nuc = 0.5_pr * CST_TFFG * up3xp23 * ffg
    o_mattffg%e2v_nuc = o_mattffg%e2a_nuc * i_den%n_nuc
    o_mattffg%rho_nuc = i_den%n_p * CST_mpc2 + i_den%n_n * CST_mnc2 + o_mattffg%e2v_nuc
    !
    ! -------------------
    ! symmetry energy per particle
    ! -------------------
    !
    o_mattffg%esym_nuc = CST_TFFG * up3xp23 * ( 2**CST_p23 - 1.0_pr )
    !
    ! -------------------
    ! symmetry energy S_2 per particle
    ! -------------------
    !
    ! FG contribution
    o_mattffg%esym2_nuc = 5.0_pr/9.0_pr * CST_TFFG * up3xp23 
    !
    ! -------------------
    ! Chemical potentials
    ! -------------------
    ! mu_np
    o_mattffg%mu_np = CST_TFFG * up3xp23 * d1_ffg
    !
    ! mu_n and mu_p
    !
    o_mattffg%mu_n = CST_TFFG / 6.0_pr * up3xp23 * ( 5 * ffg ) + i_den%n_p / i_den%n_nuc * o_mattffg%mu_np
    o_mattffg%mu_p = CST_TFFG / 6.0_pr * up3xp23 * ( 5 * ffg ) - i_den%n_n / i_den%n_nuc * o_mattffg%mu_np
    !
    ! -------------------
    ! Mean-Field
    ! -------------------
    !
    o_mattffg%umf_n   = 0.5_pr * CST_htm * i_den%kf_n**2
    o_mattffg%umf_p   = 0.5_pr * CST_htm * i_den%kf_p**2
    o_mattffg%umf_nuc = 0.5_pr * CST_htm * i_den%kf_nuc**2
    !
    ! -------------------
    ! Effective mass
    ! -------------------
    !
    o_mattffg%ms_n = 1._pr
    o_mattffg%ms_p = 1._pr
    !
    ! -------------------
    ! Pressure
    ! -------------------
    !
    o_mattffg%pre_nuc = CST_nsat * CST_TFFG / 3.0_pr * up3x * up3xp23 * ffg 
    !
    ! -------------------
    ! Incompressibility
    ! -------------------
    !
    o_mattffg%k_nuc = - CST_TFFG * up3xp23 * ffg + 18 * o_mattffg%pre_nuc / i_den%n_nuc
    !
    ! -------------------
    ! enthalpy
    ! -------------------
    !
    o_mattffg%h_nuc = CST_mnuc2 + o_mattffg%e2a_nuc + o_mattffg%pre_nuc / i_den%n_nuc
    !
    ! -------------------
    ! sound velocity square (only for the baryon component)
    ! -------------------
    !
    o_mattffg%cs2_nuc = o_mattffg%k_nuc / 9._pr / o_mattffg%h_nuc
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0FFG_setup_matter_NR
  !
  !
end module matterBarT0FFGCore
