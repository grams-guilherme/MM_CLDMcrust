
! =============================================================
!
!                        MODULE matterBarT0AllDen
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

module matterBarT0AllDen
  !
  use acc; use cst;
  !
  use matterBarT0AllType;
  !
  implicit none
  !
  public &
       matterBarT0All_setup_density, &
       matterBarT0All_setup_density_Qyc_SM, &
       matterBarT0All_setup_density_Qyc_NM, &
       matterBarT0All_setup_density_Qyc_AM_NCIS, &
       matterBarT0All_setup_density_Qyc_AM_CIS, &
       matterBarT0All_setup_density_Qyc_AM_IS
       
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
  subroutine matterBarT0All_setup_density(i_den, i_dn, i_nsat, o_den)
    !
    implicit none
    !
    ! input variables
    !
    real (kind=pr),          intent(in)  :: i_den, i_dn, i_nsat
    !
    ! output variables
    !
    type (matterBarT0All_den),  intent(out) :: o_den
    !
    ! local variables
    !
    !real (kind=pr) :: x_n, x_p
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    ! densities
    o_den%n_nuc   = i_den
    o_den%xx      = ( o_den%n_nuc - i_nsat ) / ( 3.0 * i_nsat )
    o_den%kf_nuc  = ( 1.5_pr * CST_pi2 * o_den%n_nuc )**CST_p13
    o_den%n_sat    = i_nsat
    ! nucleon fractions
    o_den%d_nuc = i_dn
    o_den%x_n   = ( 1._pr + i_dn ) / 2._pr
    o_den%x_p   = ( 1._pr - i_dn ) / 2._pr
    ! nucleon densities
    o_den%n_n    = o_den%x_n * o_den%n_nuc
    o_den%n_p    = o_den%x_p * o_den%n_nuc
    ! Fermi momenta (at zero T of course!)
    o_den%kf_n    = ( 3.0_pr * CST_pi2 * o_den%n_n )**CST_p13
    o_den%kf_p    = ( 3.0_pr * CST_pi2 * o_den%n_p )**CST_p13
    !
    ! kinetic density
    o_den%tau_SM  = CST_p35 * (3*CST_pi2/2._pr)**CST_p23 * i_den**CST_p53
    o_den%tau_n   = o_den%tau_SM / 2._pr * ( 1 + i_dn )**CST_p53
    o_den%tau_p   = o_den%tau_SM / 2._pr * ( 1 - i_dn )**CST_p53
    o_den%tau_nuc = o_den%tau_n + o_den%tau_p
    !
    ! Fermi energy
    o_den%EF_n = 0.5 * CST_htm * o_den%kf_n**2
    o_den%EF_p = 0.5 * CST_htm * o_den%kf_p**2
    !
    ! Density of state
    o_den%gF_n = o_den%kf_n / (CST_htm * CST_pi2)
    o_den%gF_p = o_den%kf_p / (CST_htm * CST_pi2)
    !
    o_den%delta = -100.0_pr
    !
    ! Set kf min
    !
    o_den%kf_nuc_min = -100.0_pr
    o_den%kf_n_min = -100.0_pr
    o_den%kf_p_min = -100.0_pr
    !
    ! quark density
    !
    ! u and d quarks
    o_den%kf_d = 0._pr
    o_den%kf_u = 0._pr
    o_den%n_d = 0._pr
    o_den%n_u = 0._pr
    ! quarks
    o_den%n_q = 0._pr
    o_den%d_q = 0._pr
    !
    ! Total baryon number density
    !
    o_den%n_b = o_den%n_nuc + o_den%n_q
    o_den%d_b = ( o_den%n_nuc * o_den%d_nuc + CST_Nc * o_den%n_q * o_den%d_q ) / o_den%n_b
    !Charge number density
    o_den%n_charge = o_den%n_p 
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0All_setup_density
  !
    !
  ! Quarkyonic model in SM (PRL 122, 122701)
  ! Symmetric matter
  !
  subroutine matterBarT0All_setup_density_Qyc_SM(i_denb,i_coef,o_den)
    !
    implicit none
    !
    ! input variables
    real (kind=pr), intent(in)                :: i_denb
    type (matterBarT0All_coef), intent(in)    :: i_coef
    ! in-output variables
    type (matterBarT0All_den),  intent(inout) :: o_den
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    o_den%d_nuc = 0.0_pr
    o_den%x_p = 0.5_pr
    o_den%x_n = 0.5_pr
    !
    ! Set kFn and kFp (for given i_denb)
    !
    o_den%kf_nuc    = ( 3._pr / 2._pr * CST_pi2 * i_denb )**CST_p13
    o_den%kf_n    = o_den%kf_nuc
    o_den%kf_p    = o_den%kf_nuc
    !
    ! shell gap delta
    !
    o_den%delta = i_coef%qyc_LQYC**3 / ( CST_hbc**3 * o_den%kf_nuc**2 ) + &
         & i_coef%qyc_kQYC * i_coef%qyc_LQYC / ( CST_hbc * CST_Nc**2 )
    !
    ! Set kf min
    !
    o_den%kf_nuc_min = o_den%kf_nuc - o_den%delta
    o_den%kf_n_min = o_den%kf_nuc - o_den%delta
    o_den%kf_p_min = o_den%kf_nuc - o_den%delta
    if (o_den%kf_nuc_min.lt.0._pr) o_den%kf_nuc_min = 0._pr
    if (o_den%kf_n_min.lt.0._pr) o_den%kf_n_min = 0._pr
    if (o_den%kf_p_min.lt.0._pr) o_den%kf_p_min = 0._pr
    !
    ! nucleon density
    !
    o_den%n_nuc = 2._pr / ( 3._pr * CST_pi2) * o_den%kf_nuc**3
    if (o_den%kf_nuc_min.gt.0._pr) o_den%n_nuc = o_den%n_nuc &
         & - 2._pr / ( 3._pr * CST_pi2) * ( o_den%kf_nuc_min )**3
    !
    o_den%n_p    = o_den%x_p * o_den%n_nuc
    o_den%n_n    = o_den%x_n * o_den%n_nuc
    !
    ! quark density
    !
    ! u and d quarks
    o_den%kf_d = 0._pr
    o_den%kf_u = 0._pr
    if (o_den%kf_nuc_min.gt.0._pr) then
       o_den%kf_d = ( o_den%kf_nuc_min ) / CST_Nc
       o_den%kf_u = o_den%kf_d
       o_den%kf_s = 0._pr
    endif
    o_den%n_d = CST_Nc/ ( 3._pr * CST_pi2) * o_den%kf_d**3
    o_den%n_u = CST_Nc/ ( 3._pr * CST_pi2) * o_den%kf_u**3
    ! quarks
    o_den%n_q = o_den%n_u + o_den%n_d 
    o_den%d_q = 0._pr
    o_den%x_d =  1._pr / 2._pr
    o_den%x_u =  1._pr / 2._pr
    o_den%x_s = 0._pr
    o_den%n_s = o_den%x_s * o_den%n_q
    !
    ! Total baryon number density
    !
    o_den%n_b = o_den%n_nuc + o_den%n_q/CST_Nc
    o_den%d_b = ( o_den%n_nuc * o_den%d_nuc + o_den%n_q * o_den%d_q ) / o_den%n_b  ! This should always be equal to delta_N
    !Charge number density
    o_den%n_charge = o_den%n_p + CST_p23*o_den%n_u - CST_p13*o_den%n_d- CST_p13*o_den%n_s
    o_den%xx      = ( o_den%n_nuc - CST_nsat ) / ( 3.0 * CST_nsat )
    ! Fermi energy
    o_den%EF_n =  dsqrt(CST_hbc**2*o_den%kf_n**2+CST_mnuc2**2)
    o_den%EF_p =  dsqrt(CST_hbc**2*o_den%kf_p**2+CST_mnuc2**2)
    !Density of states
    o_den%gF_n = o_den%kf_n / (CST_htm * CST_pi2) 
    o_den%gF_p = o_den%kf_p / (CST_htm * CST_pi2)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0All_setup_density_Qyc_SM
  !
  !
  ! Quarkyonic model in NM (PRL 122, 122701)
  ! Neutron matter
  !
  subroutine matterBarT0All_setup_density_Qyc_NM(i_denb,i_coef,o_den)
    !
    implicit none
    !
    ! input variables
    real (kind=pr), intent(in)               :: i_denb
    type (matterBarT0All_coef), intent(in)    :: i_coef
    ! in-output variables
    type (matterBarT0All_den),    intent(inout) :: o_den
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    o_den%d_nuc = 1.0_pr
    o_den%x_p = 0._pr
    o_den%x_n = 1._pr
    !
    ! Set kFn and kFp (for given i_denb and i_dn)
    !
    o_den%kf_nuc  = ( 3._pr * CST_pi2 * i_denb )**CST_p13
    o_den%kf_n    = o_den%kf_nuc
    o_den%kf_p    = 0._pr
    !
    ! shell gap delta
    !
    o_den%delta = i_coef%qyc_LQYC**3 / ( CST_hbc**3 * o_den%kf_nuc**2 ) + &
         & i_coef%qyc_kQYC * i_coef%qyc_LQYC / ( CST_hbc * CST_Nc**2 )
    !
    ! Set kf min
    !
    o_den%kf_nuc_min = o_den%kf_nuc - o_den%delta
    o_den%kf_n_min = o_den%kf_n - o_den%delta
    o_den%kf_p_min = 0._pr
    if (o_den%kf_nuc_min.lt.0._pr) o_den%kf_nuc_min = 0._pr
    if (o_den%kf_n_min.lt.0._pr) o_den%kf_n_min = 0._pr
    !
    ! nucleon density
    !
    o_den%n_nuc = 1._pr / ( 3._pr * CST_pi2) * o_den%kf_nuc**3
    if (o_den%kf_n_min.gt.0._pr) o_den%n_nuc = o_den%n_nuc &
         & - 1._pr / ( 3._pr * CST_pi2) * ( o_den%kf_n_min )**3
    !
    o_den%n_p    = o_den%x_p * o_den%n_nuc
    o_den%n_n    = o_den%x_n * o_den%n_nuc
    !
    ! quark density
    !
    ! d quark
    o_den%kf_d = 0._pr
    if (o_den%kf_n_min.gt.0._pr) then
       o_den%kf_d = ( o_den%kf_n_min ) / CST_Nc
    endif
    o_den%n_d = CST_Nc / ( 3._pr * CST_pi2) * o_den%kf_d**3
    ! u quark
    o_den%kf_u = o_den%kf_d / 2._pr**CST_p13
    o_den%n_u = CST_Nc / ( 3._pr * CST_pi2) * o_den%kf_u**3
    ! quarks
    o_den%n_q = ( o_den%n_u + o_den%n_d )
    o_den%d_q = 0._pr
    if (o_den%n_q.gt.0._pr) o_den%d_q = ( o_den%n_d - o_den%n_u ) / &
         & ( o_den%n_u + o_den%n_d )
    o_den%x_d =  o_den%x_d / o_den%n_q
    o_den%x_u =  o_den%x_u / o_den%n_q
    o_den%x_s = 0._pr
    o_den%n_s = o_den%x_s * o_den%n_q
    !
    ! Total baryon number density
    !
    o_den%n_b = o_den%n_nuc + o_den%n_q/CST_Nc
    o_den%d_b = ( o_den%n_nuc * o_den%d_nuc + o_den%n_q * o_den%d_q ) / o_den%n_b
    !Charge number density
    o_den%n_charge = o_den%n_p + CST_p23*o_den%n_u - CST_p13*o_den%n_d- CST_p13*o_den%n_s
    ! Fermi energy
    o_den%EF_n =  dsqrt(CST_hbc**2*o_den%kf_n**2+CST_mnuc2**2)
    o_den%EF_p =  dsqrt(CST_hbc**2*o_den%kf_p**2+CST_mnuc2**2)
    !Density of states
    o_den%gF_n = o_den%kf_n / (CST_htm * CST_pi2) 
    o_den%gF_p = o_den%kf_p / (CST_htm * CST_pi2)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0All_setup_density_Qyc_NM
  !
  !
  ! Isovector Quarkyonic model in asymmetric matter: non-conservation of isospin number
  !
  subroutine matterBarT0All_setup_density_Qyc_AM_NCIS(i_denb,i_dn,i_coef,o_den)
    !
    implicit none
    !
    ! input variables
    real (kind=pr), intent(in)               :: i_denb, i_dn
    type (matterBarT0All_coef), intent(in)    :: i_coef
    ! in-output variables
    type (matterBarT0All_den),    intent(inout) :: o_den
    ! local variables
    real (kind=pr) :: epsn, epsp
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    o_den%d_nuc = i_dn
    !
    ! Set kFn and kFp (for given i_denb and i_dn)
    !
    o_den%kf_nuc    = ( 1.5_pr * CST_pi2 * i_denb )**CST_p13
    o_den%kf_n    = ( 1._pr + i_dn )**CST_p13 * o_den%kf_nuc
    o_den%kf_p    = ( 1._pr - i_dn )**CST_p13 * o_den%kf_nuc
    !
    ! Calculate Quarkyonic model
    !
    ! shell gap delta:
    !
    o_den%delta = i_coef%qyc_LQYC**3 / CST_hbc**3 / ( o_den%kf_n**3 + o_den%kf_p**3 )**CST_p23 + &
         & i_coef%qyc_kQYC * i_coef%qyc_LQYC / ( CST_hbc * CST_Nc**2 )
    !
    ! Set kf min
    !
    o_den%kf_nuc_min = o_den%kf_nuc - o_den%delta
    o_den%kf_n_min = o_den%kf_n - o_den%delta
    o_den%kf_p_min = o_den%kf_p - o_den%delta
    if (o_den%kf_nuc_min.lt.0._pr) o_den%kf_nuc_min = 0._pr
    if (o_den%kf_n_min.lt.0._pr) o_den%kf_n_min = 0._pr
    if (o_den%kf_p_min.lt.0._pr) o_den%kf_p_min = 0._pr
    !
    ! Nucleon density
    !
    ! neutron
    o_den%n_n = o_den%kf_n**3 / ( 3._pr * CST_pi2)
    if (o_den%kf_n_min.gt.0._pr) o_den%n_n = o_den%n_n &
         & - ( o_den%kf_n_min )**3 / ( 3._pr * CST_pi2)
    ! proton
    o_den%n_p = o_den%kf_p**3 / ( 3._pr * CST_pi2)
    if (o_den%kf_p_min.gt.0._pr) o_den%n_p = o_den%n_p &
         & - ( o_den%kf_p_min )**3 / ( 3._pr * CST_pi2)
    o_den%n_nuc = o_den%n_n + o_den%n_p
    o_den%x_n = o_den%n_n / o_den%n_nuc
    o_den%x_p = o_den%n_p / o_den%n_nuc
    o_den%d_nuc = 1._pr - 2._pr * o_den%x_p
    !
    ! Quark densities
    !
    epsn = CST_mnuc2
    if (o_den%kf_n_min.gt.0._pr) then
       epsn = dsqrt( CST_mnuc2**2 + CST_hbc**2 * ( o_den%kf_n_min )**2)
    endif
    epsp = CST_mnuc2
    if (o_den%kf_p_min.gt.0._pr) then
       epsp = dsqrt( CST_mnuc2**2 + CST_hbc**2 * ( o_den%kf_p_min )**2)
    endif
    o_den%kf_u = 0._pr
    if ((dabs(2*epsp-epsn)-CST_Nc*CST_mqc2).gt.0._pr) then
       o_den%kf_u = dsqrt( ( 2 * epsp - epsn )**2 - ( CST_Nc * CST_mqc2 )**2 ) / ( CST_Nc * CST_hbc )
    endif
    o_den%kf_d = 0._pr
    if ((dabs(2*epsn-epsp)-CST_Nc*CST_mqc2).gt.0._pr) then
       o_den%kf_d = dsqrt( ( 2 * epsn - epsp )**2 - ( CST_Nc * CST_mqc2 )**2 ) / ( CST_Nc * CST_hbc )
    endif
    !       write(*,*)i_denb,epsn,epsp,2*epsp-epsn,2*epsn-epsp
    !
    o_den%n_u = 1._pr / ( 3._pr * CST_pi2) * o_den%kf_u**3
    o_den%n_d = 1._pr / ( 3._pr * CST_pi2) * o_den%kf_d**3
    o_den%n_q = ( o_den%n_u + o_den%n_d ) / CST_Nc
    o_den%d_q = 0._pr
    if (o_den%n_q.gt.0._pr) o_den%d_q = ( o_den%n_d - o_den%n_u ) &
         & / ( o_den%n_u + o_den%n_d )
    !
    ! Total baryon number density
    !
    o_den%n_b = o_den%n_nuc + o_den%n_q
    o_den%d_b = ( o_den%n_nuc * o_den%d_nuc + CST_Nc * o_den%n_q * o_den%d_q ) / o_den%n_b
    !Charge number density
    o_den%n_charge = o_den%n_p + CST_p23*o_den%n_u - CST_p13*o_den%n_d- CST_p13*o_den%n_s
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0All_setup_density_Qyc_AM_NCIS
  !
  !
  ! Isovector Quarkyonic model in asymmetric matter: conservation of isospin number
  !
  subroutine matterBarT0All_setup_density_Qyc_AM_CIS(i_denb,i_dn,i_coef,o_den)
    !
    implicit none
    !
    ! input variables
    real (kind=pr), intent(in)               :: i_denb, i_dn
    type (matterBarT0All_coef), intent(in)    :: i_coef
    ! in-output variables
    type (matterBarT0All_den),    intent(inout) :: o_den
    ! local variables
    real (kind=pr) :: epsn, epsp
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    o_den%d_nuc = i_dn
    !
    ! Set kFn and kFp (for given i_denb and i_dn)
    !
    o_den%kf_nuc    = ( 1.5_pr * CST_pi2 * i_denb )**CST_p13
    o_den%kf_n    = ( 1._pr + i_dn )**CST_p13 * o_den%kf_nuc
    o_den%kf_p    = ( 1._pr - i_dn )**CST_p13 * o_den%kf_nuc
    !
    ! Calculate Quarkyonic model
    !
    ! shell gap delta:
    !
    o_den%delta = i_coef%qyc_LQYC**3 / CST_hbc**3 / ( o_den%kf_n**3 + o_den%kf_p**3 )**CST_p23 + &
         & i_coef%qyc_kQYC * i_coef%qyc_LQYC / ( CST_hbc * CST_Nc**2 )
    !
    ! Set kf min
    !
    o_den%kf_nuc_min = o_den%kf_nuc - o_den%delta
    o_den%kf_n_min = o_den%kf_n - o_den%delta
    o_den%kf_p_min = o_den%kf_p - o_den%delta
    if (o_den%kf_nuc_min.lt.0._pr) o_den%kf_nuc_min = 0._pr
    if (o_den%kf_n_min.lt.0._pr) o_den%kf_n_min = 0._pr
    if (o_den%kf_p_min.lt.0._pr) o_den%kf_p_min = 0._pr
    !
    ! Nucleon density
    !
    ! neutron
    o_den%n_n = o_den%kf_n**3 / ( 3._pr * CST_pi2)
    if (o_den%kf_n_min.gt.0._pr) o_den%n_n = o_den%n_n &
         & - ( o_den%kf_n_min )**3 / ( 3._pr * CST_pi2)
    ! proton
    o_den%n_p = o_den%kf_p**3 / ( 3._pr * CST_pi2)
    if (o_den%kf_p_min.gt.0._pr) o_den%n_p = o_den%n_p &
         & - ( o_den%kf_p_min )**3 / ( 3._pr * CST_pi2)
    o_den%n_nuc = o_den%n_n + o_den%n_p
    o_den%x_n = o_den%n_n / o_den%n_nuc
    o_den%x_p = o_den%n_p / o_den%n_nuc
    o_den%d_nuc = 1._pr - 2._pr * o_den%x_p
    !
    ! Quark densities
    !
    epsn = CST_mnuc2
    if (o_den%kf_n_min.gt.0._pr) then
       epsn = dsqrt( CST_mnuc2**2 + CST_hbc**2 * ( o_den%kf_n_min )**2)
    endif
    epsp = CST_mnuc2
    if (o_den%kf_p_min.gt.0._pr) then
       epsp = dsqrt( CST_mnuc2**2 + CST_hbc**2 * ( o_den%kf_p_min )**2)
    endif
    o_den%kf_u = 0._pr
    if ((dabs(2*epsp-epsn)-CST_Nc*CST_mqc2).gt.0._pr) then
       o_den%kf_u = dsqrt( ( 2 * epsp - epsn )**2 - ( CST_Nc * CST_mqc2 )**2 ) / ( CST_Nc * CST_hbc )
    endif
    o_den%kf_d = 0._pr
    if ((dabs(2*epsn-epsp)-CST_Nc*CST_mqc2).gt.0._pr) then
       o_den%kf_d = dsqrt( ( 2 * epsn - epsp )**2 - ( CST_Nc * CST_mqc2 )**2 ) / ( CST_Nc * CST_hbc )
    endif
    ! impose the conservation of isospin number
    if (o_den%kf_u.gt.o_den%kf_d) then
       o_den%kf_d = ( ( CST_Nc + o_den%d_nuc ) / ( CST_Nc - o_den%d_nuc ) )**CST_p13 * o_den%kf_u
    else
       o_den%kf_u = ( ( CST_Nc - o_den%d_nuc ) / ( CST_Nc + o_den%d_nuc ) )**CST_p13 * o_den%kf_d
    endif
    !
    o_den%n_u = 1._pr / ( 3._pr * CST_pi2) * o_den%kf_u**3
    o_den%n_d = 1._pr / ( 3._pr * CST_pi2) * o_den%kf_d**3
    o_den%n_q = o_den%n_u + o_den%n_d
    o_den%d_q = 0._pr
    if (o_den%n_q.gt.0._pr) o_den%d_q = ( o_den%n_d - o_den%n_u ) / o_den%n_q
    !
    ! Total baryon number density
    !
    o_den%n_b = o_den%n_nuc + o_den%n_q
    o_den%d_b = ( o_den%n_nuc * o_den%d_nuc + CST_Nc * o_den%n_q * o_den%d_q ) / o_den%n_b
    !Charge number density
    o_den%n_charge = o_den%n_p + CST_p23*o_den%n_u - CST_p13*o_den%n_d- CST_p13*o_den%n_s
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0All_setup_density_Qyc_AM_CIS
  !
  !
  ! Isoscalar Quarkyonic model in asymmetric matter
  !
  subroutine matterBarT0All_setup_density_Qyc_AM_IS(i_denb,i_dn,i_coef,o_den)
    !
    implicit none
    !
    ! input variables
    real (kind=pr), intent(in)               :: i_denb, i_dn
    type (matterBarT0All_coef), intent(in)    :: i_coef
    ! in-output variables
    type (matterBarT0All_den),   intent(inout) :: o_den
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    o_den%d_nuc = i_dn
    o_den%x_p = ( 1._pr - i_dn ) / 2._pr
    o_den%x_n = 1._pr - o_den%x_p
    o_den%kf_nuc    = ( 1.5_pr * CST_pi2 * i_denb )**CST_p13  
    !
    ! This relationship is not correct in quarkyonic matter !
    ! We just use it to translate the grid in n_B used as an input into 
    ! a grid in k_FN, which is more convenient for quarkyonic matter
    !
    ! Set kFn and kFp 
    !
    o_den%kf_n    = ( 1._pr + i_dn )**CST_p13 * o_den%kf_nuc
    o_den%kf_p    = ( 1._pr - i_dn )**CST_p13 * o_den%kf_nuc
    !
    ! Calculate Quarkyonic model
    !
    ! shell gap delta:
    !
    o_den%delta = i_coef%qyc_LQYC**3 / ( CST_hbc**3 * o_den%kf_nuc**2 ) + &
         & i_coef%qyc_kQYC * i_coef%qyc_LQYC / ( CST_hbc * CST_Nc**2)

    !
    ! Set kf min
    !
    o_den%kf_nuc_min = o_den%kf_nuc - o_den%delta


    if (o_den%kf_nuc_min.lt.0._pr) o_den%kf_nuc_min = 0._pr
    !
    ! case quarks are NOT present
    !
    if (o_den%kf_nuc_min.eq.0._pr) then
    !
    ! Nucleon density
    !
        o_den%n_nuc  = i_denb
        o_den%n_p    = o_den%x_p * o_den%n_nuc
        o_den%n_n    = o_den%x_n * o_den%n_nuc
    !
    ! quark densities
    !
        o_den%kf_q = 0._pr 
        o_den%n_q   = 0._pr 
        o_den%x_d  = 0._pr 
        o_den%x_u = 0._pr 
        o_den%n_d   = 0._pr 
        o_den%n_u   = 0._pr 
        o_den%d_q  = 0._pr 
        o_den%kf_d = 0._pr
        o_den%kf_u = 0._pr
        o_den%x_s = 0._pr
        o_den%n_s = o_den%x_s * o_den%n_q

    endif
    !
    ! case quarks are present
    !
    if (o_den%kf_nuc_min.gt.0._pr) then
       ! correction to the nucleon densities
       o_den%n_nuc = 2._pr/(3.*CST_pi2) * ( o_den%kf_nuc**3 - ( o_den%kf_nuc_min )**3 )
       o_den%n_p   = o_den%x_p * o_den%n_nuc
       o_den%n_n   = o_den%x_n * o_den%n_nuc
       o_den%kf_n = ( 2*o_den%x_n )**CST_p13 * o_den%kf_nuc
       o_den%kf_p = ( 2*o_den%x_p )**CST_p13 * o_den%kf_nuc
       o_den%kf_n_min = (o_den%kf_nuc_min) * (2*o_den%x_n)**CST_p13
       o_den%kf_p_min = (o_den%kf_nuc_min) * (2*o_den%x_p)**CST_p13
       ! quark densities
       o_den%kf_q = ( o_den%kf_nuc_min ) / CST_Nc
       o_den%n_q = 2._pr * CST_Nc / ( 3._pr * CST_pi2 ) * o_den%kf_q**3 
       o_den%x_d = ( 1._pr + i_dn/CST_Nc ) / 2._pr
       o_den%x_u = ( 1._pr - i_dn/CST_Nc ) / 2._pr
       o_den%x_s = 0._pr
       o_den%n_d = o_den%x_d * o_den%n_q
       o_den%n_u = o_den%x_u * o_den%n_q
       o_den%n_s = o_den%x_s * o_den%n_q
       o_den%d_q = i_dn/CST_Nc
       o_den%kf_d = ( 3.0_pr * CST_pi2 * o_den%n_d/CST_Nc )**CST_p13  
       o_den%kf_u = ( 3.0_pr * CST_pi2 * o_den%n_u/CST_Nc )**CST_p13
       o_den%kf_s = ( 3.0_pr * CST_pi2 * o_den%n_s/CST_Nc )**CST_p13
    endif
    !
    ! Total baryon number density
    !
    o_den%xx      = ( o_den%n_nuc - i_coef%mm_nsat ) / ( 3.0 * i_coef%mm_nsat )
    o_den%n_b = o_den%n_nuc + o_den%n_q / CST_Nc
    o_den%d_b = ( o_den%n_nuc * o_den%d_nuc + o_den%n_q * o_den%d_q ) / o_den%n_b  ! This should always be equal to delta_N
    !Charge number density
    o_den%n_charge = o_den%n_p + CST_p23*o_den%n_u - CST_p13*o_den%n_d- CST_p13*o_den%n_s
    ! Fermi energy
    o_den%EF_n =  dsqrt(CST_hbc**2*o_den%kf_n**2+CST_mnuc2**2)
    o_den%EF_p =  dsqrt(CST_hbc**2*o_den%kf_p**2+CST_mnuc2**2)
    !Density of states
    o_den%gF_n = o_den%kf_n / (CST_htm * CST_pi2) ! Not sure how to define this
    o_den%gF_p = o_den%kf_p / (CST_htm * CST_pi2)

    !write(*,*) o_den%n_charge, o_den%n_p, o_den%n_d, o_den%n_u, o_den%n_s,o_den%d_nuc
    !
    ! electroneutrality condition with muons and quarks
    !    if (i_coef%iquark.eq.5) o_den%xe = o_den%xp - i_xmuon + ( 2. * o_den%n_u - o_den%n_d ) / o_den%n_nuc
 
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0All_setup_density_Qyc_AM_IS
  !

  !
  !
end module matterBarT0AllDen
