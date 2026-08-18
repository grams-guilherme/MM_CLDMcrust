!
! =============================================================
!
!                        MODULE matterBarT0QycCore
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
! Latest revision - 28-03-2021
! -------------------------------------------------------------

module matterBarT0QycCore
  !
  use acc; use cst;
  !
!  use matterBarT0QycType;
  !use matterBarT0MMType;
  use matterBarT0MMCore;
  !use matterBarT0FFGType;
  use matterBarT0FFGCore;
  use matterBarT0AllDen; use matterBarT0AllCoef; use matterBarT0AllType;
  !
  implicit none
  !
  public &
       matterBarT0Qyc_setup_matter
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
  ! values of the densities given in den
  ! Results in o_eosb0
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0Qyc_setup_matter(i_den,i_dn,i_opt_beta,i_coef,o_den,o_eosq0)
    !
    implicit none
    !
    ! input variables
    real (kind=pr),            intent(in)  :: i_den
    real (kind=pr),            intent(in)  :: i_dn
    logical,                   intent(in)  :: i_opt_beta
    type (matterBarT0All_coef),  intent(in)  :: i_coef
    ! output variables
    type (matterBarT0All_den),     intent(out) :: o_den
    type (matterBarT0All_thermo),  intent(out) :: o_eosq0
    ! local variables
    type (matterBarT0All_thermo)  :: eosb0
    type (matterBarT0All_thermo2) :: eosb02
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    ! ONLY QYCSM__ , QYCNM__ AND QYCIS__ ARE SUPPORTED
    !
    select case (trim(adjustl(i_coef%qyc_type)))
    case("qycsm__","QYCSM__")
       call matterBarT0All_setup_density_Qyc_SM(i_den,i_coef,o_den)
    case("qycnm__","QYCNM__")
       call matterBarT0All_setup_density_Qyc_NM(i_den,i_coef,o_den)
    case("qycncis","QYCNCIS")
       call matterBarT0All_setup_density_Qyc_AM_NCIS(i_den,i_dn,i_coef,o_den)
    case("qyccis_","QYCCIS_")
       call matterBarT0All_setup_density_Qyc_AM_CIS(i_den,i_dn,i_coef,o_den)
    case("qycis__","QYCIS__")
       call matterBarT0All_setup_density_Qyc_AM_IS(i_den,i_dn,i_coef,o_den)
    end select
    !
    select case (trim(adjustl(i_coef%mm_type)))
    case("mmpo","MMPO")
       call matterBarT0MM_setup_matter_NR(i_coef,o_den,i_opt_beta,eosb0,eosb02)
    case("mmnr","MMNR")
       call matterBarT0MM_setup_matter_NR(i_coef,o_den,i_opt_beta,eosb0,eosb02)
    case("mmrl","MMRL")
       call matterBarT0MM_setup_matter_RL(i_coef,o_den,i_opt_beta,eosb0,eosb02)
    end select
    !
    select case (trim(adjustl(i_coef%qyc_type)))
    case("qycsm__","QYCSM__")
       call matterBarT0Qyc_setup_matter_SM(i_coef,o_den,i_opt_beta,eosb0,o_eosq0)
    case("qycnm__","QYCNM__")
       call matterBarT0Qyc_setup_matter_NM(i_coef,o_den,i_opt_beta,eosb0,o_eosq0)
    case("qycncis","QYCNCIS")
       call matterBarT0Qyc_setup_matter_AM(i_coef,o_den,i_opt_beta,eosb0,o_eosq0)
    case("qyccis_","QYCCIS_")
       call matterBarT0Qyc_setup_matter_AM(i_coef,o_den,i_opt_beta,eosb0,o_eosq0)
    case("qycis__","QYCIS__")
       call matterBarT0Qyc_setup_matter_AM(i_coef,o_den,i_opt_beta,eosb0,o_eosq0)
    end select
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0Qyc_setup_matter
  !
  !
  ! ---------------------
  ! Symmetric matter
  ! ---------------------
  !
  subroutine matterBarT0Qyc_setup_matter_SM(i_coef,i_den,i_opt_beta,i_eosb0,o_eosq0)

    implicit none

    ! input variables
    type (matterBarT0All_coef),     intent(in)  :: i_coef
    type (matterBarT0All_den),      intent(in)  :: i_den
    logical,                        intent(in)  :: i_opt_beta
    type (matterBarT0All_thermo),  intent(in)  :: i_eosb0
    ! output variables
    type (matterBarT0All_thermo),   intent(out) :: o_eosq0
    ! local variables
    real (kind=pr)                   :: coefC
    real (kind=pr)                   :: zN1, zN2, zP1, zP2, zQd, zQu, zQ
    real (kind=pr)                   :: fN1, fN2, fP1, fP2, fQd, fQu
    real (kind=pr)                   :: d1kFN_rhokin, d1nB_kFN, d1kFN_nN, d1kFN_nQ, d1kFN_Delta, d1kFN_pot
    real (kind=pr)                   :: d2kFN_rhokin, d2nB_kFN, d2kFN_nN, d2kFN_nQ, d2kFN_Delta, d2kFN_pot
    real (kind=pr)                   :: C_2, C_4
    real (kind=pr)                   :: d1z_fQu, d1z_fQd, d1z_fN1, d1z_fN2, d1z_fP1, d1z_fP2
    real (kind=pr)                   :: d2z_fQu, d2z_fQd, d2z_fN1, d2z_fN2, d2z_fP1, d2z_fP2
    real (kind=pr)                   :: fN, fQ
    real (kind=pr)                   :: xat, xbt
    real (kind=pr)                   :: d1kFN_rhoN, d1nN_rhoN, d1nN_kFN, d1deltaN_rhoN, d1nN_pot, d1deltaN_pot
    real (kind=pr)                   :: d1kFN_kFQ, d1kFQ_rhoQ, d1nQ_rhoQ, d1nQ_kFQ, d1deltaQ_rhoQ
    real (kind=pr)                   :: d1nB_rhoN, d1nB_pot, d1nB_rhoQ, d1kFN_rhoQ
    real (kind=pr)                   :: d2kFN_rhoN, d2kFQ_rhoQ, d2kFN_kFQ, d2kFN_rhoQ
    real (kind=pr)                   :: d2kFN_rhoB, d2nB_rhoB
    real (kind=pr)                   :: d1kFN_nN1, d1kFN_nN2
    real (kind=pr)                   :: xtest
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    ! Coefficient for the relativitic Fermi gas Energy
    coefC = 1.0_pr / (8.0_pr * CST_pi2 * CST_hbc**3)
    !coefC = 0.0_pr
    C_2 = coefC * CST_hbc
    C_4 = 2._pr * C_2
    !
    ! energy-density:
    !
    ! baryon contribution to the energy density
    zN1 = CST_hbc * i_den%kf_n / CST_mnuc2
    fN1 = 2*coefC * (CST_mnuc2)**4 * ( zN1*(1._pr+2._pr*zN1**2)*dsqrt(1._pr+zN1**2) &
         & - dlog(zN1+dsqrt(1._pr+zN1**2)) )
    zN2 = 0._pr
    fN2 = 0._pr
    if (i_den%kf_d.gt.0._pr) then
       !          zb2 = CST_hbc * CST_Nc * i_den%kf_q / CST_mnuc2
       zN2 = CST_hbc * ( i_den%kf_n_min ) / CST_mnuc2
       fN2 = 2*coefC * (CST_mnuc2)**4 * ( zN2*(1._pr+2._pr*zN2**2)*dsqrt(1._pr+zN2**2) &
            & - dlog(zN2+dsqrt(1._pr+zN2**2)) )
    endif
    fN = fN1 - fN2
    ! quark contribution to the energy density
    fQ = 0._pr
    if (i_den%kf_d.gt.0._pr) then
       zQ = CST_hbc * i_den%kf_d / CST_mqc2
       fQ = CST_Nc * 2._pr*coefC * (CST_mqc2)**4 * ( zQ*(1._pr+2._pr*zQ**2)*dsqrt(1._pr+zQ**2) &
            & - dlog(zQ+dsqrt(1._pr+zQ**2)) )
    endif
    o_eosq0%rho_kin_b = fN + fQ
    !
    ! Potential energy-density in symmetric matter
    !
    o_eosq0%rho_pot_nuc = ( i_coef%mm_VCOEF(0,0) + i_coef%mm_VCOEF(0,1) * i_den%xx &
         & + 0.5 * i_coef%mm_VCOEF(0,2) * i_den%xx**2 ) * i_den%n_nuc
    o_eosq0%rho_pot_b = i_eosb0%epot2v_nuc
    !
    o_eosq0%rho_b = o_eosq0%rho_kin_b + o_eosq0%rho_pot_b
    !
    ! energy-density and energy per particle (without the rest mass)
    !
    o_eosq0%e2v_b = o_eosq0%rho_b - i_den%n_b * CST_mnuc2
    o_eosq0%e2a_b = o_eosq0%e2v_b / i_den%n_b
    !
    ! chemical potential
    !
    d1kFN_nN = 2._pr * i_den%kf_n**2/CST_pi2
    !d1kFN_pot = 0._pr
    !d1kFN_pot = (2._pr*xat * (i_den%n_n/0.16) + 3._pr*xbt * (i_den%n_n/0.16)**2)*d1kFN_nN
    d1z_fN1 = 8._pr*zN1**2*dsqrt(1._pr+zN1**2)
    d1kFN_rhokin = C_4*CST_mnuc2**3*d1z_fN1
    d1nB_kFN = 1/d1kFN_nN 
    if (i_den%kf_d.gt.0._pr) then
       d1kFN_Delta = -2._pr*i_coef%qyc_LQYC**3 / CST_hbc**3 / i_den%kf_n**3 
       d1kFN_nN =  2 * ( i_den%kf_n**2 - ( i_den%kf_n_min )**2*(1-d1kFN_Delta))/CST_pi2
       !d1kFN_pot = 0._pr
       !d1kFN_pot = (2._pr*xat * (i_den%n_n/0.16) + 3._pr*xbt * (i_den%n_n/0.16)**2)*d1kFN_nN
       d1kFN_nQ = (2._pr*i_den%kf_d**2*(1-d1kFN_Delta))/CST_pi2/CST_Nc
       d1z_fQd = 8._pr*zQd**2*dsqrt(1._pr+zQd**2)
       d1z_fN2 = 8._pr*zN2**2*dsqrt(1._pr+zN2**2)
       d1kFN_rhokin = d1kFN_rhokin + C_4*(-CST_mnuc2**3*d1z_fN2 + &
            & CST_mqc2**3*d1z_fQd)*(1._pr-d1kFN_Delta)
       d1nB_kFN = 1/(d1kFN_nN + d1kFN_nQ)
    endif
    o_eosq0%mu_kin_b = d1kFN_rhokin*d1nB_kFN
    !
    ! pressure
    !
    o_eosq0%pre_kin_b =  i_den%n_b * o_eosq0%mu_kin_b - o_eosq0%rho_kin_b
    o_eosq0%pre_b = o_eosq0%pre_kin_b ! + o_eosq0%p_pot
    !
    ! incompressibility
    !
    o_eosq0%k_kin_b = 0._pr
    !
    ! sound velocity
    !
    o_eosq0%cs2_b = 0._pr
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0Qyc_setup_matter_SM
  !
  !
  ! ---------------------
  ! Neutron matter
  ! ---------------------
  !
  subroutine matterBarT0Qyc_setup_matter_NM(i_coef,i_den,i_opt_beta,i_eosb0,o_eosq0)

    implicit none

    ! input variables
    type (matterBarT0All_coef),     intent(in)  :: i_coef
    type (matterBarT0All_den),      intent(in)  :: i_den
    logical,                        intent(in)  :: i_opt_beta
    type (matterBarT0All_thermo),  intent(in)  :: i_eosb0
    ! output variables
    type (matterBarT0All_thermo),   intent(out) :: o_eosq0
    ! local variables
    real (kind=pr)                   :: coefC
    real (kind=pr)                   :: zN1, zN2, zP1, zP2, zQd, zQu, zQ
    real (kind=pr)                   :: fN1, fN2, fP1, fP2, fQd, fQu
    real (kind=pr)                   :: d1kFN_rhokin, d1nB_kFN, d1kFN_nN, d1kFN_nQ, d1kFN_Delta, d1kFN_pot
    real (kind=pr)                   :: d2kFN_rhokin, d2nB_kFN, d2kFN_nN, d2kFN_nQ, d2kFN_Delta, d2kFN_pot
    real (kind=pr)                   :: C_2, C_4
    real (kind=pr)                   :: d1z_fQu, d1z_fQd, d1z_fN1, d1z_fN2, d1z_fP1, d1z_fP2
    real (kind=pr)                   :: d2z_fQu, d2z_fQd, d2z_fN1, d2z_fN2, d2z_fP1, d2z_fP2
    real (kind=pr)                   :: fN, fQ
    real (kind=pr)                   :: xat, xbt
    real (kind=pr)                   :: d1kFN_rhoN, d1nN_rhoN, d1nN_kFN, d1deltaN_rhoN, d1nN_pot, d1deltaN_pot
    real (kind=pr)                   :: d1kFN_kFQ, d1kFQ_rhoQ, d1nQ_rhoQ, d1nQ_kFQ, d1deltaQ_rhoQ
    real (kind=pr)                   :: d1nB_rhoN, d1nB_pot, d1nB_rhoQ, d1kFN_rhoQ
    real (kind=pr)                   :: d2kFN_rhoN, d2kFQ_rhoQ, d2kFN_kFQ, d2kFN_rhoQ
    real (kind=pr)                   :: d2kFN_rhoB, d2nB_rhoB
    real (kind=pr)                   :: d1kFN_nN1, d1kFN_nN2
    real (kind=pr)                   :: xtest
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    ! Coefficient for the relativitic Fermi gas Energy
    coefC = 1.0_pr / (8.0_pr * CST_pi2 * CST_hbc**3)
    !coefC = 0.0_pr
    C_2 = coefC * CST_hbc
    C_4 = 2._pr * C_2

    ! baryon contribution to the energy density
    zN1 = CST_hbc * i_den%kf_n / CST_mnuc2
    fN1 = coefC * (CST_mnuc2)**4 * ( zN1*(1._pr+2._pr*zN1**2)*dsqrt(1._pr+zN1**2) &
         & - dlog(zN1+dsqrt(1._pr+zN1**2)) )
    zN2 = 0._pr
    fN2 = 0._pr
    if (i_den%kf_d.gt.0._pr) then
       !          zb2 = CST_hbc * CST_Nc * i_den%kf_q / CST_mnuc2
       zN2 = CST_hbc * (  i_den%kf_n_min ) / CST_mnuc2
       fN2 = coefC * (CST_mnuc2)**4 * ( zN2*(1._pr+2._pr*zN2**2)*dsqrt(1._pr+zN2**2) &
            & - dlog(zN2+dsqrt(1._pr+zN2**2)) )
    endif
    fN = fN1 - fN2
    o_eosq0%rho_kin_nuc = fN
    ! quark contribution to the energy density
    fQd = 0._pr
    fQu = 0._pr
    if (i_den%kf_d.gt.0._pr) then
       zQd = CST_hbc * i_den%kf_d / CST_mqc2
       fQd = CST_Nc * coefC * (CST_mqc2)**4 * ( zQd*(1._pr+2._pr*zQd**2)*dsqrt(1._pr+zQd**2) &
            & - dlog(zQd+dsqrt(1._pr+zQd**2)) )
       zQu = CST_hbc * i_den%kf_u / CST_mqc2
       fQu = CST_Nc * coefC * (CST_mqc2)**4 * ( zQu*(1._pr+2._pr*zQu**2)*dsqrt(1._pr+zQu**2) &
            & - dlog(zQu+dsqrt(1._pr+zQu**2)) )
    endif
    fQ = fQu + fQd
    o_eosq0%rho_q = fQ
    o_eosq0%rho_kin_b = o_eosq0%rho_kin_nuc + o_eosq0%rho_q
    !
    ! Potential energy-density
    !
    xat = -28.8_pr ! MeV
    xbt =  10.0_pr ! MeV
    o_eosq0%rho_pot_nuc = xat * i_den%n_n * (i_den%n_n/CST_nsat) + xbt * i_den%n_n &
         & * (i_den%n_n/CST_nsat)**2
    o_eosq0%rho_pot_b = o_eosq0%rho_pot_nuc
    !
    o_eosq0%rho_b = o_eosq0%rho_kin_b + o_eosq0%rho_pot_b
    !
    ! energy-density and energy per particle (without the rest mass)
    !
    o_eosq0%e2v_b = o_eosq0%rho_b - i_den%n_b * CST_mnuc2
    o_eosq0%e2a_b = o_eosq0%e2v_b / i_den%n_b
    !
    ! chemical potential
    !
    ! Kinetic term
    d1kFN_nN = i_den%kf_n**2/CST_pi2
    d1z_fN1 = 8._pr*zN1**2*dsqrt(1._pr+zN1**2)
    d1kFN_rhokin = C_2*CST_mnuc2**3*d1z_fN1
    d1nB_kFN = 1._pr/d1kFN_nN
    ! noquark
    o_eosq0%mu_noq_b = d1kFN_rhokin * d1nB_kFN
    if (i_den%kf_d.gt.0._pr) then
       d1kFN_Delta = -2._pr*i_coef%qyc_LQYC**3 / CST_hbc**3 / i_den%kf_n**3 
       d1kFN_nN =  (i_den%kf_n**2 - ( i_den%kf_n_min )**2*(1._pr-d1kFN_Delta))/CST_pi2
       d1kFN_nQ = (1.5_pr*i_den%kf_d**2*(1._pr-d1kFN_Delta))/CST_pi2/CST_Nc ! 1.5 factor for u+d contribution
       d1z_fQu = 8._pr*zQu**2*dsqrt(1._pr+zQu**2)
       d1z_fQd = 8._pr*zQd**2*dsqrt(1._pr+zQd**2)
       d1z_fN2 = 8._pr*zN2**2*dsqrt(1._pr+zN2**2)
       d1kFN_rhokin = d1kFN_rhokin + C_2*(-CST_mnuc2**3*d1z_fN2 &
            & + CST_mqc2**3*(d1z_fQu/2._pr**CST_p13 + d1z_fQd))*(1-d1kFN_Delta)
       d1nB_kFN = 1._pr/(d1kFN_nN + d1kFN_nQ)
    endif
    o_eosq0%mu_kin_b = d1kFN_rhokin * d1nB_kFN
    ! Potential term
    d1kFN_pot = (2._pr*xat * (i_den%n_n/CST_nsat) + 3._pr*xbt &
         & * (i_den%n_n/CST_nsat)**2)*d1kFN_nN
    o_eosq0%mu_pot_b = d1kFN_pot * d1nB_kFN
    ! Total
    o_eosq0%mu_b = o_eosq0%mu_kin_b + o_eosq0%mu_pot_b
    o_eosq0%mu_s = o_eosq0%mu_kin_b
    ! noquark
    !
    ! pressure
    !
    o_eosq0%pre_kin_b =  i_den%n_b * o_eosq0%mu_kin_b - o_eosq0%rho_kin_b
    o_eosq0%pre_pot_b =  i_den%n_b * o_eosq0%mu_pot_b - o_eosq0%rho_pot_b
    o_eosq0%pre_b = o_eosq0%pre_kin_b + o_eosq0%pre_pot_b
    !
    ! Incompressibility
    !
    ! Kinetic term
    !       d2z_fN1 = 8._pr*zN1*(2._pr+3._pr*zN1**2)/dsqrt(1._pr+zN1**2)
    !       d2kFN_rhoN = coefC*CST_hbc**2*CST_mnuc2**2 * d2z_fN1 
    !       d2kFN_rhoQ = 0._pr
    !       d2nB_kFN = -2._pr/CST_pi2*d1nB_kFN**3*i_den%kf_n
    !       d2kFN_nN = 2._pr/CST_pi2*i_den%kf_n
    !       if ((i_den%kf_nuc - i_den%delta).gt.0._pr) then
    !          d2z_fN2 = 8._pr*zN2*(2._pr+3._pr*zN2**2)/dsqrt(1._pr+zN2**2)
    !          d2z_fQd = 8._pr*zQd*(2._pr+3._pr*zQd**2)/dsqrt(1._pr+zQd**2)
    !          d2z_fQu = 8._pr*zQu*(2._pr+3._pr*zQu**2)/dsqrt(1._pr+zQu**2)
    !          d2kFN_Delta = 6._pr*i_coef%LQYC**3 / CST_hbc**3 / i_den%kf_n**4
    !          d2kFN_rhoN = d2kFN_rhoN &
    !                   & - coefC*CST_hbc**2*CST_mnuc2**2 *(1._pr-d1kFN_Delta)**2* d2z_fN2 &
    !                   & + coefC*CST_hbc*CST_mnuc2**3 *d2kFN_Delta*  d1z_fN2 
    !          d2kFQ_rhoQ = CST_Nc*coefC*CST_hbc**2*CST_mqc2**2 * ( d2z_fQd + d2z_fQu/2**CST_p13 )
    !          d2kFN_kFQ = -1._pr/CST_Nc*d2kFN_Delta
    !          d2kFN_rhoQ = d2kFQ_rhoQ*d1kFN_kFQ**2 + d1kFQ_rhoQ*d2kFN_kFQ
    !          d2kFN_nN = 2._pr/CST_pi2* ( 2._pr*i_den%kf_nuc + d2kFN_Delta*(i_den%kf_nuc - i_den%delta)**2 &
    !                 & - 2._pr*(1._pr-d1kFN_Delta)**2*(i_den%kf_nuc - i_den%delta)  )
    !          d2nB_kFN = -2._pr/CST_pi2*d1nB_kFN**3* ( 2._pr*i_den%kf_nuc + (1._pr - 1._pr/CST_Nc**3)*( d2kFN_Delta*(i_den%kf_nuc - i_den%delta)**2 &
    !                 & - 2._pr*(1._pr-d1kFN_Delta)**2*(i_den%kf_nuc - i_den%delta) ) )         
    !       endif
    !       d2kFN_rhoB = d2kFN_rhoN + d2kFN_rhoQ
    !       d2nB_rhoB = d2kFN_rhoB*d1nB_kFN**2 + (d1kFN_rhoN+d1kFN_rhoQ)*d2nB_kFN
    !       o_eosq0%K_kin = 9._pr*i_den%n_b*d2nB_rhoB
    d2kFN_nN = 2._pr * i_den%kf_n / CST_pi2
    d2z_fN1 = 8._pr * zN1 * (2._pr+3._pr*zN1**2) / dsqrt(1._pr+zN1**2)
    d2kFN_rhokin = C_2 * CST_hbc * CST_mnuc2**2 * d2z_fN1
    d2nB_kFN = - d1nB_kFN**3 * d2kFN_nN
    if (i_den%kf_d.gt.0._pr) then
       d2kFN_Delta = 6._pr * i_coef%qyc_LQYC**3 / CST_hbc**3 / i_den%kf_n**4
       d2kFN_nN = d2kFN_nN - 2._pr * (  i_den%kf_n_min ) * ( 1._pr &
            & - d1kFN_Delta)**2 / CST_pi2 &
            & + d2kFN_Delta / CST_pi2 * (  i_den%kf_n_min )**2
       d2kFN_nQ = 3._pr * i_den%kf_d * ( 1._pr - d1kFN_Delta )**2 / CST_pi2 / CST_Nc**2 &
            & - 1.5_pr * i_den%kf_d**2 * d2kFN_Delta / CST_pi2 / CST_Nc
       d2z_fQu = 8._pr * zQu * (2._pr+3._pr*zQu**2) / dsqrt(1._pr+zQu**2)
       d2z_fQd = 8._pr * zQd * (2._pr+3._pr*zQd**2) / dsqrt(1._pr+zQd**2)
       d2z_fN2 = 8._pr * zN2 * (2._pr+3._pr*zN2**2) / dsqrt(1._pr+zN2**2)
       d2kFN_rhokin = d2kFN_rhokin + C_2 * &
            & ( - CST_hbc * CST_mnuc2**2 * d2z_fN2 * (1._pr - d1kFN_Delta)**2 &
            & + CST_mnuc2**3 * d1z_fN2 * d2kFN_Delta &
            & + CST_hbc * CST_mqc2**2 * ( d2z_fQu / 2._pr**CST_p23 + d2z_fQd ) * (1 &
            & - d1kFN_Delta)**2 / CST_Nc &
            & - CST_mqc2**3 * ( d1z_fQu / 2._pr**CST_p13 + d1z_fQd ) * d2kFN_Delta )
       d2nB_kFN = - d1nB_kFN**3 * ( d2kFN_nN + d2kFN_nQ )
    endif
    o_eosq0%K_kin_b = 9._pr * i_den%n_b * ( d2kFN_rhokin * d1nB_kFN**2 &
         & + d1kFN_rhokin * d2nB_kFN )
    ! Potential term
    d2kFN_pot = ( 2._pr*xat /0.16 + 6._pr*xbt * i_den%n_n/(0.16)**2 ) * d1kFN_nN**2 + &
         & d1kFN_pot / d1kFN_nN * d2kFN_nN
    o_eosq0%K_pot_b = 9._pr * i_den%n_b * ( d2kFN_pot * d1nB_kFN**2 + d1kFN_pot * d2nB_kFN )
    ! Total
    o_eosq0%K_b = o_eosq0%K_kin_b + o_eosq0%K_pot_b
    !
    ! Enthalpy
    !
    o_eosq0%h_b = ( o_eosq0%rho_b + o_eosq0%pre_b ) / i_den%n_b 
    !
    ! sound velocity
    !
    o_eosq0%cs2_b = o_eosq0%K_b / ( 9._pr * o_eosq0%h_b )
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0Qyc_setup_matter_NM
  !
  !
  ! ---------------------
  ! Asymmetric matter
  ! ---------------------
  !
  subroutine matterBarT0Qyc_setup_matter_AM(i_coef,i_den,i_opt_beta,i_eosb0,o_eosq0)

    implicit none

    ! input variables
    type (matterBarT0All_coef),     intent(in)  :: i_coef
    type (matterBarT0All_den),      intent(in)  :: i_den
    logical,                        intent(in)  :: i_opt_beta
    type (matterBarT0All_thermo),  intent(in)  :: i_eosb0
    ! output variables
    type (matterBarT0All_thermo),   intent(out) :: o_eosq0
    ! local variables
    real (kind=pr)                   :: coefC
    real (kind=pr)                   :: zN1, zN2, zP1, zP2, zQd, zQu, zQ, zS
    real (kind=pr)                   :: fN1, fN2, fP1, fP2, fQd, fQu, fS
    real (kind=pr)                   :: d1kFN_rhokin, d1nB_kFN, d1kFN_nN, d1kFN_nQ, d1kFN_Delta, d1kFN_pot
    real (kind=pr)                   :: d2kFN_rhokin, d2nB_kFN, d2kFN_nN, d2kFN_nQ, d2kFN_Delta, d2kFN_pot
    real (kind=pr)                   :: C_2, C_4
    real (kind=pr)                   :: d1z_fQu, d1z_fQd, d1z_fN1, d1z_fN2, d1z_fP1, d1z_fP2
    real (kind=pr)                   :: d2z_fQu, d2z_fQd, d2z_fN1, d2z_fN2, d2z_fP1, d2z_fP2
    real (kind=pr)                   :: fN, fQ
    real (kind=pr)                   :: xat, xbt
    real (kind=pr)                   :: d1kFN_rhoN, d1nN_rhoN, d1nN_kFN, d1deltaN_rhoN, d1nN_pot, d1deltaN_pot,d1nB_nN
    real (kind=pr)                   :: d1kFN_kFQ, d1kFQ_rhoQ, d1nQ_rhoQ, d1nQ_kFQ, d1deltaQ_rhoQ
    real (kind=pr)                   :: d1nB_rhoN, d1nB_pot, d1nB_rhoQ, d1kFN_rhoQ
    real (kind=pr)                   :: d2kFN_rhoN, d2kFQ_rhoQ, d2kFN_kFQ, d2kFN_rhoQ
    real (kind=pr)                   :: d2kFN_rhoB, d2nB_rhoB,d2nNnB_kfN,d2nB_nN
    real (kind=pr)                   :: xtest
    logical                          :: include_potential_energy
    real (kind=pr)                   :: d1nB_kFn1, d1nB_kFp1, d1nB_kFn2, d1nB_kFp2, d1nB_kFu, d1nB_kFd
    real (kind=pr)                   :: mu_B_kin, mu_I_kin, mu_B_pot, mu_I_pot  
    !
    !
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    include_potential_energy=.true. ! Switch on/off the nuclear potential contribution. Development purpose only
    !
    ! Coefficient for the relativitic Fermi gas Energy
    coefC = 1.0_pr / (8.0_pr * CST_pi2 * CST_hbc**3)
    C_2 = coefC * CST_hbc
    C_4 = 2._pr * C_2
    !
    !
    !o_eosq0%ms_n=i_eosb0%ms_n ! effective masses (irrelevant here ,but not defined elsewhere otherwise)
    !o_eosq0%ms_p=i_eosb0%ms_p
    o_eosq0%ms_n=1.0 
    o_eosq0%ms_p=1.0
    !
    !
    ! *******************************************************************************************
    ! ************************************* ENERGY DENSITY ************************************** 
    ! *******************************************************************************************
    !
    ! ****** KINETIC PART ******
    !
    ! ****** Nucleons **********
    !
    ! Relativistic neutron contribution to the energy density
    zN1 = CST_hbc * i_den%kf_n / CST_mnuc2
    fN1 = coefC * (CST_mnuc2)**4 * ( zN1*(1._pr+2._pr*zN1**2)*dsqrt(1._pr+zN1**2) &
         & - dlog(zN1+dsqrt(1._pr+zN1**2)) )
    zN2 = 0._pr
    fN2 = 0._pr
    if ( i_den%kf_nuc_min.gt.0._pr) then
       zN2 = CST_hbc * ( i_den%kf_n - i_den%delta*(1._pr + i_den%d_nuc)**CST_p13 ) &
            & / CST_mnuc2
       fN2 = coefC * (CST_mnuc2)**4 * ( zN2*(1._pr+2._pr*zN2**2)*dsqrt(1._pr+zN2**2) &
            & - dlog(zN2+dsqrt(1._pr+zN2**2)) )
    endif
    ! Relativistic proton contribution to the energy density
    zP1 = CST_hbc * i_den%kf_p / CST_mnuc2
    fP1 = coefC * (CST_mnuc2)**4 * ( zP1*(1._pr+2._pr*zP1**2)*dsqrt(1._pr+zP1**2) &
         & - dlog(zP1+dsqrt(1._pr+zP1**2)) )
    zP2 = 0._pr
    fP2 = 0._pr
    if ( i_den%kf_nuc_min.gt.0._pr) then
       zP2 = CST_hbc * ( i_den%kf_p - i_den%delta*(1._pr - i_den%d_nuc)**CST_p13 ) &
            & / CST_mnuc2
       fP2 = coefC * (CST_mnuc2)**4 * ( zP2*(1._pr+2._pr*zP2**2)*dsqrt(1._pr+zP2**2) &
            & - dlog(zP2+dsqrt(1._pr+zP2**2)) )
    endif
    !
    !
    fN = fN1 - fN2 + fP1 - fP2  
    o_eosq0%rho_kin_nuc = fN  ! Total nucleon kinetic energy
    o_eosq0%rho_kin_noq = fN1 + fP1 ! Total kinetic energy if quarks were not here
    !
    !
    ! ****** Quarks **********
    !
    ! quark contribution to the energy density
    !
    fQd = 0._pr
    fQu = 0._pr
    !
    if (i_den%kf_d.gt.0._pr) then  
       zQd = CST_hbc * i_den%kf_d / CST_mqc2
       fQd = CST_Nc * coefC * (CST_mqc2)**4 * ( zQd*(1._pr+2._pr*zQd**2)*dsqrt(1._pr+zQd**2) &
            & - dlog(zQd+dsqrt(1._pr+zQd**2)) )
       zQu = CST_hbc * i_den%kf_u / CST_mqc2
       fQu = CST_Nc * coefC * (CST_mqc2)**4 * ( zQu*(1._pr+2._pr*zQu**2)*dsqrt(1._pr+zQu**2) &
            & - dlog(zQu+dsqrt(1._pr+zQu**2)) )
    endif
    !
    fQ = fQu + fQd
    !
    !
    if (.not.i_opt_beta) then
        o_eosq0%rho_kin_q = fQ   ! Total kinetic energy of the quark shell
        o_eosq0%rho_kin_b = o_eosq0%rho_kin_nuc + o_eosq0%rho_kin_q  !Total kinetic energy of nucleons + quarks
        !
        !
        ! ****** POTENTIAL PART ******
        !
        !
        o_eosq0%rho_pot_nuc = i_eosb0%epot2v_nuc    ! Potential energy density from the meta model 
        o_eosq0%rho_pot_noq = o_eosq0%rho_pot_nuc   ! This does not work; densities are not consistent with each other 
        o_eosq0%rho_pot_b   = o_eosq0%rho_pot_nuc   
        !
        ! 
        ! ****** TOTAL ENERGY DENSITY ******
        !
        !
        if (include_potential_energy.eqv..true.) then
                o_eosq0%rho_b   = o_eosq0%rho_kin_b + o_eosq0%rho_pot_b  ! Total energy density
                o_eosq0%rho_nuc = o_eosq0%rho_kin_nuc + o_eosq0%rho_pot_nuc 
                o_eosq0%rho_noq = o_eosq0%rho_kin_noq + o_eosq0%rho_pot_noq ! Not consistent
        else
                o_eosq0%rho_b   = o_eosq0%rho_kin_b 
                o_eosq0%rho_nuc = o_eosq0%rho_kin_nuc
                o_eosq0%rho_noq = o_eosq0%rho_kin_noq
        endif 

        !
        !
        ! ****** BINDING ENERGY DENSITY ******
        !
        !
        o_eosq0%e2v_b = o_eosq0%rho_b - i_den%n_b * CST_mnuc2 ! Binding energy density
        o_eosq0%e2v_nuc = o_eosq0%rho_nuc - i_den%n_nuc * CST_mnuc2  
        o_eosq0%e2v_q = o_eosq0%rho_q - i_den%n_q * CST_mqc2 
        !
        !
        ! ****** ENERGY PER PARTICLE ******
        !
        !
        o_eosq0%e2a_b = o_eosq0%e2v_b / i_den%n_b  ! Binding energy per particle
        o_eosq0%e2a_nuc = o_eosq0%e2v_nuc / i_den%n_nuc  
        o_eosq0%e2a_q = o_eosq0%e2v_q / i_den%n_q  
        !
        ! no quarks
        !
        o_eosq0%e2v_noq = o_eosq0%rho_noq - i_den%n_nuc * CST_mnuc2! Not consistent
        o_eosq0%e2a_noq = o_eosq0%e2v_noq / i_den%n_nuc! Not consistent
        !
        !
        ! ****** MEAN FIELD ******
        !
        o_eosq0%umf_n  = 0.0_pr ! No mean field contribution 
        o_eosq0%umf_p  = 0.0_pr
    endif
    !
    ! *******************************************************************************************
    ! ************************************* SYMMETRY ENERGY *************************************
    ! *******************************************************************************************
    !
    !
    !
    ! esym --> Difference of the energy per particle of pure NM - energy per particle of SM
    ! esym2 --> Quadratic term in the delta expansion of the energy per particle around delta=0 (delta = isospin asymmetry)
    ! Both quantities do not depend on delta
    ! esym2 is related to the chemical potentials by the relationship : esym2 = lim_{delta->0} (mu_n-mu_p)/(4*delta)
    !
    ! ****** ESYM ******
    !
    if (.not.i_opt_beta) then
        o_eosq0%esym_nuc  = 0._pr
        o_eosq0%esym_b  = 0._pr
        o_eosq0%esym_q  = 0._pr
        
        zS = 2._pr**CST_p13*CST_hbc * i_den%kf_nuc / CST_mnuc2
        fS = coefC * (CST_mnuc2)**4 * (zS*(1._pr+2._pr*zS**2)*dsqrt(1._pr+zS**2) &
             & - dlog(zS+dsqrt(1._pr+zS**2)) )
        o_eosq0%esym_nuc = o_eosq0%esym_nuc + fS/i_den%n_b ! PNM contribution
        o_eosq0%esym_b = o_eosq0%esym_b + fS/i_den%n_b
        !
        zS = CST_hbc * i_den%kf_nuc / CST_mnuc2
        fS = coefC * (CST_mnuc2)**4 * (zS*(1._pr+2._pr*zS**2)*dsqrt(1._pr+zS**2) &
             & - dlog(zS+dsqrt(1._pr+zS**2)) )
        o_eosq0%esym_nuc = o_eosq0%esym_nuc -2._pr*fS/i_den%n_b ! SM contribution
        o_eosq0%esym_b = o_eosq0%esym_b - 2._pr*fS/i_den%n_b
        !
        if (i_den%kf_nuc_min.gt.0._pr) then
            !
            zS = 2._pr**CST_p13*CST_hbc * i_den%kf_nuc_min / CST_mnuc2
            fS = coefC * (CST_mnuc2)**4 * (zS*(1._pr+2._pr*zS**2)*dsqrt(1._pr+zS**2) &
               & - dlog(zS+dsqrt(1._pr+zS**2)) )
            o_eosq0%esym_nuc = o_eosq0%esym_nuc - fS/i_den%n_b ! PNM min shell contribution
            o_eosq0%esym_b = o_eosq0%esym_b - fS/i_den%n_b
            !
            zS = CST_hbc * i_den%kf_nuc_min / CST_mnuc2
            fS = coefC * (CST_mnuc2)**4 * (zS*(1._pr+2._pr*zS**2)*dsqrt(1._pr+zS**2) &
               & - dlog(zS+dsqrt(1._pr+zS**2)) )
            o_eosq0%esym_nuc = o_eosq0%esym_nuc +2._pr*fS/i_den%n_b ! SM min shell contribution
            o_eosq0%esym_b = o_eosq0%esym_b +2._pr* fS/i_den%n_b
            !
            zS = (1._pr+1._pr/CST_Nc)**CST_p13*CST_hbc * i_den%kf_q / CST_mqc2
            fS = coefC * CST_Nc*(CST_mqc2)**4 * (zS*(1._pr+2._pr*zS**2)*dsqrt(1._pr+zS**2) &
               & - dlog(zS+dsqrt(1._pr+zS**2)) )
            o_eosq0%esym_b = o_eosq0%esym_b + fS/i_den%n_b  ! PNM down quark contribution
            o_eosq0%esym_q = o_eosq0%esym_q + fS/i_den%n_b  
            !
            zS = (1._pr-1._pr/CST_Nc)**CST_p13*CST_hbc * i_den%kf_q / CST_mqc2
            fS = coefC * CST_Nc*(CST_mqc2)**4 * (zS*(1._pr+2._pr*zS**2)*dsqrt(1._pr+zS**2) &
               & - dlog(zS+dsqrt(1._pr+zS**2)) )
            o_eosq0%esym_b = o_eosq0%esym_b + fS/i_den%n_b  ! PNM up quark contribution
            o_eosq0%esym_q = o_eosq0%esym_q + fS/i_den%n_b  
            !
            zS = CST_hbc * i_den%kf_q / CST_mqc2
            fS = coefC * CST_Nc*(CST_mqc2)**4 * (zS*(1._pr+2._pr*zS**2)*dsqrt(1._pr+zS**2) &
               & - dlog(zS+dsqrt(1._pr+zS**2)) )
            o_eosq0%esym_b = o_eosq0%esym_b - 2._pr*fS/i_den%n_b  ! SM quark contribution
            o_eosq0%esym_q = o_eosq0%esym_q -2._pr*fS/i_den%n_b  
        endif
        !
        if (include_potential_energy.eqv..true.) then
                o_eosq0%esym_nuc = o_eosq0%esym_nuc+i_eosb0%esympot_nuc  ! Add kinetic and potential terms
                o_eosq0%esym_b = o_eosq0%esym_b+i_eosb0%esympot_nuc
        else
                o_eosq0%esym_nuc = o_eosq0%esym_nuc  ! Kinetic term only
                o_eosq0%esym_b = o_eosq0%esym_b
        endif
        !
        ! ****** ESYM2 ******
        !
        if (i_den%kf_nuc_min.gt.0._pr) then
            o_eosq0%esym2_b = CST_hbc**2/9._pr/CST_pi2/i_den%n_b *(i_den%kf_nuc**5/dsqrt(i_den%kf_nuc**2*CST_hbc**2+CST_mnuc2**2)&
                 & - i_den%kf_nuc_min**5/dsqrt(i_den%kf_nuc_min**2*CST_hbc**2+CST_mnuc2**2)&
                 & + i_den%kf_q**5/dsqrt(i_den%kf_q**2*CST_hbc**2+CST_mqc2**2)/CST_Nc)  !Kinetic part nuc + quark
            o_eosq0%esym2_nuc = CST_hbc**2/9._pr/CST_pi2/i_den%n_b *(i_den%kf_nuc**5/dsqrt(i_den%kf_nuc**2*CST_hbc**2+CST_mnuc2**2)&
                 & - i_den%kf_nuc_min**5/dsqrt(i_den%kf_nuc_min**2*CST_hbc**2+CST_mnuc2**2)) !Kinetic part only nuc
            o_eosq0%esym2_q = CST_hbc**2/9._pr/CST_pi2/i_den%n_b *i_den%kf_q**5/dsqrt(i_den%kf_q**2*CST_hbc**2+CST_mqc2**2)/CST_Nc
            !Kinetic part only quarks
        else
            o_eosq0%esym2_nuc = CST_hbc**2/9._pr/CST_pi2/i_den%n_b *(i_den%kf_nuc**5/dsqrt(i_den%kf_nuc**2*CST_hbc**2+CST_mnuc2**2))
            o_eosq0%esym2_b = o_eosq0%esym2_nuc
            o_eosq0%esym2_q = 0._pr
        endif
        if (include_potential_energy.eqv..true.) then
                o_eosq0%esym2_b = o_eosq0%esym2_b + i_eosb0%esym2pot_nuc ! Total symmetry energy 
                o_eosq0%esym2_nuc = o_eosq0%esym2_nuc + i_eosb0%esym2pot_nuc 
        endif
    endif
    !
    !
    ! *******************************************************************************************
    ! *********************************** CHEMICAL POTENTIALS ***********************************
    ! *******************************************************************************************
    !
    !
    ! ****************************** PRELIMINARY CALCULATIONS ***********************************
    !
    !
    d1z_fN1 = 8._pr*zN1**2*dsqrt(1._pr+zN1**2)
    d1z_fP1 = 8._pr*zP1**2*dsqrt(1._pr+zP1**2)
    d1kFN_rhoN = coefC*CST_hbc*CST_mnuc2**3 * ( (1._pr+i_den%d_nuc)**CST_p13 * d1z_fN1 &
         & + (1._pr-i_den%d_nuc)**CST_p13 * d1z_fP1 ) 
    d1nN_kFN = CST_pi2/2._pr / i_den%kf_nuc**2
    d1nB_kFN = d1nN_kFN
    if (i_coef%chempot_version.eq."noqtypo".or.i_coef%chempot_version.eq."NOQTYPO") then
    !
    !
    ! Previous way of calculating d1delta_rhoN. Does not work if delta = 1 or -1, the specific if clauses are simply wrong 
    ! Mistake in the last line that only matters in asymmetric matter. Correction : d1z_fN1 -> d1z_fN2  &   d1z_fP1 -> d1z_fP2
    !
    !
        if ( i_den%d_nuc.eq.1._pr) then
               write(*,*) "Warning, wrong evaluation at delta = 1 for chempot_version = noqtypo"
               d1deltaN_rhoN = coefC*CST_hbc*CST_mnuc2**3 * i_den%kf_nuc/3._pr &
                    & / (1._pr+i_den%d_nuc)**CST_p23 * d1z_fN1
        elseif ( i_den%d_nuc.eq.-1._pr) then
               write(*,*) "Warning, wrong evaluation at delta = -1 for chempot_version = noqtypo"
               d1deltaN_rhoN = -coefC*CST_hbc*CST_mnuc2**3 * i_den%kf_nuc/3._pr &
                    & / (1._pr-i_den%d_nuc)**CST_p23 * d1z_fP1 
        else
               d1deltaN_rhoN = coefC*CST_hbc*CST_mnuc2**3 * i_den%kf_nuc/3._pr * ( d1z_fN1 &
                    & / (1._pr+i_den%d_nuc)**CST_p23 &
                    & - d1z_fP1 / (1._pr-i_den%d_nuc)**CST_p23 )
        endif
        if (i_den%kf_nuc_min.gt.0._pr) then
                if ( i_den%d_nuc.eq.1._pr) then
                        d1deltaN_rhoN = d1deltaN_rhoN &
                                & - coefC*CST_hbc*CST_mnuc2**3 * i_den%kf_nuc_min/3._pr &
                                & / (1._pr+i_den%d_nuc)**CST_p23 * d1z_fN1
                elseif ( i_den%d_nuc.eq.-1._pr) then
                        d1deltaN_rhoN = d1deltaN_rhoN &
                                & + coefC*CST_hbc*CST_mnuc2**3 * i_den%kf_nuc_min/3._pr &
                                & / (1._pr-i_den%d_nuc)**CST_p23 * d1z_fP1 
                else
                        d1deltaN_rhoN = d1deltaN_rhoN - coefC*CST_hbc*CST_mnuc2**3 * i_den%kf_nuc_min/3._pr &
                                & * ( d1z_fN1 / (1._pr+i_den%d_nuc)**CST_p23 - d1z_fP1 &
                                & / (1._pr-i_den%d_nuc)**CST_p23 )
                endif
        endif
    else
            !
            ! Correct way of calculating d1deltaN_rhoN
            ! Does work if delta = 1 or -1
            ! 
            !
        d1deltaN_rhoN = 1._pr/3._pr/CST_pi2*i_den%kf_nuc**3*(dsqrt(i_den%kf_n**2*CST_hbc**2+CST_mnuc2**2) &
                 & - dsqrt(i_den%kf_p**2*CST_hbc**2+CST_mnuc2**2)) 
    endif
    if (i_den%kf_nuc_min.gt.0._pr) then 
       d1kFN_Delta = -2._pr*i_coef%qyc_LQYC**3 / CST_hbc**3 / i_den%kf_nuc**3 ! Derivative of the shell width wrt kFN 
       d1z_fN2 = 8._pr*zN2**2*dsqrt(1._pr+zN2**2)  
       d1z_fP2 = 8._pr*zP2**2*dsqrt(1._pr+zP2**2) 
       d1kFN_rhoN = d1kFN_rhoN - coefC*CST_hbc*CST_mnuc2**3 * (1._pr-d1kFN_Delta) &
            & * ( (1._pr+i_den%d_nuc)**CST_p13 * d1z_fN2 &
            & + (1._pr-i_den%d_nuc)**CST_p13 * d1z_fP2 )
       d1nN_kFN = CST_pi2/2._pr / (i_den%kf_nuc**2 - (1._pr-d1kFN_Delta) &
            & * (i_den%kf_nuc_min)**2 )                           ! Derivative of kFN wrt nucleon density ; In fm^2
       d1nB_kfN = CST_pi2/(2._pr * (i_den%kf_nuc**2- (1._pr -d1kFN_Delta) &
            &  *(1._pr - 1._pr/CST_Nc**3)*i_den%kf_nuc_min**2))   ! Derivative of kFN wrt baryon density ; In fm^2
       if (i_coef%chempot_version.ne."noqtypo".and.i_coef%chempot_version.ne."NOQTYPO") then
            !
            ! Correct way of calculating d1deltaN_rhoN
            ! Does work if delta = 1 or -1
            !
         d1deltaN_rhoN = d1deltaN_rhoN -  1._pr/3._pr/CST_pi2*i_den%kf_nuc_min**3*(dsqrt(i_den%kf_n_min**2*CST_hbc**2+CST_mnuc2**2) &
                & - dsqrt(i_den%kf_p_min**2*CST_hbc**2+CST_mnuc2**2)) 
       endif
    endif      
    d1kFN_rhoQ = 0._pr
    d1kFQ_rhoQ = 0._pr 
    d1nQ_kFQ = 0._pr
    d1deltaQ_rhoQ = 0._pr
    if (i_den%kf_nuc_min.gt.0._pr) then
       d1z_fQd = 8._pr*zQd**2*dsqrt(1._pr+zQd**2)
       d1z_fQu = 8._pr*zQu**2*dsqrt(1._pr+zQu**2) 
       d1kFN_kFQ = (1._pr-d1kFN_Delta)/CST_Nc
       d1kFQ_rhoQ = CST_Nc*coefC*CST_hbc*CST_mqc2**3 * ( (1._pr+i_den%d_q)**CST_p13 &
            & * d1z_fQd  + (1._pr-i_den%d_q)**CST_p13 * d1z_fQu )
       d1kFN_rhoQ = d1kFQ_rhoQ*d1kFN_kFQ
       d1nQ_kFQ = CST_pi2/2._pr /CST_Nc/i_den%kf_q**2
       d1deltaQ_rhoQ = CST_Nc*coefC*CST_hbc*CST_mqc2**3 * i_den%kf_q/3._pr * &
            & ( d1z_fQd / (1._pr+i_den%d_q)**CST_p23 &
            & - d1z_fQu / (1._pr-i_den%d_q)**CST_p23 )
    endif
    if (i_den%kf_nuc_min.gt.0._pr) then ! Calculations from Antoine
            d1nB_kFn1 = - i_den%d_nuc/(3._pr * i_den%n_b)*i_den%kf_nuc**3 &
                 & + (1._pr+i_den%d_nuc)*i_den%kf_nuc**2 * d1nB_kfN ! kFn**2 times the derivative of kF_n wrt n_B
            d1nB_kFp1 = i_den%d_nuc/(3._pr * i_den%n_b)*i_den%kf_nuc**3 &
                 & + (1._pr-i_den%d_nuc)*i_den%kf_nuc**2 * d1nB_kfN ! kFp**2 times the derivative of kF_p wrt n_B
            d1nB_kFn2 = - i_den%d_nuc/(3._pr * i_den%n_b)*i_den%kf_nuc_min**3 &
                 & + (1._pr+i_den%d_nuc)*i_den%kf_nuc_min**2 * d1nB_kfN*(1._pr-d1kFN_Delta) ! kFn_min**2 times the derivative of kF_n_min wrt n_B
            d1nB_kFp2 =  i_den%d_nuc/(3._pr * i_den%n_b)*i_den%kf_nuc_min**3 &
                 & + (1._pr-i_den%d_nuc)*i_den%kf_nuc_min**2 * d1nB_kfN*(1._pr-d1kFN_Delta) ! kFp_min**2 times the derivative of kF_p_min wrt n_B
            d1nB_kFd = - i_den%d_q/(3._pr * i_den%n_b)*i_den%kf_q**3 &
                 & + (1._pr+i_den%d_q)*i_den%kf_q**2 * d1nB_kfN*(1._pr - d1kFN_Delta)/CST_Nc !kFd**2 times the derivative of kF_u wrt n_B
            d1nB_kFu = i_den%d_q/(3._pr * i_den%n_b)*i_den%kf_q**3 &
                 & + (1._pr-i_den%d_q)*i_den%kf_q**2 * d1nB_kfN *(1._pr - d1kFN_Delta)/CST_Nc! kFu**2 times the derivative of kF_d wrt n_B
            mu_B_kin = 1._pr/CST_pi2*(d1nB_kFn1*dsqrt(i_den%kf_n**2*CST_hbc**2 + CST_mnuc2**2) &
                 &    +d1nB_kFp1*dsqrt(i_den%kf_p**2*CST_hbc**2 + CST_mnuc2**2) &
                 &    -d1nB_kFn2*dsqrt(i_den%kf_n_min**2*CST_hbc**2 + CST_mnuc2**2) &
                 &    -d1nB_kFp2*dsqrt(i_den%kf_p_min**2*CST_hbc**2 + CST_mnuc2**2) &
                 &    +CST_Nc*d1nB_kFd*dsqrt(i_den%kf_d**2*CST_hbc**2 + CST_mqc2**2) &
                 &    +CST_Nc*d1nB_kFu*dsqrt(i_den%kf_u**2*CST_hbc**2 + CST_mqc2**2)) ! Baryon chemical potential at fixed
                                                                                      !  isospin density
            mu_I_kin = 2._pr/CST_pi2/i_den%n_b/3._pr * (i_den%kf_nuc**3*dsqrt(i_den%kf_n**2*CST_hbc**2+CST_mnuc2**2)&
                 &    -i_den%kf_nuc**3 *dsqrt(i_den%kf_p**2*CST_hbc**2+CST_mnuc2**2)&  
                 &    -i_den%kf_nuc_min**3 *dsqrt(i_den%kf_n_min**2*CST_hbc**2+CST_mnuc2**2)&  
                 &    +i_den%kf_nuc_min**3 *dsqrt(i_den%kf_p_min**2*CST_hbc**2+CST_mnuc2**2)&  
                 &    +i_den%kf_q**3 *dsqrt(i_den%kf_d**2*CST_hbc**2+CST_mqc2**2)&  
                 &    -i_den%kf_q**3 *dsqrt(i_den%kf_u**2*CST_hbc**2+CST_mqc2**2)) !Isospin chemical potential at fixed baryon
                                                                                   !density
    else
        mu_B_kin = 0.5_pr*(dsqrt(CST_hbc**2*i_den%kf_n**2 + CST_mnuc2**2)+dsqrt(CST_hbc**2*i_den%kf_p**2 + CST_mnuc2**2))
        mu_I_kin = dsqrt(CST_hbc**2*i_den%kf_n**2 + CST_mnuc2**2)-dsqrt(CST_hbc**2*i_den%kf_p**2 + CST_mnuc2**2)
        ! The expressions are simple if quarks are not there
    endif
    d1nN_rhoN = d1nN_kFN*d1kFN_rhoN  ! All these derivatives at constant asymmetry
    d1nB_rhoN = d1nB_kFN*d1kFN_rhoN 
    d1nB_rhoQ = d1nB_kFN*d1kFN_rhoQ
    d1nQ_rhoQ = d1kFQ_rhoQ * d1nQ_kFQ
    d1nB_nN   = d1nB_kfN/d1nN_kfN
    !
    !
    ! ************ KINETIC PART **************
    !
    ! ************ Proton/neutron ************
    !
    select case (trim(adjustl(i_coef%chempot_version)))

    case ("noq____","NOQ____","noqtypo","NOQTYPO")
            o_eosq0%mu_kin_n = d1nN_rhoN + (1._pr-i_den%d_nuc)/i_den%n_nuc * d1deltaN_rhoN  
            o_eosq0%mu_kin_p = d1nN_rhoN - (1._pr+i_den%d_nuc)/i_den%n_nuc * d1deltaN_rhoN  
            o_eosq0%mu_kin_np = 2._pr * d1deltaN_rhoN / i_den%n_nuc  ! Difference between the two chemical potentials
    case ("thermo_","THERMO_")
            o_eosq0%mu_kin_n = mu_B_kin + mu_I_kin/2._pr 
            o_eosq0%mu_kin_p = mu_B_kin - mu_I_kin/2._pr 
            o_eosq0%mu_kin_np = mu_I_kin
    case ("fermi__","FERMI__")
            o_eosq0%mu_kin_n = i_den%EF_n  ! Fermi energy
            o_eosq0%mu_kin_p = i_den%EF_p 
            o_eosq0%mu_kin_np = o_eosq0%mu_kin_n - o_eosq0%mu_kin_p
    case default
            write (*,*) "chempot_version = " , i_coef%chempot_version
            stop "Unknown option for chempot_version"
    end select
    
    ! ************ Baryon *******************
    !
    o_eosq0%mu_kin_b = d1nB_rhoN + d1nB_rhoQ ! Chemical potential at constant asymmetry
    !o_eosq0%mu_kin_b = mu_B_kin + 0.5_pr*i_den%d_nuc*mu_I_kin  ! This line also works                                       
    !
    ! ********** POTENTIAL PART *************
    !
    d1nN_pot = i_eosb0%mu_pot_is ! Derivative of the potential energy density wrt to n_nuc at constant asymmetry
    d1nB_pot = i_eosb0%mu_pot_is * d1nB_nN ! Derivative of the potential energy density wrt to n_B at constant asymmetry
    d1deltaN_pot = 0.5_pr * i_den%n_nuc * i_eosb0%mu_pot_np ! Derivative of the potential energy density wrt asymmetry at constant nB
    mu_B_pot = d1nB_pot - i_den%d_nuc/i_den%n_b*d1deltaN_pot
    mu_I_pot = 2._pr/i_den%n_b*d1deltaN_pot
    !
    ! ************ Proton/neutron ************
    !
    select case (trim(adjustl(i_coef%chempot_version)))
    case ("noq____","NOQ____","noqtypo","NOQTYPO")
        o_eosq0%mu_pot_n = i_eosb0%mu_pot_n 
        o_eosq0%mu_pot_p = i_eosb0%mu_pot_p 
        o_eosq0%mu_pot_np = i_eosb0%mu_pot_np 
    case ("thermo_","THERMO_")
        o_eosq0%mu_pot_n = mu_B_pot + mu_I_pot/2._pr 
        o_eosq0%mu_pot_p = mu_B_pot - mu_I_pot/2._pr 
        o_eosq0%mu_pot_np = mu_I_pot
    case ("fermi__","FERMI__")
       ! o_eosq0%mu_pot_n = i_eosb0%mu_pot_n 
       ! o_eosq0%mu_pot_p = i_eosb0%mu_pot_p 
       ! o_eosq0%mu_pot_np = i_eosb0%mu_pot_np 
        o_eosq0%mu_pot_n = 0._pr  
        o_eosq0%mu_pot_p = 0._pr
        o_eosq0%mu_pot_np = 0._pr
    end select
    !
    !
    ! ************ Baryon *******************
    !
    
    o_eosq0%mu_pot_b = d1nB_pot ! Chemical potential at constant asymmetry
    !o_eosq0%mu_pot_b = mu_B_pot + 0.5_pr*i_den%d_nuc*mu_I_pot   ! This line also works

    !
    !
    ! ************ TOTAL *******************
    !  
    !
    if (include_potential_energy.eqv..true.) then
        o_eosq0%mu_b = o_eosq0%mu_kin_b + o_eosq0%mu_pot_b ! Chemical potential at constant asymmetry
        !
        o_eosq0%mu_n = o_eosq0%mu_kin_n + o_eosq0%mu_pot_n ! Total neutron chemical potential
        o_eosq0%mu_p = o_eosq0%mu_kin_p + o_eosq0%mu_pot_p ! Total proton chemical potential
        o_eosq0%mu_np = o_eosq0%mu_kin_np + o_eosq0%mu_pot_np ! Total neutron/proton chemical potential difference
        !
        o_eosq0%mu_qp_n = dsqrt( CST_mnuc2**2 + (CST_hbc*i_den%kf_n)**2) + o_eosq0%mu_pot_n !Without quarks; this is inconsistent
        o_eosq0%mu_qp_p = dsqrt( CST_mnuc2**2 + (CST_hbc*i_den%kf_p)**2) + o_eosq0%mu_pot_p
    else
        o_eosq0%mu_b = o_eosq0%mu_kin_b 
        !
        o_eosq0%mu_n = o_eosq0%mu_kin_n 
        o_eosq0%mu_p = o_eosq0%mu_kin_p
        o_eosq0%mu_np = o_eosq0%mu_kin_np
        !
        o_eosq0%mu_qp_n = dsqrt( CST_mnuc2**2 + (CST_hbc*i_den%kf_n)**2) !Without quarks; this is inconsistent
        o_eosq0%mu_qp_p = dsqrt( CST_mnuc2**2 + (CST_hbc*i_den%kf_p)**2) 
    endif
    !
    !
    ! ****************************** QUARK CHEMICAL POTENTIALS ***********************************
    !
    o_eosq0%mu_d = 0._pr
    o_eosq0%mu_u = 0._pr
    o_eosq0%mu_s = 0._pr
    o_eosq0%mu_qp_d = 0._pr
    o_eosq0%mu_qp_u = 0._pr
    select case (trim(adjustl(i_coef%chempot_version)))
    case ("noq____","NOQ____","noqtypo","NOQTYPO","fermi__","FERMI__")
          ! o_eosq0%mu_d = d1nQ_rhoQ + (1._pr-i_den%d_q)/i_den%n_q * d1deltaQ_rhoQ
          ! o_eosq0%mu_u = d1nQ_rhoQ - (1._pr+i_den%d_q)/i_den%n_q * d1deltaQ_rhoQ 
           o_eosq0%mu_d = dsqrt(CST_hbc**2*i_den%kf_d**2+CST_mqc2**2)  ! Simpler version that gives the same result
           o_eosq0%mu_u = dsqrt(CST_hbc**2*i_den%kf_u**2+CST_mqc2**2)
           o_eosq0%mu_qp_u = CST_Nc * dsqrt( CST_mqc2**2 + (CST_hbc*i_den%kf_u)**2) !Not sure of what this should represent
           o_eosq0%mu_qp_d = CST_Nc * dsqrt( CST_mqc2**2 + (CST_hbc*i_den%kf_d)**2)
    case ("thermo_","THERMO_")
        o_eosq0%mu_d = o_eosq0%mu_b/CST_Nc + 0.5_pr*o_eosq0%mu_np    
        o_eosq0%mu_u = o_eosq0%mu_b/CST_Nc - 0.5_pr*o_eosq0%mu_np    
    end select
    !
    !
    o_eosq0%mu_s = o_eosq0%mu_b ! Improper ; use mu_s since mu_b is not passed to the wrapper
    !
    ! *******************************************************************************************
    ! ****************************************** NU *********************************************
    ! *******************************************************************************************
    !
    !
    o_eosq0%nu_n = o_eosq0%mu_n - CST_mnuc2
    o_eosq0%nu_p = o_eosq0%mu_p - CST_mnuc2
    o_eosq0%nu_np = o_eosq0%mu_np 
    o_eosq0%nu_u = o_eosq0%mu_u - CST_mqc2
    o_eosq0%nu_d = o_eosq0%mu_d - CST_mqc2
    o_eosq0%nu_s = 0._pr
    !
    !
    !
    ! *******************************************************************************************
    ! *************************************** PRESSURES *****************************************
    ! *******************************************************************************************
    !
    ! ************ PARTIAL PRESSURES *******************
    !
    ! Beware that the sum of the partial pressures is NOT equal to the total pressure
    !
    if (.not.i_opt_beta) then
        o_eosq0%pre_kin_nuc = i_den%n_n * o_eosq0%mu_kin_n + i_den%n_p * o_eosq0%mu_kin_p & !Kinetic pressure nucleons
             & - o_eosq0%rho_kin_nuc
        o_eosq0%pre_pot_nuc = i_den%n_n * o_eosq0%mu_pot_n + i_den%n_p * o_eosq0%mu_pot_p & !Potential pressure nucleons
             & - o_eosq0%rho_pot_nuc
        if (include_potential_energy.eqv..true.) then
                o_eosq0%pre_nuc = o_eosq0%pre_kin_nuc + o_eosq0%pre_pot_nuc ! Total nucleon pressure
        else
                o_eosq0%pre_nuc = o_eosq0%pre_kin_nuc
        endif
        o_eosq0%pre_qp_nuc =  i_den%n_n * o_eosq0%mu_qp_n + i_den%n_p * o_eosq0%mu_qp_p - o_eosq0%rho_nuc ! ??
        o_eosq0%pre_q = i_den%n_u * o_eosq0%mu_u + i_den%n_d * o_eosq0%mu_d - o_eosq0%rho_q ! Quark pressure
        !
        ! Note that this decomposition is spurious (the total pressure is not equal to the sum of quark and nucleon pressure)
        ! Can still be used as an indicator
        ! 
        ! ************ TOTAL PRESSURE *******************
        !
        !
        o_eosq0%pre_kin_b = i_den%n_b * o_eosq0%mu_kin_b - o_eosq0%rho_kin_b
        o_eosq0%pre_pot_b = i_den%n_b * o_eosq0%mu_pot_b - o_eosq0%rho_pot_b
        if (include_potential_energy.eqv..true.) then
                o_eosq0%pre_b = o_eosq0%pre_kin_b + o_eosq0%pre_pot_b
        else
                o_eosq0%pre_b = o_eosq0%pre_kin_b
        endif
    endif
    !
    !
    !
    ! *******************************************************************************************
    ! ************************************ SPEED OF SOUND  **************************************
    ! *******************************************************************************************
    !
    !
    ! ************ PRELIMINARY CALCULATIONS  *******************
    !
    !
    if (.not.i_opt_beta) then
         d2z_fN1 = 8._pr*zN1*(2._pr+3._pr*zN1**2)/dsqrt(1._pr+zN1**2)
         d2z_fP1 = 8._pr*zP1*(2._pr+3._pr*zP1**2)/dsqrt(1._pr+zP1**2)
         d2kFN_rhoN = coefC*CST_hbc**2*CST_mnuc2**2 * ( (1+i_den%d_nuc)**CST_p23 * d2z_fN1 &
              & + (1._pr-i_den%d_nuc)**CST_p23 * d2z_fP1 ) 
         d2kFN_rhoQ = 0._pr
         d2nB_kFN = -4._pr/CST_pi2*d1nB_kFN**3*i_den%kf_nuc
         d2kFN_nN = 4._pr/CST_pi2*i_den%kf_nuc
         d2nB_nN = 0._pr
         d2nNnB_kfN=d2nB_kFN
         if (i_den%kf_nuc_min.gt.0._pr) then
            d2z_fN2 = 8._pr*zN2*(2._pr+3._pr*zN2**2)/dsqrt(1._pr+zN2**2)
            d2z_fP2 = 8._pr*zP2*(2._pr+3._pr*zP2**2)/dsqrt(1._pr+zP2**2)
            d2z_fQd = 8._pr*zQd*(2._pr+3._pr*zQd**2)/dsqrt(1._pr+zQd**2)
            d2z_fQu = 8._pr*zQu*(2._pr+3._pr*zQu**2)/dsqrt(1._pr+zQu**2)
            d2kFN_Delta = 6._pr*i_coef%qyc_LQYC**3 / CST_hbc**3 / i_den%kf_nuc**4
            d2kFN_rhoN = d2kFN_rhoN &
                 & - coefC*CST_hbc**2*CST_mnuc2**2 *(1._pr-d1kFN_Delta)**2* ( &
                 & (1._pr+i_den%d_nuc)**CST_p23 * d2z_fN2 + (1._pr-i_den%d_nuc)**CST_p23 * d2z_fP2 ) &
                 & + coefC*CST_hbc*CST_mnuc2**3 *d2kFN_Delta* ( (1._pr+i_den%d_nuc)**CST_p13 * d1z_fN2 &
                 & + (1._pr-i_den%d_nuc)**CST_p13 * d1z_fP2 )
            d2kFQ_rhoQ = CST_Nc*coefC*CST_hbc**2*CST_mqc2**2 * ( (1._pr+i_den%d_nuc/CST_Nc)**CST_p23 &
                 & * d2z_fQd + (1._pr-i_den%d_nuc/CST_Nc)**CST_p23 * d2z_fQu )
            d2kFN_kFQ = -1._pr/CST_Nc*d2kFN_Delta
            d2kFN_rhoQ = d2kFQ_rhoQ*d1kFN_kFQ**2 + d1kFQ_rhoQ*d2kFN_kFQ
            d2kFN_nN = 2._pr/CST_pi2* ( 2._pr*i_den%kf_nuc + d2kFN_Delta*(i_den%kf_nuc_min)**2 &
                 & - 2._pr*(1._pr-d1kFN_Delta)**2*i_den%kf_nuc_min  )
            d2nB_kFN = -2._pr/CST_pi2*d1nB_kFN**3* ( 2._pr*i_den%kf_nuc &
                 & + (1._pr - 1._pr/CST_Nc**3)*( d2kFN_Delta*(i_den%kf_nuc_min)**2 &
                 & - 2._pr*(1._pr-d1kFN_Delta)**2*i_den%kf_nuc_min ) )
            d2nNnB_kFN = -d1nB_kfN*CST_pi2/2._pr*(2._pr*i_den%kf_nuc+d2kFN_Delta*i_den%kf_nuc_min**2 &
                 & -(1._pr-d1kFN_Delta)**2*2._pr*i_den%kf_nuc_min)/(i_den%kf_nuc**2-(1._pr-d1kfN_Delta)*i_den%kf_nuc_min**2)**2
            d2nB_nN = (d2nB_kFN*d1nN_kFN - d2nNnB_kFN*d1nB_kfN)/d1nN_kfN**2    
         endif
         d2kFN_rhoB = d2kFN_rhoN + d2kFN_rhoQ
         d2nB_rhoB = d2kFN_rhoB*d1nB_kFN**2 + (d1kFN_rhoN+d1kFN_rhoQ)*d2nB_kFN
         
         ! ************ INCOMPRESSIBILITY  *******************
         !
         !
         ! 
         o_eosq0%k_kin_b = 9._pr * i_den%n_b * d2nB_rhoB ! Kinetic contribution 
         !
         d2kFN_pot = i_eosb0%K_pot_nuc/9._pr/i_den%n_nuc / d1nN_kFN**2 + d1nN_pot * d2kFN_nN
         o_eosq0%k_pot_b = 9._pr * i_den%n_b * ( d2kFN_pot * d1nB_kFN**2 + d1nN_pot/d1nN_kFN * d2nB_kFN ) 
         !o_eosq0%k_pot_b = i_eosb0%K_pot_nuc*d1nB_nN**2*i_den%n_b/i_den%n_nuc + 9._pr*i_den%n_b * d1nN_pot*d2nB_nN 
         ! This is an alternative formula that should give the same result

         if (include_potential_energy.eqv..true.) then
                o_eosq0%K_b = o_eosq0%k_kin_b + o_eosq0%k_pot_b
         else
                 o_eosq0%K_b = o_eosq0%k_kin_b
         endif
         o_eosq0%K_nuc =  o_eosq0%K_b  !TBD
         o_eosq0%K_q = o_eosq0%K_b
         !
         ! ************ ENTHALPY  DENSITY *******************
         !
         o_eosq0%h_b = ( o_eosq0%rho_b + o_eosq0%pre_b ) / i_den%n_b  ! This is equal to mu_b (at constant delta)
         o_eosq0%h_nuc =  o_eosq0%h_b !TBD
         o_eosq0%h_q = o_eosq0%h_b    !TBD
         !
         ! ************ SOUND SPEED    *******************
         !
         o_eosq0%cs2_b = o_eosq0%K_b / ( 9._pr * o_eosq0%h_b )
         o_eosq0%cs2_nuc =  o_eosq0%cs2_b  ! TBD
         o_eosq0%cs2_q = o_eosq0%cs2_b     !TBD
    endif
    !
    !
    !
    !
    !---------------------------------------------------------------------------------------------------
    !
    !
    !
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0Qyc_setup_matter_AM
  !
end module matterBarT0QycCore
