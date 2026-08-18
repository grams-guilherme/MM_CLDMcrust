!
! =============================================================
!
!                        MODULE matterBarT0PairCore
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!  Calculate the pairing contribution to the equation of state
!
!
! --------------------Public subroutines-----------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 22-01-2018
! Latest revision - 04-04-2021
! -------------------------------------------------------------

module matterBarT0PairFitCore
  !
  use acc; use cst;
  use matterBarT0AllType;
  use matterBarT0AllDen;
  use matterBarT0FFGCore;
  !
  implicit none
  !
  public &
       matterBarT0PairFit_setup_matter
  !
  private &
       matterBarT0PairFit_setup_matter_pair1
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
  ! This routine setup the parameters of the baryon model
  ! -------------------------------------------------------------
  !
  ! -------------------------------------------------------------
  ! This routine calculate the meta equation of state for given
  ! values of the densities given in denFFG
  ! Results in o_eosb0
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0PairFit_setup_matter(i_den, i_dn, i_coef, den, mattpair)
    !
    implicit none
    !
    ! input variables
    real (kind=pr),              intent(in)   :: i_den
    real (kind=pr),              intent(in)   :: i_dn
    type (matterBarT0All_coef),  intent(in)   :: i_coef
    ! output variables
    type (matterBarT0All_den),      intent(out) :: den
    type (matterBarT0All_thermo),   intent(out) :: mattpair
    ! local variable
    real (kind=pr)                            :: nsat
    !
    nsat = CST_nsat
    call matterBarT0All_setup_density(i_den, i_dn, nsat, den)
    !
    select case (trim(adjustl(i_coef%pair_type)))
       !
    case("pair1")
       !
       call matterBarT0PairFit_setup_matter_pair1(i_coef, den, mattpair)
       !
    case("pair2")
       !
    case default
       write(*,*)"fit? ",i_coef%pair_type
       write(*,*)"error, not pair1"
       stop
    end select
    !
  end subroutine matterBarT0PairFit_setup_matter
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  ! -------------------------------------------------------------
  ! This routine calculate thepairign energy conribution
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0PairFit_setup_matter_pair1(i_coef, i_den, mattpair)
    !
    implicit none
    !
    ! input variables
    type (matterBarT0All_coef),  intent(in)   :: i_coef
    type (matterBarT0All_den),   intent(in)   :: i_den
    ! output variables
    type (matterBarT0All_thermo), intent(out) :: mattpair
    ! local variable
    real (kind=pr)                            :: ms_n, ms_p
    real (kind=pr)                            :: e2v_n, e2v_p
    real (kind=pr)                            :: d1_loggaplowdn_dnn, d1_loggaplowdp_dnp
    real (kind=pr)                            :: d1_loggapn_dnn, d1_loggapp_dnp
    real (kind=pr)                            :: d1_loggfn_dnn, d1_loggfn_dnp
    real (kind=pr)                            :: d1_loggfp_dnp, d1_loggfp_dnn
    real (kind=pr)                            :: d1_e2v_dnn, d1_e2v_dnp
    real (kind=pr)                            :: d1_e2a_dnn, d1_e2a_dnp, d1_e2a_dn
    real (kind=pr)                            :: d2_loggaplowdn_dnndnn, d2_loggaplowdp_dnpdnp
    real (kind=pr)                            :: d2_loggapn_dnndnn, d2_loggapp_dnpdnp
    real (kind=pr)                            :: d2_loggfn_dnndnn, d2_loggfn_dnndnp, d2_loggfn_dnpdnp
    real (kind=pr)                            :: d2_loggfp_dnpdnp, d2_loggfp_dnndnp, d2_loggfp_dnndnn
    real (kind=pr)                            :: d2_e2v_dnndnn, d2_e2v_dnpdnp, d2_e2v_dnndnp
    real (kind=pr)                            :: d2_e2a_dnndnn, d2_e2a_dnpdnp, d2_e2a_dnndnp, d2_e2a_dndn
    !
    ! low-density approximation
    !
    mattpair%gap_lowd_n = 8.0 * dexp(-2.d0) * i_den%EF_n * &
         & dexp( - CST_pi/( dabs(CST_ann)*i_den%kF_n ) ) * i_coef%pair_pol
    mattpair%gap_lowd_p = 8.0 * dexp(-2.d0) * i_den%EF_p * &
         & dexp( - CST_pi/( dabs(CST_ann)*i_den%kF_p ) ) * i_coef%pair_pol
    ! effective mass
    mattpair%ms_n = 1.0 / ( 1.0 + (i_coef%pair_kapsat+i_coef%pair_kapsym*i_den%d_nuc)*&
         & i_den%n_nuc/i_den%n_sat &
         & +  (i_coef%pair_kapsat2+i_coef%pair_kapsym2*i_den%d_nuc)*&
         & (i_den%n_nuc/i_den%n_sat)**2 )
    mattpair%ms_p = 1.0 / ( 1.0 + (i_coef%pair_kapsat-i_coef%pair_kapsym*i_den%d_nuc)*&
         & i_den%n_nuc/i_den%n_sat &
         & +  (i_coef%pair_kapsat2-i_coef%pair_kapsym2*i_den%d_nuc)*&
         & (i_den%n_nuc/i_den%n_sat)**2 )
    !
    mattpair%gap_n = mattpair%gap_lowd_n * ( 1.0 + i_coef%pair_fk1 * &
         & (dabs(CST_ann)*i_den%kF_n)**i_coef%pair_fp1 ) &
         & * dexp(- i_coef%pair_fk2 * (dabs(CST_ann)*i_den%kF_n)**i_coef%pair_fp2 )
    mattpair%gap_p = mattpair%gap_lowd_p * ( 1.0 + i_coef%pair_fk1 * &
         & (dabs(CST_ann)*i_den%kF_p)**i_coef%pair_fp1 ) &
         & * dexp(- i_coef%pair_fk2 * (dabs(CST_ann)*i_den%kF_p)**i_coef%pair_fp2 )
    !
    ! energy per particle:
    mattpair%e2v_n = - 0.5 * i_den%gF_n * mattpair%gap_n**2
    mattpair%e2v_p = - 0.5 * i_den%gF_p * mattpair%gap_p**2
    mattpair%e2v_nuc = mattpair%e2v_n + mattpair%e2v_p
    mattpair%e2v_b = mattpair%e2v_nuc
    mattpair%e2v_q = 0._pr
    mattpair%rho_nuc = mattpair%e2v_nuc
    mattpair%rho_b   = mattpair%e2v_b
    mattpair%rho_q   = mattpair%e2v_q
    mattpair%e2a_nuc = mattpair%e2v_nuc / i_den%n_nuc
    mattpair%e2a_b = mattpair%e2a_nuc
    mattpair%e2a_q = 0._pr
    ! symmetry energy: to be completed
    mattpair%esym_nuc = 0._pr
    mattpair%esym2_nuc = 0._pr
    mattpair%esym_b = 0._pr
    mattpair%esym2_b = 0._pr
    mattpair%esym_q = 0._pr
    mattpair%esym2_q = 0._pr
    ! first derivatives of the gap
    d1_loggaplowdn_dnn = ( 2.0 + 0.5 * CST_pi / (dabs(CST_ann)*i_den%kF_n) ) / ( 3. * i_den%n_n )
    d1_loggaplowdp_dnp = ( 2.0 + 0.5 * CST_pi / (dabs(CST_ann)*i_den%kF_p) ) / ( 3. * i_den%n_p )
    d1_loggapn_dnn = d1_loggaplowdn_dnn + ( i_coef%pair_fk1 * i_coef%pair_fp1 * (dabs(CST_ann)*i_den%kF_n)**i_coef%pair_fp1 / &
         & ( 1.0 + i_coef%pair_fk1 * (dabs(CST_ann)*i_den%kF_n)**i_coef%pair_fp1 ) &
         & - i_coef%pair_fk2 * i_coef%pair_fp2 * (dabs(CST_ann)*i_den%kF_n)**i_coef%pair_fp2 ) / (3.*i_den%n_n)
    d1_loggapp_dnp = d1_loggaplowdp_dnp + ( i_coef%pair_fk1 * i_coef%pair_fp1 * (dabs(CST_ann)*i_den%kF_p)**i_coef%pair_fp1 / &
         & ( 1.0 + i_coef%pair_fk1 * (dabs(CST_ann)*i_den%kF_p)**i_coef%pair_fp1 ) &
         & - i_coef%pair_fk2 * i_coef%pair_fp2 * (dabs(CST_ann)*i_den%kF_p)**i_coef%pair_fp2 ) / (3.*i_den%n_p)
    ! first derivatives of the density of states
    d1_loggfn_dnn = 1./(3.*i_den%n_n) - ( i_coef%pair_kapsat + i_coef%pair_kapsym ) / i_den%n_sat * ms_n
    d1_loggfp_dnp = 1./(3.*i_den%n_p) - ( i_coef%pair_kapsat + i_coef%pair_kapsym ) / i_den%n_sat * ms_p
    d1_loggfp_dnn = - ( i_coef%pair_kapsat - i_coef%pair_kapsym ) / i_den%n_sat * ms_p
    d1_loggfn_dnp = - ( i_coef%pair_kapsat - i_coef%pair_kapsym ) / i_den%n_sat * ms_n
    ! first derivatives of the energy density
    d1_e2v_dnn = mattpair%e2v_n * ( d1_loggfn_dnn + 2.0*d1_loggapn_dnn ) + mattpair%e2v_p * d1_loggfp_dnn
    d1_e2v_dnp = mattpair%e2v_p * ( d1_loggfp_dnp + 2.0*d1_loggapp_dnp ) + mattpair%e2v_n * d1_loggfn_dnp
    ! first derivatives of the energy per particle

    d1_e2a_dnn = - mattpair%e2v_nuc / i_den%n_nuc**2 + d1_e2v_dnn / i_den%n_nuc
    d1_e2a_dnp = - mattpair%e2v_nuc / i_den%n_nuc**2 + d1_e2v_dnp / i_den%n_nuc
    if (i_den%n_n.ne.0._pr) d1_e2a_dn = 0.5*(1.+i_den%d_nuc)*d1_e2a_dnn
    if (i_den%n_p.ne.0._pr) d1_e2a_dn = d1_e2a_dn + 0.5*(1.-i_den%d_nuc)*d1_e2a_dnp
    ! pression:
    mattpair%pre_nuc = i_den%n_nuc**2 * d1_e2a_dn
    mattpair%pre_b = mattpair%pre_nuc
    mattpair%pre_q = 0._pr
    ! enthalpy:
    mattpair%h_nuc = mattpair%e2a_nuc + mattpair%pre_nuc / i_den%n_nuc
    mattpair%h_b = mattpair%h_nuc
    mattpair%h_q = 0._pr
    ! neutron and proton mean-field u_n and u_p
    mattpair%umf_n = 0._pr
    mattpair%umf_p = 0._pr
    if (i_den%n_n.ne.0._pr) mattpair%umf_n = d1_e2v_dnn
    if (i_den%n_p.ne.0._pr) mattpair%umf_p = d1_e2v_dnp
    ! esym2:
    ! esym4:
    ! second derivatives of the gap
    d2_loggaplowdn_dnndnn = -( 2.0 + 2.0 * CST_pi / (3.0*dabs(CST_ann)*i_den%kF_n) ) / &
         & ( 3. * i_den%n_n**2 )
    d2_loggaplowdp_dnpdnp = -( 2.0 + 2.0 * CST_pi / (3.0*dabs(CST_ann)*i_den%kF_p) ) / &
         & ( 3. * i_den%n_p**2 )
    d2_loggapn_dnndnn = d2_loggaplowdn_dnndnn - ( i_coef%pair_fk1 * i_coef%pair_fp1 * &
         & ( dabs(CST_ann) * i_den%kF_n )**i_coef%pair_fp1 / &
         & ( 1.0 + i_coef%pair_fk1 * (dabs(CST_ann)*i_den%kF_n)**i_coef%pair_fp1 ) &
         & - i_coef%pair_fk2 * i_coef%pair_fp2 * (dabs(CST_ann)*i_den%kF_n)**i_coef%pair_fp2 ) / (3.*i_den%n_n**2) &
         & + ( i_coef%pair_fk1 * i_coef%pair_fp1**2 * (dabs(CST_ann)*i_den%kF_n)**i_coef%pair_fp1 / &
         & ( 1.0 + i_coef%pair_fk1 * (dabs(CST_ann)*i_den%kF_n)**i_coef%pair_fp1 )**2 &
         & - i_coef%pair_fk2 * i_coef%pair_fp2**2 * (dabs(CST_ann)*i_den%kF_n)**i_coef%pair_fp2 ) / (3.*i_den%n_n)**2       
    d2_loggapp_dnpdnp = d2_loggaplowdp_dnpdnp - ( i_coef%pair_fk1 * i_coef%pair_fp1 * (dabs(CST_ann)*i_den%kF_p)**i_coef%pair_fp1 / &
         & ( 1.0 + i_coef%pair_fk1 * (dabs(CST_ann)*i_den%kF_p)**i_coef%pair_fp1 ) &
         & - i_coef%pair_fk2 * i_coef%pair_fp2 * (dabs(CST_ann)*i_den%kF_p)**i_coef%pair_fp2 ) / (3.*i_den%n_p**2) &
         & + ( i_coef%pair_fk1 * i_coef%pair_fp1**2 * (dabs(CST_ann)*i_den%kF_p)**i_coef%pair_fp1 / &
         & ( 1.0 + i_coef%pair_fk1 * (dabs(CST_ann)*i_den%kF_p)**i_coef%pair_fp1 )**2 &
         & - i_coef%pair_fk2 * i_coef%pair_fp2**2 * (dabs(CST_ann)*i_den%kF_p)**i_coef%pair_fp2 ) / (3.*i_den%n_p)**2
    ! second derivatives of the density of states
    d2_loggfn_dnndnn = -1./(3.*i_den%n_n**2) + ( ( i_coef%pair_kapsat + i_coef%pair_kapsym ) / i_den%n_sat * ms_n )**2
    d2_loggfn_dnndnp = ( i_coef%pair_kapsat**2 - i_coef%pair_kapsym**2 ) / i_den%n_sat**2 * ms_n**2
    d2_loggfn_dnpdnp = 2. * ( ( i_coef%pair_kapsat - i_coef%pair_kapsym ) / i_den%n_sat * ms_n )**2
    d2_loggfp_dnpdnp = -1./(3.*i_den%n_p**2) + ( ( i_coef%pair_kapsat + i_coef%pair_kapsym ) / i_den%n_sat * ms_p )**2
    d2_loggfp_dnndnp = ( i_coef%pair_kapsat**2 - i_coef%pair_kapsym**2 ) / i_den%n_sat**2 * ms_p**2
    d2_loggfp_dnndnn = 2. * ( ( i_coef%pair_kapsat - i_coef%pair_kapsym ) / i_den%n_sat * ms_p )**2
    ! second derivatives of the energy density
    d2_e2v_dnndnn = mattpair%e2v_n * ( d1_loggfn_dnn + 2.0*d1_loggapn_dnn )**2 &
         & + mattpair%e2v_n * ( d2_loggfn_dnndnn + 2.0*d2_loggapn_dnndnn) &
         & + mattpair%e2v_p * ( d1_loggfp_dnn )**2 + mattpair%e2v_p * d2_loggfp_dnndnn
    d2_e2v_dnpdnp = mattpair%e2v_p * ( d1_loggfp_dnp + 2.0*d1_loggapp_dnp )**2 &
         & + mattpair%e2v_p * ( d2_loggfp_dnpdnp + 2.0*d2_loggapp_dnpdnp) &
         & + mattpair%e2v_n * ( d1_loggfn_dnp )**2 + mattpair%e2v_n * d2_loggfn_dnpdnp
    d2_e2v_dnndnp = mattpair%e2v_n * ( d1_loggfn_dnn + 2.0*d1_loggapn_dnn ) * d1_loggfn_dnp &
         & + mattpair%e2v_p * ( d1_loggfp_dnp + 2.0*d1_loggapp_dnp ) * d1_loggfp_dnn &
         & + mattpair%e2v_n * d2_loggfn_dnndnp &
         & + mattpair%e2v_p * d2_loggfp_dnndnp
    ! second derivatives of the energy per particle
    d2_e2a_dnndnn = 2*mattpair%e2v_nuc / i_den%n_nuc**3 - 2*d1_e2v_dnn / i_den%n_nuc**2 &
         & + d2_e2v_dnndnn / i_den%n_nuc
    d2_e2a_dnpdnp = 2*mattpair%e2v_nuc / i_den%n_nuc**3 - 2*d1_e2v_dnp / i_den%n_nuc**2 &
         & + d2_e2v_dnpdnp / i_den%n_nuc
    d2_e2a_dnndnp = 2*mattpair%e2v_nuc / i_den%n_nuc**3 - (d1_e2v_dnn+d1_e2v_dnp) / i_den%n_nuc**2 &
         & + d2_e2v_dnndnp / i_den%n_nuc
    !  d2_e2a_dndn = 0.25*(1.+xd)**2*d2_e2a_dnndnn + 0.25*(1.-xd)**2*d2_e2a_dnpdnp &
    !       & + 0.5*(1-xd**2)*d2_e2a_dnndnp
    if (i_den%n_n.ne.0._pr) d2_e2a_dndn = 0.25*(1.+i_den%d_nuc)**2*d2_e2a_dnndnn
    if (i_den%n_p.ne.0._pr) d2_e2a_dndn = d2_e2a_dndn + 0.25*(1.-i_den%d_nuc)**2*d2_e2a_dnpdnp &
         & + 0.5*(1-i_den%d_nuc**2)*d2_e2a_dnndnp
    ! incompressibility
    mattpair%k_nuc = 18.0 * mattpair%pre_nuc / i_den%n_nuc + 9.0 * i_den%n_nuc**2 *d2_e2a_dndn
    mattpair%k_b = mattpair%k_nuc
    mattpair%k_q = 0._pr
    mattpair%cs2_nuc = mattpair%k_nuc / ( 9.0_pr * mattpair%h_nuc )
    mattpair%cs2_b = mattpair%cs2_nuc
    mattpair%cs2_q = 0._pr
    !
    !write(*,*)den%n_nuc,xd,mattpair%k_nuc

  end subroutine matterBarT0PairFit_setup_matter_pair1
  !
  !
end module matterBarT0PairFitCore
