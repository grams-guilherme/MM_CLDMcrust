!
! =============================================================
!
!                        MODULE matterBarT0MMCore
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
! Date: 22-01-2018
! Latest revision - 25-03-2021
! -------------------------------------------------------------

module matterBarT0MMCore
  !
  use acc; use cst;
  use commType;
  use matterBarT0FFGCore;
  use matterBarT0AllType;
  use matterBarT0AllDen;
  !
  implicit none
  !
  public &
       matterBarT0MM_setup_matter,&
       matterBarT0MM_setup_matter_NR, &
       matterBarT0MM_setup_matter_RL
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
  ! Results in o_mattmm
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0MM_setup_matter(i_den,i_dn,i_opt_beta,i_coef,o_den,o_mattmm,o_mattmm2)
    !
    implicit none
    !
    ! input variables
    real (kind=pr),             intent(in)  :: i_den
    real (kind=pr),             intent(in)  :: i_dn
    logical,                    intent(in)  :: i_opt_beta
    type (matterBarT0All_coef), intent(in)  :: i_coef
    ! output variables
    type (matterBarT0All_den),    intent(out) :: o_den
    type (matterBarT0All_thermo),  intent(out) :: o_mattmm
    type (matterBarT0All_thermo2), intent(out) :: o_mattmm2
    ! local variable
    real (kind=pr)                            :: nsat
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    !if (matterBarT0All_lverb) write(*,*)" - enter matterBarT0MM_compute_bar"
    !
    nsat = i_coef%mm_nsat
    !
    call matterBarT0All_setup_density(i_den, i_dn, nsat, o_den)
    !
    select case (trim(adjustl(i_coef%mm_type)))
    case("mmpo","MMPO")
       call matterBarT0MM_setup_matter_NR(i_coef,o_den,i_opt_beta,o_mattmm,o_mattmm2)
    case("mmnr","MMNR")
       call matterBarT0MM_setup_matter_NR(i_coef,o_den,i_opt_beta,o_mattmm,o_mattmm2)
    case("mmrl","MMRL")
       call matterBarT0MM_setup_matter_RL(i_coef,o_den,i_opt_beta,o_mattmm,o_mattmm2)
    end select
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0MM_setup_matter
  !
  !
  subroutine matterBarT0MM_setup_matter_NR(i_coef,i_den,i_opt_beta,o_mattmm,o_mattmm2)
    !
    implicit none
    !
    ! input variables
    type (matterBarT0All_coef),   intent(in)  :: i_coef
    type (matterBarT0All_den),    intent(in)  :: i_den
    logical,                      intent(in)  :: i_opt_beta
    ! output variables
    type (matterBarT0All_thermo),  intent(out) :: o_mattmm
    type (matterBarT0All_thermo2), intent(out) :: o_mattmm2
    !
    ! local variables
    !
    integer                          :: n
    !    real (kind=pr), dimension(0:5)  :: fac
    real (kind=pr)                   :: tmp, sum
    ! kinetic energy factors
    real (kind=pr)                   :: ffg, d1_ffg, d2_ffg
    real (kind=pr)                   :: fsky, d1_fsky, d2_fsky
    real (kind=pr)                   :: ffg_sym, fsky_sym
    real (kind=pr)                   :: tau_n, tau_p, tau_nuc
    ! first order derivatives
    real (kind=pr)                   :: d1_t2aFG_b_den
    real (kind=pr)                   :: d1_t2a_b_den, d1_t2a_b_xe
    ! second order derivatives
    real (kind=pr)                   :: d2_t2aFG_b_den
    real (kind=pr)                   :: d2_t2a_b_den, d2_t2a_b_n_xe, d2_t2a_b_xe
    real (kind=pr), dimension(0:4)   :: d2_e2a_b_den, d2_e2a_b_n_xe, d2_e2a_b_xe
    ! third order derivatives
    real (kind=pr)                   :: d3_t2a_b_den
    real (kind=pr)                   :: chi, kappa, enthalpy
    real (kind=pr)                   :: coefn, coefp
    ! parameters
    real (kind=pr), parameter        :: p13=1._pr/3._pr,  p23=2./3.,  p43=4./3.,  p53=5./3.
    real (kind=pr), parameter        :: m13=-1./3., m23=-2./3., m43=-4./3., m53=-5./3., m73 = -7./3.
    ! vcoef: interaction coefficient
    real (kind=pr), dimension(0:4)   :: vcoef
    ! 1+3x
    real (kind=pr) :: up3x, up3xp23
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    !    if (matterBarT0All_lverb) write(*,*)" - enter matterBarT0MM_baryonNR",i_den%dn,i_den%n_nuc
    !    if (matterBarT0All_lverb) write(*,*)" - enter matterBarT0MM_baryonNR",i_coef%VCOEF(0,n)
    !    if (matterBarT0All_lverb) write(*,*)" - enter matterBarT0MM_baryonNR",i_coef%VCOEF(1,n)
    !    if (matterBarT0All_lverb) write(*,*)" - enter matterBarT0MM_baryonNR",i_coef%VCOEF(2,n)
    !
    ! *******************
    ! *******************
    ! Baryons at T = 0
    ! *******************
    ! *******************
    !    write(66,*)"Baryons"
    !    i_opt_beta2=.true.
    !   write(*,*)'NR',i_den%n_nuc,CST_nsat,i_den%dn

    ! For Fermi gas Energy
    if (.not.i_opt_beta) then
       ffg   = ( 1.0 + i_den%d_nuc )**p53 + ( 1.0 - i_den%d_nuc )**p53
    endif
    d1_ffg  = 5.0/3.0 * ( ( 1.0 + i_den%d_nuc )**p23 - ( 1.0 - i_den%d_nuc )**p23 )
    if (.not.i_opt_beta) then
       d2_ffg  = 10.0/9.0 * ( ( 1.0 + i_den%d_nuc )**m13 + (1.0 - i_den%d_nuc )**m13 )

       ! For kinetic energy with effective mass effect
       fsky  = ( i_coef%mm_mb + i_coef%mm_db * i_den%d_nuc ) * ( 1.0 + i_den%d_nuc )**p53 + &
            & ( i_coef%mm_mb - i_coef%mm_db * i_den%d_nuc ) * ( 1.0 - i_den%d_nuc )**p53
    endif
    d1_fsky = 5.0/3.0 * ( ( i_coef%mm_mb + i_coef%mm_db * i_den%d_nuc ) * ( 1.0 + i_den%d_nuc )**p23 - &
         ( i_coef%mm_mb - i_coef%mm_db * i_den%d_nuc ) * ( 1.0 - i_den%d_nuc )**p23 ) + & 
         i_coef%mm_db * ( ( 1.0 + i_den%d_nuc )**p53 - (1.0 - i_den%d_nuc )**p53 )
          
    if (.not.i_opt_beta) then
       d2_fsky = 10.0/9.0 * ( ( i_coef%mm_mb + i_coef%mm_db * i_den%d_nuc ) * ( 1.0 + i_den%d_nuc )**m13 + &
            ( i_coef%mm_mb - i_coef%mm_db * i_den%d_nuc ) * ( 1.0 - i_den%d_nuc )**m13 ) + & 
            10.0/3.0 * i_coef%mm_db * ( ( 1.0 + i_den%d_nuc )**p23 + ( 1.0 - i_den%d_nuc )**p23 )
       ffg_sym = 20/9._pr
       fsky_sym = 20/9._pr * ( i_coef%mm_mb + 3 * i_coef%mm_db )
       !
       ! kinetic densities
       if (i_coef%mm_type.eq."mmpo".or.i_coef%mm_type.eq."MMPO") then
          tau_n   = 0._pr
          tau_p   = 0._pr
       elseif (i_coef%mm_type.eq."mmnr".or.i_coef%mm_type.eq."MMNR") then
          tau_n   = i_den%tau_n
          tau_p   = i_den%tau_p
       else
          stop "i_coef%mm_type ill-defined in matterBarT0MM_baryons()"
       endif
       tau_nuc   = tau_n + tau_p
    endif
    !
    ! -------------------
    ! Density correction u_alpha(x,delta)
    ! -------------------
    !
    do n = 0, i_coef%mm_nmax
       o_mattmm2%udc(n) = ( 1._pr - ( - 3._pr * i_den%xx )**(i_coef%mm_nmax+1-n) * &
            & dexp( - ( i_coef%mm_bsat + i_coef%mm_bsym * i_den%d_nuc**2 ) * i_den%n_nuc / i_coef%mm_nsat ) ) 
       o_mattmm2%udcsat(n) = ( 1._pr - ( - 3._pr * i_den%xx )**(i_coef%mm_nmax+1-n) * &
            & dexp( - i_coef%mm_bsat * i_den%n_nuc / i_coef%mm_nsat ) ) 
       o_mattmm2%udcNM(n) = ( 1._pr - ( - 3._pr * i_den%xx )**(i_coef%mm_nmax+1-n) * &
            & dexp( - (i_coef%mm_bsat+i_coef%mm_bsym) * i_den%n_nuc / i_coef%mm_nsat ) ) 
       ! first derivative:
       o_mattmm2%d1_udc(n) = 0.0_pr
       o_mattmm2%d2_udc(n) = 0.0_pr
! The derivatives are not always zero when xx=0, but this is not a problem, since the term involving the derivatives always
! end up cancelling out at xx=0. 
! In addition, due to precision issues, xx is almost always non zero
       if (i_den%xx.ne.0.0_pr) then
          o_mattmm2%d1_udc(n) = ( i_coef%mm_nmax + 1 - n - &
               & 3._pr * ( i_coef%mm_bsat + i_coef%mm_bsym * i_den%d_nuc**2 ) * i_den%xx ) * &
               & ( o_mattmm2%udc(n) - 1.0_pr ) / i_den%xx
          o_mattmm2%d2_udc(n) = ( - ( i_coef%mm_nmax + 1 - n ) * ( i_coef%mm_nmax - n ) + &
               & 6._pr * ( i_coef%mm_bsat + i_coef%mm_bsym * i_den%d_nuc**2 ) * i_den%xx * ( i_coef%mm_nmax + 1 - n ) - &
               & 9._pr * ( i_coef%mm_bsat + i_coef%mm_bsym * i_den%d_nuc**2 )**2 * i_den%xx**2 ) * &
               & ( 1.0_pr - o_mattmm2%udc(n) ) / i_den%xx**2
       endif
    enddo
    !
    ! -------------------
    ! full interaction parameter v(x,delta)
    ! -------------------
    !
    do n = 0, i_coef%mm_nmax
       vcoef(n) = i_coef%mm_VCOEF(0,n) + i_coef%mm_VCOEF(1,n) * i_den%d_nuc**2 + i_coef%mm_VCOEF(2,n) * i_den%d_nuc**4
    enddo
    !
    ! -------------------
    ! 1+3x, (1+3x)^2/3
    ! -------------------
    up3x = ( 1.0_pr + 3 * i_den%xx )
    up3xp23 = ( 1.0_pr + 3 * i_den%xx )**CST_p23
    !    if (matterBarT0All_lverb) write(*,*)" - enter matterBarT0MM_baryonNR: density ",i_den%xx
    !       up3x = 1.0_pr
    !       up3xp23 = 1.0_pr
    if (.not.i_opt_beta) then
       !
       ! -------------------
       ! energy per particle
       ! -------------------
       !
       ! kinetic energy : Fermi Gas
       o_mattmm%t2aFG_nuc = 0.5_pr * i_coef%mm_TFGsat * up3xp23 * ffg
       ! kinetic energy : total
       o_mattmm%t2a_nuc = 0.5_pr * i_coef%mm_TFGsat * up3xp23 * ( ffg + ( 1.0 + 3 * i_den%xx ) * fsky )
       !       if (matterBarT0All_lverb) write(*,*)" - enter matterBarT0MM_baryonNR: kinetic ",o_mattmm%t2aFG_b,o_mattmm%t2a_b
       ! energy per unit volum
       o_mattmm%t2v_nuc = 0.5_pr * CST_htm * ( tau_nuc + i_coef%mm_mb / i_coef%mm_nsat * i_den%n_nuc * tau_nuc + &
            & i_coef%mm_db / i_coef%mm_nsat *  i_den%d_nuc  * i_den%n_nuc * ( tau_n - tau_p ) )
       ! potential energy and total energy
       do n = 0, i_coef%mm_nmax
          o_mattmm2%a_v2a_order_n(n) = vcoef(n) * (i_den%xx**n) / i_coef%facto(n) * o_mattmm2%udc(n)
          if (n.eq.0) then
             o_mattmm2%a_v2a(n) = o_mattmm2%a_v2a_order_n(n)
          else
             o_mattmm2%a_v2a(n) = o_mattmm2%a_v2a(n-1) + o_mattmm2%a_v2a_order_n(n)
          endif
          o_mattmm2%a_e2a_nuc(n) = o_mattmm%t2a_nuc + o_mattmm2%a_v2a(n)
          o_mattmm2%a_e2v_nuc(n) = o_mattmm%t2v_nuc + i_den%n_nuc * o_mattmm2%a_v2a(n)
       enddo
       o_mattmm%epot2a_nuc = o_mattmm2%a_v2a(i_coef%mm_nmax)
       o_mattmm%epot2v_nuc = i_den%n_nuc * o_mattmm2%a_v2a(i_coef%mm_nmax)
       !       if (matterBarT0All_lverb) write(*,*)" - enter matterBarT0MM_baryonNR: potential ",o_mattmm%epot2a_b
       o_mattmm%e2a_nuc = o_mattmm2%a_e2a_nuc(i_coef%mm_nmax)
       o_mattmm%e2a_b   = o_mattmm%e2a_nuc
       o_mattmm%e2a_q   = 0._pr
       o_mattmm%e2v_nuc = o_mattmm%e2a_nuc * i_den%n_nuc
       o_mattmm%e2v_b   = o_mattmm%e2v_nuc
       o_mattmm%e2v_q   = 0._pr
       !       o_mattmm%eps_nuc = CST_mnuc2 * i_den%n_nuc + o_mattmm%e2v_nuc
       o_mattmm%rho_nuc = i_den%n_p * CST_mpc2 + i_den%n_n * CST_mnc2 + o_mattmm%e2v_nuc
       o_mattmm%rho_b   = o_mattmm%rho_nuc
       o_mattmm%rho_q   = 0._pr
       !
       !   write(*,*)'NR',o_mattmm%e2v_nuc
       ! -------------------
       ! symmetry energy per particle
       ! -------------------
       !
       ! FG contribution
       o_mattmm%tsymFG_nuc = i_coef%mm_TFGsat * up3xp23 * ( 2**CST_p23 - 1.0_pr )
       !       o_mattmm%tsym2FG_nuc = 0.25_pr * i_coef%mm_TFGsat * ( 1.0 + 3 * i_den%xx )**p23 * ffg_sym
       ! Kinetic contribution
       !       o_mattmm%tsym_nuc = i_coef%mm_TFGsat * ( 1.0_pr + i_coef%mm_kappaNM )!* ( 2**CST_p23 * ( 1.0_pr + up3x*i_coef%mm_kappaNM ) )!&
       !       o_mattmm%tsym_nuc = i_coef%mm_TFGsat * up3xp23 * ( 1.0_pr + up3x*i_coef%mm_kappaNM )!* ( 2**CST_p23 * ( 1.0_pr + up3x*i_coef%mm_kappaNM ) )!&
       !         &            - ( 1.0_pr + up3x*i_coef%mm_kappas ) )
       o_mattmm%tsym_nuc = i_coef%mm_TFGsat * up3xp23 * ( 2**CST_p23 * ( 1.0_pr + up3x*i_coef%mm_kappaNM ) - &
            &            ( 1.0_pr + up3x*i_coef%mm_kappas ) )
       !       write(*,*)'check2:',i_coef%mm_kappas,i_coef%mm_kappaNM,i_coef%mm_TFGsat,2**CST_p23,up3xp23 
       !       write(*,*)'check2:',i_den%n_nuc,o_mattmm%tsym_nuc
       !       write(*,*)'check2:', o_mattmm%udcsat(0), o_mattmm%udcNM(0)
       !
       ! -------------------
       ! symmetry energy S_2 per particle
       ! -------------------
       !
       ! FG contribution
       o_mattmm%tsym2FG_nuc = 5.0_pr/9.0_pr * i_coef%mm_TFGsat * up3xp23 
       !       o_mattmm%tsym2FG_nuc = 0.25_pr * i_coef%mm_TFGsat * ( 1.0 + 3 * i_den%xx )**p23 * ffg_sym
       ! Kinetic contribution
       o_mattmm%tsym2_nuc = 5.0_pr/9.0_pr * i_coef%mm_TFGsat * up3xp23 * ( 1.0_pr &
            & + up3x * (i_coef%mm_mb + 3 * i_coef%mm_db) )
       !       o_mattmm%tsym2_nuc = 0.25_pr * i_coef%mm_TFGsat * ( 1.0 + 3 * i_den%xx )**p23 * &
       !            & ( ffg_sym + ( 1.0 + 3 * i_den%xx ) * fsky_sym )
    endif
    ! potential contribution
    do n = 0, i_coef%mm_nmax
       o_mattmm2%a_vsym_order_n(n) = (i_den%xx**n) / i_coef%facto(n) * ( &
            ( i_coef%mm_VCOEF(0,n) + i_coef%mm_VCOEF(1,n) + i_coef%mm_VCOEF(2,n) ) * o_mattmm2%udcNM(n) - &
            ( i_coef%mm_VCOEF(0,n) ) * o_mattmm2%udcsat(n) )
    enddo
    o_mattmm2%a_vsym(0) = o_mattmm2%a_vsym_order_n(0)
    do n = 1, i_coef%mm_nmax
       o_mattmm2%a_vsym(n) = o_mattmm2%a_vsym(n-1) + o_mattmm2%a_vsym_order_n(n)
    enddo
    ! potential contribution S_2
    do n = 0, i_coef%mm_nmax
       o_mattmm2%a_vsym2_order_n(n) = (i_den%xx**n) / i_coef%facto(n) * ( i_coef%mm_VCOEF(1,n) * o_mattmm2%udcsat(n) + &
            i_coef%mm_VCOEF(0,n) * i_coef%mm_bsym * up3x * ( 1.0_pr - o_mattmm2%udcsat(n) ) )
    enddo
    o_mattmm2%a_vsym2(0) = o_mattmm2%a_vsym2_order_n(0)
    do n = 1, i_coef%mm_nmax
       o_mattmm2%a_vsym2(n) = o_mattmm2%a_vsym2(n-1) + o_mattmm2%a_vsym2_order_n(n)
    enddo
    if (.not.i_opt_beta) then
       ! total symmetry energy: kinetic + potential
       do n = 0, i_coef%mm_nmax
          o_mattmm2%a_esym_nuc(n) = o_mattmm%tsym_nuc + o_mattmm2%a_vsym(n)
       enddo
       o_mattmm%esym_nuc = o_mattmm2%a_esym_nuc(i_coef%mm_nmax)
       o_mattmm%esym_b = o_mattmm%esym_nuc
       o_mattmm%esym_q = 0._pr
       o_mattmm%esympot_nuc = o_mattmm2%a_vsym(i_coef%mm_nmax)
       ! total symmetry energy S_2: kinetic + potential
       do n = 0, i_coef%mm_nmax
          o_mattmm2%a_esym2_nuc(n) = o_mattmm%tsym2_nuc + o_mattmm2%a_vsym2(n)
       enddo
       o_mattmm%esym2_nuc = o_mattmm2%a_esym2_nuc(i_coef%mm_nmax)
       o_mattmm%esym2_b = o_mattmm%esym2_nuc
       o_mattmm%esym2_q = 0._pr
       o_mattmm%esym2pot_nuc = o_mattmm2%a_vsym2(i_coef%mm_nmax)
    endif
    !
    ! -------------------
    ! Chemical potentials
    ! -------------------
    ! mu_np
    o_mattmm%mut_np = i_coef%mm_TFGsat * up3xp23 * ( d1_ffg +  up3x * d1_fsky )  
    o_mattmm%mu_pot_np = 0.0_pr
    do n = 0, i_coef%mm_nmax
       o_mattmm%mu_pot_np = o_mattmm%mu_pot_np + 2 * (i_den%xx**n) / i_coef%facto(n) * ( &
            &   ( 2 * i_coef%mm_VCOEF(1,n) * i_den%d_nuc + i_coef%mm_VCOEF(2,n) * 4 * i_den%d_nuc**3 ) * o_mattmm2%udc(n) + &
            &   2 * i_den%d_nuc * i_coef%mm_bsym * vcoef(n) * up3x * ( 1 - o_mattmm2%udc(n) ) )
    enddo
    o_mattmm%mu_np = o_mattmm%mut_np + o_mattmm%mu_pot_np + CST_mnc2 - CST_mpc2
    o_mattmm%nu_np = o_mattmm%mut_np + o_mattmm%mu_pot_np

    if (.not.i_opt_beta) then
       ! mu_n and mu_p
       !
       o_mattmm%mut_n = i_coef%mm_TFGsat / 6.0_pr * up3xp23 * ( 5 * ffg + 8 *  ( 1.0 + 3 * i_den%xx ) * fsky ) &
            & + i_den%n_p / i_den%n_nuc * o_mattmm%mut_np
       o_mattmm%mut_p = i_coef%mm_TFGsat / 6.0_pr * up3xp23 * ( 5 * ffg + 8 *  ( 1.0 + 3 * i_den%xx ) * fsky ) &
            & - i_den%n_n / i_den%n_nuc * o_mattmm%mut_np
       !
       o_mattmm%mu_pot_n =   i_den%n_p / i_den%n_nuc * o_mattmm%mu_pot_np
       o_mattmm%mu_pot_p = - i_den%n_n / i_den%n_nuc * o_mattmm%mu_pot_np
       do n = 0, i_coef%mm_nmax
          o_mattmm%mu_pot_n = o_mattmm%mu_pot_n + (i_den%xx**n) / i_coef%facto(n) * vcoef(n) * &
               & ( o_mattmm2%udc(n) +  up3x / 3.0_pr * o_mattmm2%d1_udc(n) )
          o_mattmm%mu_pot_p = o_mattmm%mu_pot_p + (i_den%xx**n) / i_coef%facto(n) * vcoef(n) * &
               & ( o_mattmm2%udc(n) +  up3x / 3.0_pr * o_mattmm2%d1_udc(n) )
       enddo
       if (i_coef%mm_nmax.ge.1) then
          do n = 1, i_coef%mm_nmax
             o_mattmm%mu_pot_n = o_mattmm%mu_pot_n + (i_den%xx**(n-1)) / i_coef%facto(n-1) * vcoef(n) *&
                  & o_mattmm2%udc(n) * up3x / 3.0_pr
             o_mattmm%mu_pot_p = o_mattmm%mu_pot_p + (i_den%xx**(n-1)) / i_coef%facto(n-1) * vcoef(n) *&
                  & o_mattmm2%udc(n) * up3x / 3.0_pr
          enddo
       endif
       !
       o_mattmm%mu_n = o_mattmm%mut_n + o_mattmm%mu_pot_n + CST_mnc2
       o_mattmm%nu_n = o_mattmm%mut_n + o_mattmm%mu_pot_n
       o_mattmm%mu_p = o_mattmm%mut_p + o_mattmm%mu_pot_p + CST_mpc2
       o_mattmm%nu_p = o_mattmm%mut_p + o_mattmm%mu_pot_p
       !

       ! -------------------
       ! Mean-Field
       ! -------------------
       !
       o_mattmm%umf_kin_n = 0.5_pr * CST_htm / i_coef%mm_nsat * ( ( i_coef%mm_mb - i_coef%mm_db )  * tau_nuc &
            & + 2._pr * i_coef%mm_db * tau_n )
       o_mattmm%umf_kin_p = 0.5_pr * CST_htm / i_coef%mm_nsat * ( ( i_coef%mm_mb - i_coef%mm_db )  * tau_nuc &
            & + 2._pr * i_coef%mm_db * tau_p )
       !
       o_mattmm%umf_n = o_mattmm%umf_kin_n + o_mattmm%mu_pot_n
       o_mattmm%umf_p = o_mattmm%umf_kin_p + o_mattmm%mu_pot_p
       !
       ! -------------------
       ! Effective mass
       ! -------------------
       !
       o_mattmm%ms_n = 1._pr / ( 1._pr + i_den%n_nuc / i_coef%mm_nsat * ( i_coef%mm_mb + i_coef%mm_db *  i_den%d_nuc  ) )
       o_mattmm%ms_p = 1._pr / ( 1._pr + i_den%n_nuc / i_coef%mm_nsat * ( i_coef%mm_mb - i_coef%mm_db *  i_den%d_nuc  ) )
       !
       ! -------------------
       ! Fermi energy
       ! -------------------
       !
       o_mattmm%EF_n = 0.5_pr * CST_htm * i_den%kf_n**2
       o_mattmm%EF_p = 0.5_pr * CST_htm * i_den%kf_p**2
       o_mattmm%EF_nuc = 0.5_pr * CST_htm * i_den%kf_nuc**2
       !
       ! -------------------
       ! First order derivatives
       ! -------------------
       !
       ! Kinetic energy : Fermi Gas
       !       d1_t2aFG_b_den =  1._pr / 6._pr * i_coef%mm_TFGsat / i_coef%mm_nsat * ( 1.0 + 3 * i_den%xx )**m13 * 2 * ffg
       ! Kinetic energy : total
       !       d1_t2a_b_den = 1._pr / 6._pr * i_coef%mm_TFGsat / i_coef%mm_nsat * ( 1.0 + 3 * i_den%xx )**m13 * &
       !            & ( 2.0 * ffg + 5.0 * ( 1.0 + 3 * i_den%xx ) * fsky )
    endif
    !    d1_t2a_b_xe = - i_coef%mm_TFGsat * ( 1.0 + 3 * i_den%xx )**p23 * ( d1_ffg + ( 1.0 + 3 * i_den%xx ) * d1_fsky )
    !    if (.not.i_opt_beta) then
    ! Binding energy
    !       o_mattmm%a_pv(:) = 0
    !       o_mattmm%a_d1_e2a_b_den(0) =  d1_t2a_b_den
    !       do n = 1, i_coef%mm_nmax
    !          tmp = p13 / i_coef%mm_nsat * ( i_coef%mm_VCOEF(0,n) + i_coef%mm_VCOEF(1,n) * i_den%dn**2 ) * &
    !               & i_den%xx**(n-1) / i_coef%facto(n-1)
    !          o_mattmm%a_pv_order_n(n) = i_den%n_nuc**2 * tmp
    !          o_mattmm%a_pv(n) = o_mattmm%a_pv(n-1) + tmp
    !          o_mattmm%a_d1_e2a_b_den(n) = o_mattmm%a_d1_e2a_b_den(n-1) + tmp
    !       enddo
    !    endif
    !    do n = 0, i_coef%mm_nmax
    !       o_mattmm%a_d1_e2a_b_xe(n) = d1_t2a_b_xe - 4 * i_den%dn * o_mattmm%a_vsym(n)
    !    enddo
    if (.not.i_opt_beta) then
       !
       ! -------------------
       ! Pressure
       ! -------------------
       !
       o_mattmm%pre_FFG_nuc = i_coef%mm_nsat * i_coef%mm_TFGsat / 3.0_pr * up3x * up3xp23 * ffg 
       o_mattmm%pre_kin_nuc = i_coef%mm_nsat * i_coef%mm_TFGsat / 3.0_pr * up3x * up3xp23 * &
            & ( ffg + 2.5_pr * up3x * fsky )

       o_mattmm%pre_pot_nuc = vcoef(0) * o_mattmm2%d1_udc(0)
       do n = 1, i_coef%mm_nmax
          o_mattmm%pre_pot_nuc = o_mattmm%pre_pot_nuc + (i_den%xx**(n-1)) / i_coef%facto(n) * &
               & vcoef(n) * ( n * o_mattmm2%udc(n) + i_den%xx * o_mattmm2%d1_udc(n) )
       enddo
       o_mattmm%pre_pot_nuc = i_coef%mm_nsat / 3.0_pr * up3x**2 * o_mattmm%pre_pot_nuc
       o_mattmm%pre_nuc = o_mattmm%pre_kin_nuc + o_mattmm%pre_pot_nuc
       o_mattmm%pre_b = o_mattmm%pre_nuc
       o_mattmm%pre_q = 0._pr
    endif
    !
    !write(*,*)'NR den, delta',i_den%n_nuc,i_den%d_nuc
    !write(*,*)'NR nu_n, p',o_mattmm%nu_n, o_mattmm%nu_p 
    !write(*,*)'NR mu_n, p',o_mattmm%mu_n, o_mattmm%mu_p 
    !write(*,*)'NR press',o_mattmm%pre_b, o_mattmm%pre_kin_nuc , o_mattmm%pre_pot_nuc    !
    !
    if (.not.i_opt_beta) then
       !
       ! -------------------
       ! Second order derivatives
       ! -------------------
       !
       ! Derivative of the Fermi Gas energy
       !       d2_t2aFG_b_den =  - 1._pr / 9._pr * i_coef%mm_TFGsat / (i_coef%mm_nsat**2) * ( 1.0 + 3 * i_den%xx )**m43 * ffg
       ! Derivative of the Kinetic energy
       !       d2_t2a_b_den = 1._pr / 9._pr * i_coef%mm_TFGsat / (i_coef%mm_nsat**2) * ( 1.0 + 3 * i_den%xx )**m43 * &
       !            & ( - ffg + 5 * ( 1.0 + 3 * i_den%xx ) * fsky )
       !       d2_t2a_b_n_xe = m13 * i_coef%mm_TFGsat / i_coef%mm_nsat * ( 1.0 + 3 * i_den%xx )**m13 * &
       !            & ( 2.0 * d1_ffg + 5 * ( 1.0 + 3 * i_den%xx ) * d1_fsky )
       !       d2_t2a_b_xe = 2 * i_coef%mm_TFGsat * ( 1.0 + 3 * i_den%xx )**p23 * ( d2_ffg + ( 1.0 + 3 * i_den%xx ) * d2_fsky )
       ! 2nd derivatives / den and potential incompressibility
       !       sum = 0
       !       o_mattmm%a_Kv(:) = 0
       !       do n = 2, i_coef%mm_nmax
       !          tmp = ( i_coef%mm_VCOEF(0,n) + i_coef%mm_VCOEF(1,n) * i_den%dn**2 ) * i_den%xx**(n-2) / i_coef%facto(n-2)
       !          sum = sum + tmp
       !          d2_e2a_b_den(n) = d2_t2a_b_den + sum / ( 9.0 * i_coef%mm_nsat**2 )
       !          o_mattmm%a_Kv_order_n(n) = 9.0 * ( 1.0 + 3 * i_den%xx )**2 * tmp + 18.0 / i_den%n_nuc * o_mattmm%a_pv_order_n(n)
       !          o_mattmm%a_Kv(n) = o_mattmm%a_Kv(n-1) + o_mattmm%a_Kv_order_n(n)
       !       enddo
       ! 2nd derivative / den / xe
       !       sum = 0
       !       do n = 1, i_coef%mm_nmax
       !          sum = sum - 4.0 * i_den%dn  * i_coef%mm_VCOEF(1,n) * i_den%xx**(n-1) / i_coef%facto(n-1)
       !          d2_e2a_b_n_xe(n) = d2_t2a_b_n_xe + sum / ( 3 * i_coef%mm_nsat )
       !       enddo
       ! 2nd derivative / xe
       !       do n = 0, i_coef%mm_nmax
       !          d2_e2a_b_xe(n) = d2_t2a_b_xe + 8.0 * o_mattmm%a_vsym(n)
       !       enddo
       ! d1_mu_np_xe
       !       do n = 1, i_coef%mm_nmax
       !          o_mattmm%a_d1_mu_np_xe(n) = - d2_e2a_b_xe(n)
       !       enddo
       !
       ! -------------------
       ! Incompressibility
       ! -------------------
       !
       o_mattmm%K_FFG_nuc = - i_coef%mm_TFGsat * up3xp23 * ffg + 18 * o_mattmm%pre_FFG_nuc / i_den%n_nuc
       o_mattmm%K_kin_nuc = i_coef%mm_TFGsat * up3xp23 * ( -ffg + 5 * ( 1.0 + 3 * i_den%xx ) * fsky ) + &
            & 18 * o_mattmm%pre_kin_nuc / i_den%n_nuc
       !
       o_mattmm%K_pot_nuc = 0.0_pr
       do n = 0, i_coef%mm_nmax
          o_mattmm%K_pot_nuc = o_mattmm%K_pot_nuc + i_den%xx**n / i_coef%facto(n) * &
               & vcoef(n) * o_mattmm2%d2_udc(n)
       enddo
       if (i_coef%mm_nmax.ge.1) then
          do n = 1, i_coef%mm_nmax
             o_mattmm%K_pot_nuc = o_mattmm%K_pot_nuc + i_den%xx**(n-1) / i_coef%facto(n-1) * &
                  & vcoef(n) * 2._pr * o_mattmm2%d1_udc(n)
          enddo
       endif
       if (i_coef%mm_nmax.ge.2) then
          do n = 2, i_coef%mm_nmax
             o_mattmm%K_pot_nuc = o_mattmm%K_pot_nuc + i_den%xx**(n-2) / i_coef%facto(n-2) * &
                  & vcoef(n) * o_mattmm2%udc(n)
          enddo
       endif
       o_mattmm%K_pot_nuc = up3x**2 * o_mattmm%K_pot_nuc + 18 * o_mattmm%pre_pot_nuc / i_den%n_nuc
       !
       o_mattmm%K_nuc = o_mattmm%K_kin_nuc +  o_mattmm%K_pot_nuc
       o_mattmm%K_b = o_mattmm%K_nuc
       o_mattmm%K_q = 0._pr
       !       
       !    write(66,*)o_mattmm%k_b(4),d2e2a_b0_den2(4),o_mattmm%d1e2a_b_den(4),i_den%n_nuc
       !
       ! -------------------
       ! enthalpy
       ! -------------------
       !
       o_mattmm%h_nuc = CST_mnuc2 + o_mattmm%e2a_nuc + o_mattmm%pre_nuc / i_den%n_nuc
       o_mattmm%h_b = o_mattmm%h_nuc
       o_mattmm%h_q = 0._pr
       !
       ! -------------------
       ! sound velocity square (only for the baryon component)
       ! -------------------
       !
       o_mattmm%cs2_nuc = o_mattmm%K_nuc / 9._pr / o_mattmm%h_nuc
       o_mattmm%cs2_b = o_mattmm%cs2_nuc
       o_mattmm%cs2_q = 0._pr
       !
       ! -------------------
       ! Pressure derivatives
       ! -------------------
       !
       !       do n = 2, i_coef%mm_nmax
       !          o_mattmm%a_d1_P_b_den(n) = 2.0 * i_den%n_nuc * o_mattmm%a_d1_e2a_b_den(n) + i_den%n_nuc**2 * d2_e2a_b_den(n)
       !       enddo
       !       do n = 1, i_coef%mm_nmax
       !          o_mattmm%a_d1_P_b_xe(n) =  i_den%n_nuc**2 * d2_e2a_b_n_xe(n)
       !       enddo
       !
       ! -------------------
       ! Third order derivative
       ! -------------------
       !
       !write(*,*)i_coef%mm_nsat,1.0 + 3 * i_den%xx,i_den%n_nuc
       !       d3_t2a_b_den =  i_coef%mm_TFGsat / ( 27.0 * i_coef%mm_nsat**3 ) * ( 1.0 + 3 * i_den%xx )**m73 * &
       !            & ( 4.0 * ffg - 5.0 * ( 1.0 + 3 * i_den%xx ) * fsky )
       !       o_mattmm%a_d3_e2a_b_den(:) = 0
       !       o_mattmm%a_d3_e2a_b_den(2) = d3_t2a_b_den
       !       sum = 0
       !       do n = 3, i_coef%mm_nmax
       !          tmp = (i_coef%mm_VCOEF(0,n) + i_coef%mm_VCOEF(1,n) * i_den%dn **2) * i_den%xx**(n-3) / i_coef%facto(n-3)
       !          sum = sum + tmp
       !          o_mattmm%a_d3_e2a_b_den(n) = d3_t2a_b_den + sum / ( 27.0 * i_coef%mm_nsat**3 )
       !       enddo
       !
       ! -------------------
       ! Contribution of the rearrangement
       ! terms to the densities in den
       ! -------------------
       !
       !    if (i_rea.eq.1) then

       !    endif
       !

    endif

    !  write(*,*)'meta_NR',i_den%n_nuc,i_den%dn,o_mattmm%e2v_b,o_mattmm%p_b,o_mattmm%mu_n, o_mattmm%mu_p
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0MM_setup_matter_NR
  !
  !
  subroutine matterBarT0MM_setup_matter_RL(i_coef,i_den,i_opt_beta,o_mattmm,o_mattmm2)

    implicit none

    ! input variables
    type (matterBarT0All_coef), intent(in)  :: i_coef
    type (matterBarT0All_den),  intent(in)  :: i_den
    logical,                    intent(in)  :: i_opt_beta
    ! output variables
    type (matterBarT0All_thermo),  intent(out)  :: o_mattmm
    type (matterBarT0All_thermo2), intent(out)  :: o_mattmm2
    !
    ! local variables
    !
    integer                      :: n
    !    real (kind=pr), dimension(0:5)  :: fac
    real (kind=pr)               :: tmp, sum
    ! NEW
    ! kinetic energy factors
    real (kind=pr)               :: coefC
    real (kind=pr)               :: msnc2, mspc2, msNM, msSM
    real (kind=pr)               :: gSM, gNM
    real (kind=pr)               :: x, zn, zp, zsn, zsp, znSM, zpSM, zNM, zsnSM, zspSM, zsNM
    real (kind=pr)               :: fn, fp, fsn, fsp, fnSM, fpSM, fNM, fsnSM, fspSM, fsNM
    real (kind=pr)               :: T3,m,ms,ms_p,ms_n,z,z_p,z_n,kF,kF_p,f,kF_n,K,Kt_n,Kt_p,T3_p,T3_n
    real (kind=pr)               :: rho_kin_n, rho_kin_p
    real (kind=pr)               :: epsk, e2v_kin_n, e2v_kin_p,mterm,nterm
    ! OLD
    ! kinetic energy factors
    real (kind=pr)               :: ffg, d1_ffg, d2_ffg
    real (kind=pr)               :: fsky, d1_fsky, d2_fsky
    real (kind=pr)               :: ffg_sym, fsky_sym
    ! first order derivatives
    real (kind=pr)               :: d1_t2aFG_b_den
    real (kind=pr)               :: d1_t2a_b_den, d1_t2a_b_xe
    real (kind=pr)               :: d1n_ms_n,d1n_z_n,d1z_f_n,d1n_f_n,d1n_epsk_n
    real (kind=pr)               :: d1n_ms_p,d1n_z_p,d1z_f_p,d1n_f_p,d1n_epsk_p
    real (kind=pr)               :: d1d_f_n,d1d_ms_n,d1d_z_n,d1d_epsk_n,d1d_kF_n
    real (kind=pr)               :: d1d_f_p,d1d_ms_p,d1d_z_p,d1d_epsk_p,d1d_kF_p
    ! second order derivatives
    real (kind=pr)               :: d2_t2aFG_b_den
    real (kind=pr)               :: d2_t2a_b_den, d2_t2a_b_n_xe, d2_t2a_b_xe
    real (kind=pr), dimension(0:4) :: d2_e2a_b_den, d2_e2a_b_n_xe, d2_e2a_b_xe
    real (kind=pr)               :: d2n_ms_n,d2n_z_n,d2z_f_n,d2n_f_n,d2n_epsk_n
    real (kind=pr)               :: d2n_ms_p,d2n_z_p,d2z_f_p,d2n_f_p,d2n_epsk_p
    ! third order derivatives
    real (kind=pr)               :: d3_t2a_b_den
    real (kind=pr)               :: chi, kappas, enthalpy
    real (kind=pr)               :: coefn, coefp
    ! parameters
    real (kind=pr), parameter    :: p13=1._pr/3._pr,  p23=2./3.,  p43=4./3.,  p53=5./3.
    real (kind=pr), parameter    :: m13=-1./3., m23=-2./3., m43=-4./3., m53=-5./3., m73 = -7./3.
    ! vcoef: interaction coefficient
    real (kind=pr), dimension(0:4) :: vcoef
    ! 1+3x
    real (kind=pr) :: up3x, up3xp23
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    ! *******************
    ! *******************
    ! Baryons at T = 0
    ! *******************
    ! *******************
    !    write(66,*)"Baryons"
    !    i_opt_beta2=.true.
    ffg=0.0; d1_ffg=0.0; d2_ffg=0.0; fsky=0.0; d1_fsky=0.0; d2_fsky=0.0; ffg_sym=0.0; fsky_sym=0.0;
    !
    ! For Relativitic Fermi gas Energy
    coefC = 1.0_pr / (8.0_pr * CST_pi2 * CST_hbc**3)
    !    if (coef%mm_type.eq."MMPO") then
    !       coefC = 0.0_pr
    !    endif
    !definitions of ms_p, ms_n, kF_p, kF_n,z_p,z_n 
    o_mattmm%ms_p = 1.0_pr / ( 1.0_pr + (i_coef%mm_mb - i_coef%mm_db*i_den%d_nuc)/i_coef%mm_nsat*i_den%n_nuc) !Effective proton mass
    o_mattmm%ms_n = 1.0_pr / ( 1.0_pr + (i_coef%mm_mb + i_coef%mm_db*i_den%d_nuc)/i_coef%mm_nsat*i_den%n_nuc) !Effective neutron mass
    kF_p = i_den%kF_p
    kF_n = i_den%kF_n
    z_p = CST_hbc * i_den%kF_p / ( CST_mpc2 * o_mattmm%ms_p )
    fsp = z_p*(1._pr+2._pr*z_p**2)*dsqrt(1._pr+z_p**2) - dlog(z_p+dsqrt(1._pr+z_p**2))
    z_n = CST_hbc * i_den%kF_n / ( CST_mnc2 * o_mattmm%ms_n)
    rho_kin_p = coefC * (CST_mpc2 * o_mattmm%ms_p)**4 * fsp
    e2v_kin_p = rho_kin_p - i_den%n_nuc*(1.0_pr - i_den%d_nuc)/2._pr*CST_mpc2 
    fsn = z_n*(1._pr+2._pr*z_n**2)*dsqrt(1._pr+z_n**2) - dlog(z_n+dsqrt(1._pr+z_n**2))
    rho_kin_n = coefC * ( CST_mnc2 * o_mattmm%ms_n)**4 * fsn
    e2v_kin_n = rho_kin_n - i_den%n_nuc*(1.0_pr + i_den%d_nuc)/2._pr*CST_mnc2
    T3_p = -1._pr
    T3_n = 1._pr
    !
    !allocation of some useful variables for symetric matter
    !
    ! -------------------
    ! Proton 
    ! -------------------
    !
    z = z_p
    K = i_coef%mm_mb - i_coef%mm_db*i_den%d_nuc
    ms = o_mattmm%ms_p * CST_mpc2
    m = CST_mpc2
    kF=kF_p
    T3 = T3_p
    f=fsp
    epsk = e2v_kin_p
    mterm = m*(1._pr - i_den%d_nuc)/2._pr
    nterm = -i_den%n_nuc/2._pr*CST_mpc2
    !
    !derivatives of effective mass with respect to density at constant asymmetry
    d1n_ms_p = -m*(K/i_coef%mm_nsat)*(ms/m)**2
    d2n_ms_p = m*2.0_pr*(K/i_coef%mm_nsat)**2*(ms/m)**3
    !
    !derivatives of z with respect to density at constant asymmetry
    d1n_z_p = z/(3.0_pr*i_den%n_nuc) + (CST_hbc/m)*(K)/i_coef%mm_nsat*kF
    d2n_z_p = -z/(3.0_pr*i_den%n_nuc**2) + d1n_z_p/(3.0_pr*i_den%n_nuc) &
         &+ (CST_hbc/(3.0_pr*m))*(K)/i_coef%mm_nsat*kF/i_den%n_nuc 
    !
    !derivatives of f with respect to z 
    d1z_f_p = 8._pr*z**2*(dsqrt(1._pr+z**2))
    d2z_f_p = 8._pr*z*((2._pr+3._pr*z**2)/dsqrt(1._pr+z**2))
    !
    !derivatives of f with respect to density at constant asymmetry
    d1n_f_p = d1z_f_p*d1n_z_p 
    d2n_f_p = d2z_f_p*d1n_z_p**2 + d1z_f_p*d2n_z_p
    !
    !derivatives of kinetic energy volumique density with respect to density at constant asymmetry
    d1n_epsk_p = 4._pr*coefC*ms**3*d1n_ms_p*f + coefC*ms**4*d1n_f_p - mterm
    d2n_epsk_p = 12._pr*coefC*ms**2*d1n_ms_p**2*f + 4._pr*coefC*ms**3*(d2n_ms_p*f+2._pr*d1n_ms_p*d1n_f_p)&
         & +coefC*ms**4*d2n_f_p
    !
    !derivative of kF with respect to constant asymmetry at constant density 
    d1d_kF_p=T3*kF/(3._pr*(1._pr+T3*i_den%d_nuc))
    if (i_den%d_nuc.ge.1.0_pr) then
       d1d_kF_p=0._pr
    endif
    !
    !derivative of ms with respect to asymmetry at constant density
    d1d_ms_p=-T3*i_coef%mm_db*i_den%n_nuc/i_coef%mm_nsat*m*(ms/m)**2
    !
    !derivative of z with respect to asymmetry at constant density 
    d1d_z_p=CST_hbc/(ms)*d1d_kF_p-CST_hbc*kF/(ms)**2*d1d_ms_p
    !    if (i_den%dn.ge.1) then
    !       d1d_z_p=0._pr
    !    endif
    !
    !derivative of f fonction with respect to constant asymetry at constant density
    d1d_f_p=d1d_z_p*d1z_f_p
    !	   
    !derivatives of kinetic energy per unit of volume density with respect to asymetry at constant density 
    d1d_epsk_p=4._pr*coefC*(ms)**3*d1d_ms_p*f+coefC*(ms)**4*d1d_f_p - nterm
    !
    ! -------------------
    ! Neutron 
    ! -------------------
    !
    z = z_n
    K = i_coef%mm_mb + i_coef%mm_db*i_den%d_nuc
    ms = o_mattmm%ms_n * CST_mnc2
    m = CST_mnc2
    kF=kF_n
    T3 = T3_n
    f=fsn
    epsk = e2v_kin_n
    mterm = m*(1._pr + i_den%d_nuc)/2._pr
    nterm = i_den%n_nuc/2._pr*CST_mnc2
    !
    !derivatives of effective mass with respect to density at constant asymmetry
    d1n_ms_n = -m*(K/i_coef%mm_nsat)*(ms/m)**2
    d2n_ms_n = m*2.0_pr*(K/i_coef%mm_nsat)**2*(ms/m)**3   
    !
    !derivatives of z with respect to density at constant asymmetry
    d1n_z_n = z/(3.0_pr*i_den%n_nuc) + (CST_hbc/m)*(K)/i_coef%mm_nsat*kF
    d2n_z_n = -z/(3.0_pr*i_den%n_nuc**2) + d1n_z_n/(3.0_pr*i_den%n_nuc) &
         &+ (CST_hbc/(3.0_pr*m))*(K)/i_coef%mm_nsat*kF/i_den%n_nuc    
    !
    !derivatives of f with respect to z 
    d1z_f_n = 8._pr*z**2*(dsqrt(1._pr+z**2))
    d2z_f_n = 8._pr*z*((2._pr+3._pr*z**2)/dsqrt(1._pr+z**2))
    !
    !derivatives of f with respect to density at constant asymmetry
    d1n_f_n = d1z_f_n*d1n_z_n 
    d2n_f_n = d2z_f_n*d1n_z_n**2 + d1z_f_n*d2n_z_n
    !
    !derivatives of kinetic energy volumique density with respect to density at constant asymmetry
    d1n_epsk_n = 4._pr*coefC*ms**3*d1n_ms_n*f + coefC*ms**4*d1n_f_n - mterm
    d2n_epsk_n = 12._pr*coefC*ms**2*d1n_ms_n**2*f + 4._pr*coefC*ms**3*(d2n_ms_n*f+2._pr*d1n_ms_n*d1n_f_n)+coefC*ms**4*d2n_f_n
    !
    !derivative of kF with respect to asymmetry at constant density 
    d1d_kF_n=T3*kF/(3._pr*(1+T3*i_den%d_nuc))
    if (i_den%d_nuc.le.-1.0_pr) then
       d1d_kF_n = 0._pr
    endif
    !
    !derivative of ms with respect to asymmetry at constant density
    d1d_ms_n=-T3*i_coef%mm_db*i_den%n_nuc/i_coef%mm_nsat*m*(ms/m)**2
    !
    !derivative of z with respect of asymmetry at constant density 
    d1d_z_n=CST_hbc/(ms)*d1d_kF_n-CST_hbc*kF/(ms)**2*d1d_ms_n
    !
    !derivative of f with respect to asymmetry at constant density
    d1d_f_n=d1d_z_n*d1z_f_n
    !	   
    !derivatives of kinetic energy per unit volume density with respect to asymmetry at constant density 
    d1d_epsk_n=4._pr*coefC*(ms)**3*d1d_ms_n*f+coefC*(ms)**4*d1d_f_n - nterm
    !
    !       write(*,*)" test "
    !       write(*,*)
    !
    ! -------------------
    ! Density correction u_alpha(x,delta)
    ! -------------------
    !
    do n = 0, i_coef%mm_nmax
       o_mattmm2%udc(n) = ( 1._pr - ( - 3._pr * i_den%xx )**(i_coef%mm_nmax+1-n) * &
            & dexp( - ( i_coef%mm_bsat + i_coef%mm_bsym * i_den%d_nuc**2 ) * i_den%n_nuc / i_coef%mm_nsat ) ) 
       o_mattmm2%udcsat(n) = ( 1._pr - ( - 3._pr * i_den%xx )**(i_coef%mm_nmax+1-n) * &
            & dexp( - i_coef%mm_bsat * i_den%n_nuc / i_coef%mm_nsat ) ) 
       o_mattmm2%udcNM(n) = ( 1._pr - ( - 3._pr * i_den%xx )**(i_coef%mm_nmax+1-n) * &
            & dexp( - (i_coef%mm_bsat+i_coef%mm_bsym) * i_den%n_nuc / i_coef%mm_nsat ) ) 
       ! first derivative:
       o_mattmm2%d1_udc(n) = 0.0_pr
       o_mattmm2%d2_udc(n) = 0.0_pr 
! The derivatives are not always zero when xx=0, but this is not a problem, since the term involving the derivatives always
! end up cancelling out at xx=0. 
! In addition, due to precision issues, xx is almost always non zero
       if (i_den%xx.ne.0.0_pr) then
          o_mattmm2%d1_udc(n) = ( i_coef%mm_nmax + 1 - n - &
               & 3 * ( i_coef%mm_bsat + i_coef%mm_bsym * i_den%d_nuc**2 ) * i_den%xx ) * &
               & ( o_mattmm2%udc(n) - 1.0_pr ) / i_den%xx
          o_mattmm2%d2_udc(n) = ( - ( i_coef%mm_nmax + 1 - n ) * ( i_coef%mm_nmax - n ) + &
               & 6 * ( i_coef%mm_bsat + i_coef%mm_bsym * i_den%d_nuc**2 ) * i_den%xx * ( i_coef%mm_nmax + 1 - n ) - &
               & 9 * ( i_coef%mm_bsat + i_coef%mm_bsym * i_den%d_nuc**2 )**2 * i_den%xx**2 ) * &
               & ( 1.0_pr - o_mattmm2%udc(n) ) / i_den%xx**2
       endif
    enddo
    !
    ! -------------------
    ! full interaction parameter v(x,delta)
    ! -------------------
    !
    do n = 0, i_coef%mm_nmax
       vcoef(n) = i_coef%mm_VCOEF(0,n) + i_coef%mm_VCOEF(1,n) * i_den%d_nuc**2 + &
            & i_coef%mm_VCOEF(2,n) * i_den%d_nuc**4
    enddo
    !
    ! -------------------
    ! 1+3x, (1+3x)^2/3
    ! -------------------
    up3x = ( 1.0_pr + 3 * i_den%xx )
    up3xp23 = ( 1.0_pr + 3 * i_den%xx )**CST_p23
    !       up3x = 1.0_pr
    !       up3xp23 = 1.0_pr
    !
    ! -------------------
    ! Effective mass
    ! -------------------
    !
    msnc2 = CST_mnc2 / ( 1.0_pr + (i_coef%mm_mb + i_coef%mm_db * i_den%d_nuc ) * up3x )
    mspc2 = CST_mpc2 / ( 1.0_pr + (i_coef%mm_mb - i_coef%mm_db * i_den%d_nuc ) * up3x )
    !
    ! -------------------
    ! function f: free Fermi gas
    ! -------------------
    !
    zn = CST_hbc * i_den%kf_n / CST_mnc2
    zp = CST_hbc * i_den%kf_p / CST_mpc2
    !
    fn = zn * ( 1.0_pr + 2.0_pr*zn**2 ) * dsqrt( 1.0_pr + zn**2 ) - dlog ( zn + dsqrt( 1.0_pr + zn**2 )) 
    fp = zp * ( 1.0_pr + 2.0_pr*zp**2 ) * dsqrt( 1.0_pr + zp**2 ) - dlog ( zp + dsqrt( 1.0_pr + zp**2 )) 
    !
    ! -------------------
    ! function fs: including effective mass
    ! -------------------
    !fsn and fsp have already be defined
    !
    if (.not.i_opt_beta) then
       !
       ! -------------------
       ! energy per particle
       ! -------------------
       !
       ! kinetic energy : Fermi Gas
       !       o_mattmm%t2aFG_b = coefC * ( CST_mnc2**4 * fn + CST_mpc2**4 * fp ) / i_den%n_nuc
       ! kinetic energy : total
       !       o_mattmm%t2a_b = coefC * ( ms_n**4 * fsn + ms_p**4 * fsp ) / i_den%n_nuc - CST_mnc2*(1._pr + i_den%dn)/2._pr &
       !                        & - CST_mpc2*(1._pr - i_den%dn)/2._pr
       ! kinetic energy per unit volum : Fermi Gas
       !o_mattmm%t2vFG_b = o_mattmm%t2aFG_b * i_den%n_nuc
       !
       ! kinetic energy per unit volum : total (proton + neutron)
       !       o_mattmm%t2v_b = o_mattmm%t2a_b * i_den%n_nuc
       o_mattmm%t2v_nuc = e2v_kin_n + e2v_kin_p
       ! kinetic energy per baryon total (proton + neutron) :
       o_mattmm%t2a_nuc = o_mattmm%t2v_nuc / i_den%n_nuc

       ! potential energy and total energy
       do n = 0, i_coef%mm_nmax
          o_mattmm2%a_v2a_order_n(n) = vcoef(n) * (i_den%xx**n) / i_coef%facto(n) * o_mattmm2%udc(n) !Individual terms of the sum
          if (n.eq.0) then
             o_mattmm2%a_v2a(n) = o_mattmm2%a_v2a_order_n(n)
          else
             o_mattmm2%a_v2a(n) = o_mattmm2%a_v2a(n-1) + o_mattmm2%a_v2a_order_n(n) ! Partial contributions to the energy per particle
          endif
          o_mattmm2%a_e2a_nuc(n) = o_mattmm%t2a_nuc + o_mattmm2%a_v2a(n)
          o_mattmm2%a_e2v_nuc(n) = o_mattmm%t2v_nuc + i_den%n_nuc * o_mattmm2%a_v2a(n)
       enddo
       o_mattmm%epot2a_nuc = o_mattmm2%a_v2a(i_coef%mm_nmax) !Total potential contribution on the energy per baryon
       o_mattmm%epot2v_nuc = i_den%n_nuc * o_mattmm2%a_v2a(i_coef%mm_nmax) !Total potential contribution on the energy density
       o_mattmm%e2a_nuc = o_mattmm2%a_e2a_nuc(i_coef%mm_nmax) !Total energy per baryon
       o_mattmm%e2a_b = o_mattmm%e2a_nuc 
       o_mattmm%e2a_q = 0._pr
       o_mattmm%e2v_nuc = o_mattmm%e2a_nuc * i_den%n_nuc 
       o_mattmm%e2v_b = o_mattmm%e2v_nuc
       o_mattmm%e2v_q = 0._pr
       o_mattmm%rho_nuc = i_den%n_p * CST_mpc2 + i_den%n_n * CST_mnc2 + o_mattmm%e2v_nuc ! Total energy density
       o_mattmm%rho_b = o_mattmm%rho_nuc
       o_mattmm%rho_q = 0._pr
       !
       ! -------------------
       ! symmetry energy per particle
       ! -------------------
       !
       ! FG contribution
       zNM = CST_hbc / CST_mnc2 * i_den%kf_nuc * 2**CST_p13 
       znSM = CST_hbc / CST_mnc2 * i_den%kf_nuc 
       zpSM = CST_hbc / CST_mpc2 * i_den%kf_nuc 
       x=zNM
       fNM = x*(1._pr+2._pr*x**2)*dsqrt(1._pr+x**2) - dlog(x+dsqrt(1._pr+x**2))
       x=znSM
       fnSM = x*(1._pr+2._pr*x**2)*dsqrt(1._pr+x**2) - dlog(x+dsqrt(1._pr+x**2))
       x=zpSM
       fpSM = x*(1._pr+2._pr*x**2)*dsqrt(1._pr+x**2) - dlog(x+dsqrt(1._pr+x**2))
       o_mattmm%tsymFG_nuc = coefC * CST_mnc2**4 * fNM - coefC * ( CST_mnc2**4 * fnSM + CST_mpc2**4 * fpSM ) &
            & - (  CST_mnc2 -CST_mpc2 ) / 2.0_pr
       !       o_mattmm%tsymFG_b = i_coef%mm_TFGsat * up3xp23 * ( 2**CST_p23 - 1.0_pr )
       !       o_mattmm%tsym2FG_b = 0.25_pr * i_coef%mm_TFGsat * ( 1.0 + 3 * i_den%xx )**p23 * ffg_sym
       ! Kinetic contribution
       !       o_mattmm%tsym_b = i_coef%mm_TFGsat * ( 1.0_pr + i_coef%mm_kappaNM )!* ( 2**CST_p23 * ( 1.0_pr + up3x*i_coef%mm_kappaNM ) )!&
       !       o_mattmm%tsym_b = i_coef%mm_TFGsat * up3xp23 * ( 1.0_pr + up3x*i_coef%mm_kappaNM )!* ( 2**CST_p23 * ( 1.0_pr + up3x*i_coef%mm_kappaNM ) )!&
       !         &            - ( 1.0_pr + up3x*i_coef%mm_kappas ) )
       gSM = 1.0_pr + (i_coef%mm_mb)*up3x
       gNM = 1.0_pr + (i_coef%mm_mb + i_coef%mm_db )*up3x
       zsNM = CST_hbc * i_den%kf_nuc / CST_mnc2 * 2.0_pr**CST_p13 * gNM 
       zsnSM = CST_hbc * i_den%kf_nuc / CST_mnc2 * gSM 
       zspSM = CST_hbc * i_den%kf_nuc / CST_mpc2 * gSM 
       x=zsNM
       fsNM = x*(1._pr+2._pr*x**2)*dsqrt(1._pr+x**2) - dlog(x+dsqrt(1._pr+x**2))
       x=zsnSM
       fsnSM = x*(1._pr+2._pr*x**2)*dsqrt(1._pr+x**2) - dlog(x+dsqrt(1._pr+x**2))
       x=zspSM
       fspSM = x*(1._pr+2._pr*x**2)*dsqrt(1._pr+x**2) - dlog(x+dsqrt(1._pr+x**2))
       o_mattmm%tsym_nuc = coefC * (CST_mnc2/gNM)**4 * fsNM / i_den%n_nuc &
            & - coefC * ( (CST_mnc2/gSM)**4 * fsnSM + (CST_mpc2/gSM)**4 * fspSM ) / i_den%n_nuc &
            & - (  CST_mnc2 -CST_mpc2 ) / 2.0_pr
       !*i_den%n_nuc - 2*coefC*msSM**4*fsSM/i_den%n_nuc &
       !      &+ CST_mnuc2*i_den%n_nuc
       !       o_mattmm%tsym_b = i_coef%mm_TFGsat * up3xp23 * ( 2**CST_p23 * ( 1.0_pr + up3x*i_coef%mm_kappaNM ) - &
       !         &            ( 1.0_pr + up3x*i_coef%mm_kappas ) )
       !       write(*,*)'check2:',i_coef%mm_kappas,i_coef%mm_kappaNM,i_coef%mm_TFGsat,2**CST_p23,up3xp23 
       !       write(*,*)'check2:',i_den%n_nuc,o_mattmm%tsym_b
       !       write(*,*)'check2:', o_mattmm%udcsat(0), o_mattmm%udcNM(0)
       !
       ! -------------------
       ! symmetry energy S_2 per particle
       ! -------------------
       !
       ! FG contribution
       o_mattmm%tsym2FG_nuc = 5.0_pr/9.0_pr * i_coef%mm_TFGsat * up3xp23 
       !       o_mattmm%tsym2FG_b = 0.25_pr * i_coef%mm_TFGsat * ( 1.0 + 3 * i_den%xx )**p23 * ffg_sym
       ! Kinetic contribution
       o_mattmm%tsym2_nuc = 5.0_pr/9.0_pr * i_coef%mm_TFGsat * up3xp23 * ( 1.0_pr &
            & + up3x * (i_coef%mm_mb + 3 * i_coef%mm_db) )
       !       o_mattmm%tsym2_b = 0.25_pr * i_coef%mm_TFGsat * ( 1.0 + 3 * i_den%xx )**p23 * &
       !            & ( ffg_sym + ( 1.0 + 3 * i_den%xx ) * fsky_sym )
    endif
    ! potential contribution
    do n = 0, i_coef%mm_nmax
       o_mattmm2%a_vsym_order_n(n) = (i_den%xx**n) / i_coef%facto(n) * ( &
            ( i_coef%mm_VCOEF(0,n) + i_coef%mm_VCOEF(1,n) + i_coef%mm_VCOEF(2,n) ) * o_mattmm2%udcNM(n) - &
            ( i_coef%mm_VCOEF(0,n) ) * o_mattmm2%udcsat(n) )
    enddo
    o_mattmm2%a_vsym(0) = o_mattmm2%a_vsym_order_n(0)
    do n = 1, i_coef%mm_nmax
       o_mattmm2%a_vsym(n) = o_mattmm2%a_vsym(n-1) + o_mattmm2%a_vsym_order_n(n)
    enddo
    ! potential contribution S_2
    do n = 0, i_coef%mm_nmax
       o_mattmm2%a_vsym2_order_n(n) = (i_den%xx**n) / i_coef%facto(n) * ( i_coef%mm_VCOEF(1,n) * o_mattmm2%udcsat(n) + &
            i_coef%mm_VCOEF(0,n) * i_coef%mm_bsym * up3x * ( 1.0_pr - o_mattmm2%udcsat(n) ) )
    enddo
    o_mattmm2%a_vsym2(0) = o_mattmm2%a_vsym2_order_n(0)
    do n = 1, i_coef%mm_nmax
       o_mattmm2%a_vsym2(n) = o_mattmm2%a_vsym2(n-1) + o_mattmm2%a_vsym2_order_n(n)
    enddo
    if (.not.i_opt_beta) then
       ! total symmetry energy: kinetic + potential
       do n = 0, i_coef%mm_nmax
          o_mattmm2%a_esym_nuc(n) = o_mattmm%tsym_nuc + o_mattmm2%a_vsym(n)
       enddo
       o_mattmm%esym_nuc = o_mattmm2%a_esym_nuc(i_coef%mm_nmax)
       o_mattmm%esym_b = o_mattmm%esym_nuc
       o_mattmm%esym_q = 0._pr
       o_mattmm%esympot_nuc = o_mattmm2%a_vsym(i_coef%mm_nmax)
       ! total symmetry energy S_2: kinetic + potential
       do n = 0, i_coef%mm_nmax
          o_mattmm2%a_esym2_nuc(n) = o_mattmm%tsym2_nuc + o_mattmm2%a_vsym2(n)
       enddo
       o_mattmm%esym2_nuc = o_mattmm2%a_esym2_nuc(i_coef%mm_nmax)
       o_mattmm%esym2_b = o_mattmm%esym2_nuc
       o_mattmm%esym2_q = 0._pr
       o_mattmm%esym2pot_nuc = o_mattmm2%a_vsym2(i_coef%mm_nmax)
    endif
    !
    ! -------------------
    ! Chemical potentials
    ! -------------------
    ! mu_np (neutron-proton chemical potential difference)
    o_mattmm%mut_np = 2._pr/i_den%n_nuc * (d1d_epsk_n + d1d_epsk_p)
    o_mattmm%mu_pot_np = 0.0_pr
    do n = 0, i_coef%mm_nmax
       o_mattmm%mu_pot_np = o_mattmm%mu_pot_np + 2 * (i_den%xx**n) / i_coef%facto(n) * ( &
            &   ( 2 * i_coef%mm_VCOEF(1,n) * i_den%d_nuc + i_coef%mm_VCOEF(2,n) * 4 * i_den%d_nuc**3 ) * o_mattmm2%udc(n) + &
            &   2 * i_den%d_nuc * i_coef%mm_bsym * vcoef(n) * up3x * ( 1 - o_mattmm2%udc(n) ) )
    enddo
    o_mattmm%mu_np = o_mattmm%mut_np + o_mattmm%mu_pot_np + CST_mnc2 - CST_mpc2
    o_mattmm%nu_np = o_mattmm%mut_np + o_mattmm%mu_pot_np
    if (.not.i_opt_beta) then
       ! mu_n and mu_p
       !
       o_mattmm%mut_n= d1n_epsk_n + d1n_epsk_p + T3_n*(1._pr + T3_p*i_den%d_nuc)/i_den%n_nuc *(d1d_epsk_n + d1d_epsk_p)
       o_mattmm%mut_p= d1n_epsk_p + d1n_epsk_n + T3_p*(1._pr + T3_n*i_den%d_nuc)/i_den%n_nuc *(d1d_epsk_p + d1d_epsk_n) 
       !
       ! mu_is (baryon chemical potential at fixed asymmetry)
       o_mattmm%mu_pot_is = 0._pr
       do n = 0, i_coef%mm_nmax
          o_mattmm%mu_pot_is = o_mattmm%mu_pot_is + (i_den%xx**n) / i_coef%facto(n) * vcoef(n) * &
               & ( o_mattmm2%udc(n) +  up3x / 3.0_pr * o_mattmm2%d1_udc(n) ) 
       enddo
       if (i_coef%mm_nmax.ge.1) then
          do n = 1, i_coef%mm_nmax
             o_mattmm%mu_pot_is = o_mattmm%mu_pot_is + (i_den%xx**(n-1)) / i_coef%facto(n-1) * vcoef(n) *&
                  & o_mattmm2%udc(n) * up3x / 3.0_pr
          enddo
       endif
       !
       o_mattmm%mu_pot_n = o_mattmm%mu_pot_is + i_den%n_p / i_den%n_nuc * o_mattmm%mu_pot_np
       o_mattmm%mu_pot_p = o_mattmm%mu_pot_is - i_den%n_n / i_den%n_nuc * o_mattmm%mu_pot_np
       !
       !       do n = 0, i_coef%mm_nmax
       !          o_mattmm%mu_pot_n = o_mattmm%mu_pot_n + (i_den%xx**n) / i_coef%facto(n) * vcoef(n) * &
       !               & ( o_mattmm%udc(n) +  up3x / 3.0_pr * o_mattmm%d1_udc(n) )
       !          o_mattmm%mu_pot_p = o_mattmm%mu_pot_p + (i_den%xx**n) / i_coef%facto(n) * vcoef(n) * &
       !               & ( o_mattmm%udc(n) +  up3x / 3.0_pr * o_mattmm%d1_udc(n) )
       !       enddo
       !       if (i_coef%mm_nmax.ge.1) then
       !          do n = 1, i_coef%mm_nmax
       !             o_mattmm%mu_pot_n = o_mattmm%mu_pot_n + (i_den%xx**(n-1)) / i_coef%facto(n-1) * vcoef(n) *&
       !                  & o_mattmm%udc(n) * up3x / 3.0_pr
       !             o_mattmm%mu_pot_p = o_mattmm%mu_pot_p + (i_den%xx**(n-1)) / i_coef%facto(n-1) * vcoef(n) *&
       !                  & o_mattmm%udc(n) * up3x / 3.0_pr
       !          enddo
       !       endif
       !
       o_mattmm%mu_n = o_mattmm%mut_n + o_mattmm%mu_pot_n + CST_mnc2
       o_mattmm%nu_n = o_mattmm%mut_n + o_mattmm%mu_pot_n
       o_mattmm%mu_p = o_mattmm%mut_p + o_mattmm%mu_pot_p + CST_mpc2
       o_mattmm%nu_p = o_mattmm%mut_p + o_mattmm%mu_pot_p
       !
       ! -------------------
       ! Effective mass
       ! -------------------
       !
       !o_mattmm%ms_n = ms_n
       !o_mattmm%ms_p = ms_p
       !
       ! -------------------
       ! Mean-Field
       ! -------------------
       !
       o_mattmm%umf_kin_n = o_mattmm%mut_n-(CST_hbc*kF_n)**2/(2*ms_n)
       o_mattmm%umf_kin_p = o_mattmm%mut_p-(CST_hbc*kF_p)**2/(2*ms_p)
       !
       o_mattmm%umf_n = o_mattmm%umf_kin_n + o_mattmm%mu_pot_n
       o_mattmm%umf_p = o_mattmm%umf_kin_p + o_mattmm%mu_pot_p
       !
       ! -------------------
       ! Fermi energy
       ! -------------------
       !
       o_mattmm%EF_n = 0.5_pr * CST_htm * i_den%kf_n**2
       o_mattmm%EF_p = 0.5_pr * CST_htm * i_den%kf_p**2
       o_mattmm%EF_nuc = 0.5_pr * CST_htm * i_den%kf_nuc**2
       !
       o_mattmm%mu_u = 0._pr
       o_mattmm%mu_d = 0._pr
       o_mattmm%mu_s = 0._pr
       o_mattmm%nu_u = 0._pr
       o_mattmm%nu_d = 0._pr
       o_mattmm%nu_s = 0._pr
       o_mattmm%gap_n = 0._pr
       o_mattmm%gap_p = 0._pr
       o_mattmm%gap_lowd_n = 0._pr
       o_mattmm%gap_lowd_p = 0._pr
       !
       ! -------------------
       ! First order derivatives
       ! -------------------
       !
       ! Kinetic energy : Fermi Gas
       !       d1_t2aFG_b_den =  1._pr / 6._pr * i_coef%mm_TFGsat / i_coef%mm_nsat * ( 1.0 + 3 * i_den%xx )**m13 * 2 * ffg
       ! Kinetic energy : total
       !       d1_t2a_b_den = 1._pr / 6._pr * i_coef%mm_TFGsat / i_coef%mm_nsat * ( 1.0 + 3 * i_den%xx )**m13 * &
       !            & ( 2.0 * ffg + 5.0 * ( 1.0 + 3 * i_den%xx ) * fsky )
    endif
    !    d1_t2a_b_xe = - i_coef%mm_TFGsat * ( 1.0 + 3 * i_den%xx )**p23 * ( d1_ffg + ( 1.0 + 3 * i_den%xx ) * d1_fsky )
    !    if (.not.i_opt_beta) then
    ! Binding energy
    !       o_mattmm%a_pv(:) = 0
    !       o_mattmm%a_d1_e2a_b_den(0) =  d1_t2a_b_den
    !       do n = 1, i_coef%mm_nmax
    !          tmp = p13 / i_coef%mm_nsat * ( i_coef%mm_VCOEF(0,n) + i_coef%mm_VCOEF(1,n) * i_den%dn**2 ) * &
    !               & i_den%xx**(n-1) / i_coef%facto(n-1)
    !          o_mattmm%a_pv_order_n(n) = i_den%n_nuc**2 * tmp
    !          o_mattmm%a_pv(n) = o_mattmm%a_pv(n-1) + tmp
    !          o_mattmm%a_d1_e2a_b_den(n) = o_mattmm%a_d1_e2a_b_den(n-1) + tmp
    !       enddo
    !    endif
    !    do n = 0, i_coef%mm_nmax
    !       o_mattmm%a_d1_e2a_b_xe(n) = d1_t2a_b_xe - 4 * i_den%dn * o_mattmm%a_vsym(n)
    !    enddo
    if (.not.i_opt_beta) then
       !
       ! -------------------
       ! Pressure
       ! -------------------
       !
       !o_mattmm%PFG_b = i_coef%mm_nsat * i_coef%mm_TFGsat / 3.0_pr * up3x * up3xp23 * ffg
       !       write(*,*)'test2 (p):',epsk_kin_n/i_den%n_nuc,epsk_kin_p/i_den%n_nuc,d1n_epsk_n,d1n_epsk_p
       o_mattmm%pre_kin_nuc = - e2v_kin_n + i_den%n_nuc * d1n_epsk_n - e2v_kin_p + i_den%n_nuc * d1n_epsk_p
       !       write(*,*)'pression (kin):',o_mattmm%Pt_b
       o_mattmm%pre_pot_nuc = vcoef(0) * o_mattmm2%d1_udc(0)
       do n = 1, i_coef%mm_nmax
          o_mattmm%pre_pot_nuc = o_mattmm%pre_pot_nuc + (i_den%xx**(n-1)) / i_coef%facto(n) * &
               & vcoef(n) * ( n * o_mattmm2%udc(n) + i_den%xx * o_mattmm2%d1_udc(n) )
       enddo
       o_mattmm%pre_pot_nuc = i_coef%mm_nsat / 3.0_pr * up3x**2 * o_mattmm%pre_pot_nuc
       !       write(*,*)'pression (pot):',o_mattmm%P_pot_b
       o_mattmm%pre_nuc = o_mattmm%pre_kin_nuc + o_mattmm%pre_pot_nuc
       !       write(*,*)'pression (tot):',o_mattmm%p_b
       o_mattmm%pre_b = o_mattmm%pre_nuc
       o_mattmm%pre_q = 0._pr
    endif
    !
    if (.not.i_opt_beta) then
       !
       ! -------------------
       ! Second order derivatives
       ! -------------------
       !
       ! Derivative of the Fermi Gas energy
       !       d2_t2aFG_b_den =  - 1._pr / 9._pr * i_coef%mm_TFGsat / (i_coef%mm_nsat**2) * ( 1.0 + 3 * i_den%xx )**m43 * ffg
       ! Derivative of the Kinetic energy
       !       d2_t2a_b_den = 1._pr / 9._pr * i_coef%mm_TFGsat / (i_coef%mm_nsat**2) * ( 1.0 + 3 * i_den%xx )**m43 * &
       !            & ( - ffg + 5 * ( 1.0 + 3 * i_den%xx ) * fsky )
       !       d2_t2a_b_n_xe = m13 * i_coef%mm_TFGsat / i_coef%mm_nsat * ( 1.0 + 3 * i_den%xx )**m13 * &
       !            & ( 2.0 * d1_ffg + 5 * ( 1.0 + 3 * i_den%xx ) * d1_fsky )
       !       d2_t2a_b_xe = 2 * i_coef%mm_TFGsat * ( 1.0 + 3 * i_den%xx )**p23 * ( d2_ffg + ( 1.0 + 3 * i_den%xx ) * d2_fsky )
       ! 2nd derivatives / den and potential incompressibility
       !       sum = 0
       !       o_mattmm%a_Kv(:) = 0
       !       do n = 2, i_coef%mm_nmax
       !          tmp = ( i_coef%mm_VCOEF(0,n) + i_coef%mm_VCOEF(1,n) * i_den%dn**2 ) * i_den%xx**(n-2) / i_coef%facto(n-2)
       !          sum = sum + tmp
       !          d2_e2a_b_den(n) = d2_t2a_b_den + sum / ( 9.0 * i_coef%mm_nsat**2 )
       !          o_mattmm%a_Kv_order_n(n) = 9.0 * ( 1.0 + 3 * i_den%xx )**2 * tmp + 18.0 / i_den%n_nuc * o_mattmm%a_pv_order_n(n)
       !          o_mattmm%a_Kv(n) = o_mattmm%a_Kv(n-1) + o_mattmm%a_Kv_order_n(n)
       !       enddo
       ! 2nd derivative / den / xe
       !       sum = 0
       !       do n = 1, i_coef%mm_nmax
       !          sum = sum - 4.0 * i_den%dn  * i_coef%mm_VCOEF(1,n) * i_den%xx**(n-1) / i_coef%facto(n-1)
       !          d2_e2a_b_n_xe(n) = d2_t2a_b_n_xe + sum / ( 3 * i_coef%mm_nsat )
       !       enddo
       ! 2nd derivative / xe
       !       do n = 0, i_coef%mm_nmax
       !          d2_e2a_b_xe(n) = d2_t2a_b_xe + 8.0 * o_mattmm%a_vsym(n)
       !       enddo
       ! d1_mu_np_xe
       !       do n = 1, i_coef%mm_nmax
       !          o_mattmm%a_d1_mu_np_xe(n) = - d2_e2a_b_xe(n)
       !       enddo
       !
       ! -------------------
       ! Incompressibility
       ! -------------------
       !
       !       o_mattmm%KFG_b = - i_coef%mm_TFGsat * up3xp23 * ffg + 18 * o_mattmm%PFG_b / i_den%n_nuc
       !       write(*,*)"test K:",d2n_epsk_n,d2n_epsk_p

       o_mattmm%K_kin_nuc = 9._pr * i_den%n_nuc * d2n_epsk_n + 9._pr * i_den%n_nuc * d2n_epsk_p
       !       write(*,*)"test K:",d2n_epsk_n,d2n_epsk_p,o_mattmm%Kt_b
       !
       o_mattmm%K_pot_nuc = 0.0_pr
       do n = 0, i_coef%mm_nmax
          o_mattmm%K_pot_nuc = o_mattmm%K_pot_nuc + i_den%xx**n / i_coef%facto(n) * &
               & vcoef(n) * o_mattmm2%d2_udc(n)
       enddo
       if (i_coef%mm_nmax.ge.1) then
          do n = 1, i_coef%mm_nmax
             o_mattmm%K_pot_nuc = o_mattmm%K_pot_nuc + i_den%xx**(n-1) / i_coef%facto(n-1) * &
                  & vcoef(n) * 2 * o_mattmm2%d1_udc(n)
          enddo
       endif
       if (i_coef%mm_nmax.ge.2) then
          do n = 2, i_coef%mm_nmax
             o_mattmm%K_pot_nuc = o_mattmm%K_pot_nuc + i_den%xx**(n-2) / i_coef%facto(n-2) * &
                  & vcoef(n) * o_mattmm2%udc(n)
          enddo
       endif
       o_mattmm%K_pot_nuc = up3x**2 * o_mattmm%K_pot_nuc + 18 * o_mattmm%pre_pot_nuc / i_den%n_nuc
       !
       o_mattmm%K_nuc = o_mattmm%K_kin_nuc
       o_mattmm%K_b = o_mattmm%K_nuc
       o_mattmm%K_q = 0._pr
       !       
       !    write(66,*)o_mattmm%k_b(4),d2e2a_b0_den2(4),o_mattmm%d1e2a_b_den(4),i_den%n_nuc
       !
       ! Enthalpy
       o_mattmm%h_nuc = CST_mnuc2 + o_mattmm%e2a_nuc + o_mattmm%pre_nuc / i_den%n_nuc
       o_mattmm%h_b = o_mattmm%h_nuc
       o_mattmm%h_q = 0._pr
       ! -------------------
       ! sound velocity square (only for the baryon component)
       ! -------------------
       !
       o_mattmm%cs2_nuc = o_mattmm%K_nuc / 9._pr / o_mattmm%h_nuc
       o_mattmm%cs2_b = o_mattmm%cs2_nuc
       o_mattmm%cs2_q = 0._pr
       !
       ! -------------------
       ! Pressure derivatives
       ! -------------------
       !
       !       do n = 2, i_coef%mm_nmax
       !          o_mattmm%a_d1_P_b_den(n) = 2.0 * i_den%n_nuc * o_mattmm%a_d1_e2a_b_den(n) + i_den%n_nuc**2 * d2_e2a_b_den(n)
       !       enddo
       !       do n = 1, i_coef%mm_nmax
       !          o_mattmm%a_d1_P_b_xe(n) =  i_den%n_nuc**2 * d2_e2a_b_n_xe(n)
       !       enddo
       !
       ! -------------------
       ! Third order derivative
       ! -------------------
       !
       !write(*,*)i_coef%mm_nsat,1.0 + 3 * i_den%xx,i_den%n_nuc
       !       d3_t2a_b_den =  i_coef%mm_TFGsat / ( 27.0 * i_coef%mm_nsat**3 ) * ( 1.0 + 3 * i_den%xx )**m73 * &
       !            & ( 4.0 * ffg - 5.0 * ( 1.0 + 3 * i_den%xx ) * fsky )
       !       o_mattmm%a_d3_e2a_b_den(:) = 0
       !       o_mattmm%a_d3_e2a_b_den(2) = d3_t2a_b_den
       !       sum = 0
       !       do n = 3, i_coef%mm_nmax
       !          tmp = (i_coef%mm_VCOEF(0,n) + i_coef%mm_VCOEF(1,n) * i_den%dn **2) * i_den%xx**(n-3) / i_coef%facto(n-3)
       !          sum = sum + tmp
       !          o_mattmm%a_d3_e2a_b_den(n) = d3_t2a_b_den + sum / ( 27.0 * i_coef%mm_nsat**3 )
       !       enddo
       !
       ! -------------------
       ! Contribution of the rearrangement
       ! terms to the densities in den
       ! -------------------
       !
       !    if (i_rea.eq.1) then

       !    endif
       !

    endif
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !    
  end subroutine matterBarT0MM_setup_matter_RL
  !
end module matterBarT0MMCore
