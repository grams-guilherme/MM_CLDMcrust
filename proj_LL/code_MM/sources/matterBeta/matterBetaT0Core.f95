!
! =============================================================
!
!                        MODULE MatterBetaT0Core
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
! Latest revision - 05-02-2021
! -------------------------------------------------------------

module matterBetaT0Core

  use acc; use cst; use commType;
  use matterBetaT0Type;
  use matterBarT0AllCore; use matterBarT0AllType;
  use matterLepT0Core; use matterLepT0Type;
  use matterLepT0Coef;
  use matterLepT0Den;

  implicit none

  public &
       matterBetaT0_setup_matter

  private &
       matterBetaT0_npe, &
       matterBetaT0_npemuon
  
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
  subroutine matterBetaT0_setup_matter(n_nuc, d_nuc, beta_muon, beta_neutrino, coefbar, &
       & coeflep, denbeta, mattall, mattlep, mattbeta)
    !
    implicit none
    !
    ! input variables
    !
    real (kind=pr),                           intent(in)  :: n_nuc, d_nuc
    TYPE (matterBarT0All_coef),               intent(in)  :: coefbar
    TYPE (matterLepT0_coef),                  intent(in)  :: coeflep
    character(len=common_length_max), intent(in)  :: beta_muon
    character(len=common_length_max), intent(in)  :: beta_neutrino
    !
    ! output variables
    !
    TYPE (matterBetaT0_den),       intent(out) :: denbeta
    TYPE (matterBarT0All_thermo),  intent(out) :: mattall
    TYPE (matterLepT0_thermo),     intent(out) :: mattlep
    TYPE (matterBetaT0_thermo),    intent(out) :: mattbeta
    !
    ! local variables
    !
    TYPE (matterBarT0All_den)     :: denbar
    TYPE (matterLepT0_den)        :: denlep
    TYPE (matterBarT0All_thermo)  :: mattmf, mattpair
    !
    real (kind=pr)                :: d_nuc2, n_e, n_muon, n_nue, n_numuon
    real (kind=pr)                :: x_lep
    !
    integer              :: ibeta
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    !if (matterBetaT0_lverb) write(*,*)" - enter matterBetaT0_compute_beos"
    !
    ! Include or not muons
    !
    !
    select case (trim(adjustl(beta_muon)))
       !
    case ("no_muon")
       ! calculate beta equilibrium with n, p, e only
       call matterBetaT0_npe(beta_muon, beta_neutrino, n_nuc, d_nuc, coefbar, coeflep, denbeta, ibeta)
    case ("with_muon")
       ! calculate beta equilibrium with n, p, e, muon
       n_muon = denlep%n_muon
       call matterBetaT0_npemuon(beta_muon, beta_neutrino, n_nuc, d_nuc, n_muon, coefbar, coeflep, &
            & denbeta, ibeta)
    case default
       stop "beta_muon badly defined (different from no_muon or with_muon)"
       !
    end select
    d_nuc2    = denbeta%d_nuc
    n_e      = denbeta%n_e
    n_muon   = denbeta%n_muon
    n_nue    = denbeta%n_nue
    n_numuon = denbeta%n_numuon
    !
    call matterBarT0All_setup_matter(n_nuc, d_nuc2, .false., coefbar, denbar, mattmf, mattpair, mattall)
    !
    call matterLepT0_setup_matter(beta_muon, beta_neutrino, n_e, n_muon, n_nue, n_numuon, coeflep, &
         & denlep, mattlep)
    !
!    write(*,*)'matterBetaT0setupMatter:',n_nuc,n_e,mattlep%pre_e,mattlep%pre_muon, &
!         & mattlep%pre_nue, mattlep%pre_numuon, mattlep%pre_lep
    ! define denbeta
    !
    denbeta%n_sat = denbar%n_sat
    denbeta%n_nuc = denbar%n_nuc
    denbeta%d_nuc = denbar%d_nuc
    denbeta%kf_nuc = denbar%kf_nuc
    denbeta%n_n   = denbar%n_n
    denbeta%n_p   = denbar%n_p
    denbeta%n_q   = denbar%n_q
    denbeta%n_u   = denbar%n_u
    denbeta%n_d   = denbar%n_d
    denbeta%n_b   = denbar%n_b
    denbeta%d_b   = denbar%d_b
    denbeta%x_n   = denbar%x_n
    denbeta%x_p   = denbar%x_p
    denbeta%kf_n   = denbar%kf_n
    denbeta%kf_p   = denbar%kf_p
    denbeta%kf_u   = denbar%kf_u
    denbeta%kf_d   = denbar%kf_d
    denbeta%EF_n   = denbar%EF_n
    denbeta%EF_p   = denbar%EF_p
    denbeta%gF_n   = denbar%gF_n
    denbeta%gF_p   = denbar%gF_p
    !
    denbeta%n_lep     = denlep%n_lep
    denbeta%n_e       = denlep%n_e
    denbeta%kf_e      = denlep%kf_e
    denbeta%n_muon    = denlep%n_muon
    denbeta%kf_muon   = denlep%kf_muon
    denbeta%n_nue     = denlep%n_nue
    denbeta%kf_nue    = denlep%kf_nue
    denbeta%n_numuon  = denlep%n_numuon
    denbeta%kf_numuon = denlep%kf_numuon
    denbeta%n_le      = denlep%n_le
    denbeta%n_lmuon   = denlep%n_lmuon
    denbeta%n_qCharge = denlep%n_q
    !
    denbeta%y_e       = denlep%n_e / denbar%n_b
    denbeta%y_le      = denlep%n_le / denbar%n_b
    denbeta%y_muon    = denlep%n_muon / denbar%n_b
    denbeta%y_lmuon   = denlep%n_lmuon / denbar%n_b
    denbeta%y_lep     = denlep%n_lep / denbar%n_b
    denbeta%y_qCharge = denbeta%y_lep
	! 	
    ! define mattbeta
    !
    x_lep = denlep%n_lep / denbar%n_b
    mattbeta%e2a_nuc   = mattall%e2a_nuc + x_lep * mattlep%e2n_lep
    mattbeta%e2a_b     = mattall%e2a_b + x_lep * mattlep%e2n_lep
    mattbeta%e2a_q     = mattall%e2a_q + x_lep * mattlep%e2n_lep
    mattbeta%e2v_nuc   = mattall%e2v_nuc + mattlep%e2v_lep
    mattbeta%e2v_b     = mattall%e2v_b + mattlep%e2v_lep
    mattbeta%e2v_q     = mattall%e2v_q + mattlep%e2v_lep
    mattbeta%rho_nuc   = mattall%rho_nuc + mattlep%rho_lep
    mattbeta%rho_b     = mattall%rho_b + mattlep%rho_lep
    mattbeta%rho_q     = mattall%rho_q + mattlep%rho_lep
    mattbeta%esym_nuc  = mattall%esym_nuc
    mattbeta%esym_b    = mattall%esym_b
    mattbeta%esym_q    = mattall%esym_q
    mattbeta%esym2_nuc = mattall%esym2_nuc
    mattbeta%esym2_b   = mattall%esym2_b
    mattbeta%esym2_q   = mattall%esym2_q
    mattbeta%mu_n      = mattall%mu_n
    mattbeta%mu_p      = mattall%mu_p
    mattbeta%mu_np     = mattall%mu_np
    mattbeta%nu_n      = mattall%nu_n
    mattbeta%nu_p      = mattall%nu_p
    mattbeta%nu_np     = mattall%nu_np
    mattbeta%mu_e      = mattlep%mu_e
    mattbeta%mu_muon   = mattlep%mu_muon
    mattbeta%mu_nue    = mattlep%mu_nue
    mattbeta%mu_numuon = mattlep%mu_numuon
    mattbeta%umf_n     = mattall%umf_n
    mattbeta%umf_p     = mattall%umf_p
    mattbeta%ms_n      = mattall%ms_n
    mattbeta%ms_p      = mattall%ms_p
    mattbeta%pre_nuc   = mattall%pre_nuc + x_lep * mattlep%pre_lep
    mattbeta%pre_b     = mattall%pre_b + x_lep * mattlep%pre_lep
    mattbeta%pre_q     = mattall%pre_q + x_lep * mattlep%pre_lep
    mattbeta%k_nuc     = mattall%k_nuc + x_lep * mattlep%k_lep
    mattbeta%k_b       = mattall%k_b + x_lep * mattlep%k_lep
    mattbeta%k_q       = mattall%k_q + x_lep * mattlep%k_lep
    mattbeta%h_nuc     = mattall%h_nuc + x_lep * mattlep%h_lep
    mattbeta%h_b       = mattall%h_b + x_lep * mattlep%h_lep
    mattbeta%h_q       = mattall%h_q + x_lep * mattlep%h_lep
    mattbeta%cs2_nuc   = mattbeta%k_nuc / ( 9.0_pr * mattbeta%h_nuc )
    mattbeta%cs2_b     = mattbeta%k_b / ( 9.0_pr * mattbeta%h_b )
    mattbeta%cs2_q     = mattbeta%k_q / ( 9.0_pr * mattbeta%h_q )
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBetaT0_setup_matter
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  !
  ! Find the beta equilibrium with electrons and muons
  ! using dichotomy method
  ! o_xd has to be guessed initially
  ! Define an intervalle xd1 < xd2
  ! Define xdm = (xd1 + xd2)/2
  ! decide to take [xd1,xdm] or [xdm,xd2]
  !
  ! note: at T=0, we have mu_mu**2 = m_mu**2 + nu_mu**2 = mu_e**2
  ! then nu_mu**2 = mu_e**2 - m_mu**2
  ! and nu_mu = hbc * kf_mu
  ! and kf_mu**3 = 3pi2 rho_b x_mu
  ! then x_mu = (mu_e**2 - m_mu**2)**3/2 / (3pi2 rho_b)
  !
  ! The value of xd is obtained from the chemical potential equation
  ! The value of xmuon is obtained from mu_e=mu_muon
  !
  !
  subroutine matterBetaT0_npe(i_beta_muon, i_beta_neutrino, i_n_nuc, i_d_nuc, coefbar, coeflep, &
       & o_denbeta, ibeta)
    !
    ! The beta equilibrium at finite T is not implemented
    ! Fermi momentum of e at finite T shall be calculated
    !
    implicit none
    !
    ! input variables
	character(len=common_length_max), intent(in)  :: i_beta_muon
	character(len=common_length_max), intent(in)  :: i_beta_neutrino   
    real (kind=pr),             intent(in)   :: i_n_nuc, i_d_nuc
    TYPE (matterBarT0All_coef), intent(in)   :: coefbar
    TYPE (matterLepT0_coef),    intent(in)   :: coeflep
    ! output variables
    TYPE (matterBetaT0_den),    intent(out)  :: o_denbeta
    integer,                    intent(out)  :: ibeta
    ! local variables
    TYPE (matterBarT0All_den)      :: denbar
    TYPE (matterLepT0_den)         :: denlep
    TYPE (matterBarT0All_thermo)   :: mattmf
    TYPE (matterBarT0All_thermo)   :: mattpair
    TYPE (matterBarT0All_thermo)   :: mattall
    TYPE (matterLepT0_thermo)      :: mattlep
    !
    real (kind=pr)      :: n_e, n_muon, n_nue, n_numuon
    real (kind=pr)      :: d_nuc1, d_nuc2, d_nucm
    real (kind=pr)      :: f1, f2, fm
    real (kind=pr)      :: ddn, dnm
    !
    integer             :: i
    integer             :: imax = 100
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !write(*,*)"Enter beta with n,p,e",i_n_nuc,i_d_nuc
    !
    ! no muons, no neutrinos
    n_muon   = 0._pr
    n_nue    = 0._pr
    n_numuon = 0._pr
    !
    ibeta = 1
    !
    ! represent f(xd):
    !
    !    do id=1,10
    !       xd=-1+id*0.2
    !       call metaeos_T0_set_densities(i_den,xd,xmuon,i_coef,den)
    !       call metaeos_T0_leptons(i_coef,den,.true.,eosl)
    !       call metaeos_T0_baryons(i_coef,den,.true.,eosb)
    !       f1  = eosl%mu_e - ( CST_mnc2 - CST_mpc2 + eosb%mu_np)
    !       write(*,*)i_den,xd,eosl%mu_e,eosb%mu_np,f1
    !    enddo
    !    stop
    !    xd1 = max(i_xd-0.5_pr,-0.99999)
    d_nuc1 = -0.99999999
    !d_nuc1 = 0.2
    !
    call matterBarT0All_setup_matter(i_n_nuc, d_nuc1, .true., coefbar, denbar, mattmf, mattpair, &
          mattall)
    n_e = 0.5_pr * ( 1.0_pr - d_nuc1 ) * i_n_nuc
    call matterLepT0_setup_matter(i_beta_muon, i_beta_neutrino, n_e, n_muon, n_nue, n_numuon, &
         & coeflep, denLep, mattlep)
    !
    f1  = mattlep%mu_e - ( CST_mnc2 - CST_mpc2 + mattall%nu_np)
    !write(*,*)'1:',d_nuc1,f1,n_e
    !write(50,*)i_n_nuc,mattlep%mu_e,mattall%nu_np,f1
    !write(60,*)i_n_nuc,mattall%mut_np, mattall%mu_pot_np  
    !
    d_nuc2 = 0.99999999
    !
    call matterBarT0All_setup_matter(i_n_nuc, d_nuc2, .true., coefbar, denbar, mattmf, mattpair, &
         & mattall)
    n_e = 0.5_pr * ( 1.0_pr - d_nuc2 ) * i_n_nuc
    call matterLepT0_setup_matter(i_beta_muon, i_beta_neutrino, n_e, n_muon, n_nue, n_numuon, &
         & coeflep, denLep, mattlep)
    !
    f2  = mattlep%mu_e - ( CST_mnc2 - CST_mpc2 + mattall%nu_np)
    !write(*,*)'2:',d_nuc2,f2,n_e
    !
    !f1 = 1.0
    !f2 = 1.0
    !
    if (f1*f2.gt.0._pr) then
       o_denbeta%d_nuc    = 1._pr
       o_denbeta%n_muon   = 0._pr
       o_denbeta%n_e      = n_e
       o_denbeta%n_nue    = 0._pr
       o_denbeta%n_numuon = 0._pr
       ibeta = 0
    else
       !
       ddn = 1.0
       i = 1
       !
       ! Calculate xd by dichotomy:
       ! first define the boundaries xd1 and xd2
       ! (done above), then fix the mean value xdm
       ! Finally decide where is the zero in the
       ! smaller intervalle xd1-xdm or xdm-xd2
       !
       do while (dabs(f2).gt.1.d-8)
          !
          ! Calculate xmuon imposing mu_muon=mu_e
          ! for a fixed value of xd = xdm.
          ! This relation is solved self-consistently
          ! since we first assume a value for xmuon
          ! then calculate mu_e, and deduce n_muon
          ! from n_muon, we deduce the new value for xmuon
          !
          d_nucm = 0.5 * ( d_nuc1 + d_nuc2 )
          !
          call matterBarT0All_setup_matter(i_n_nuc, d_nucm, .true., coefbar, denbar, mattmf, &
               & mattpair, mattall)
          n_e = 0.5_pr * ( 1.0_pr - d_nucm ) * i_n_nuc
          call matterLepT0_setup_matter(i_beta_muon, i_beta_neutrino, n_e, n_muon, n_nue, &
               & n_numuon, coeflep, denLep, mattlep)
          !
          fm  = mattlep%mu_e - ( CST_mnc2 - CST_mpc2 + mattall%nu_np)
          !write(*,*)'m:',d_nucm,fm,n_e
          !
          if ( f1 * fm .le. 0.0) then
             d_nuc2 = d_nucm
             f2 = fm
          else if ( f2 * fm .le. 0.0) then
             d_nuc1 = d_nucm
             f1 = fm
          else
             write(*,*)"!! issues min: no zero in the two segments"
             write(*,*)"!! issues min: den ",i_n_nuc
             write(*,*)"!! issues min: f1,fm,f2 ",f1,fm,f2
             write(*,*)"!! issues min: dn1,dnm,dn2 ",d_nuc1,d_nucm,d_nuc2
             stop "!! issues with min"
          endif
          !
          ddn = ( d_nuc2 - d_nuc1 )**2
          !ddn = ( d_nuc2 - d_nuc1 )**2 + ( mattlep%mu_e - matlep%mu_muon )**2
          i = i + 1
          !       write(*,*)xdm, dxd, f2
          if (i.gt.imax) then
             write(*,*)"!! issues ",i,ddn,f2,dnm,fm,mattall%nu_np,mattlep%mu_e
             stop "!! issues with the number of iterations (dn)"
          endif
          
       enddo
       !
       o_denbeta%d_nuc    = d_nucm
       o_denbeta%n_e      = n_e
       o_denbeta%n_muon   = 0._pr
       o_denbeta%n_nue    = 0._pr
       o_denbeta%n_numuon = 0._pr
       !
       !
    endif
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBetaT0_npe
  !
  !
  subroutine matterBetaT0_npemuon(i_beta_muon, i_beta_neutrino, i_n_nuc, i_d_nuc, i_n_muon, &
        & coefbar, coeflep, o_denbeta, ibeta)
    !
    ! The beta equilibrium at finite T is not implemented
    ! Fermi momentum of e at finite T shall be calculated
    !
    implicit none
    !
    ! input variables
    character(len=common_length_max), intent(in)  :: i_beta_muon
    character(len=common_length_max), intent(in)  :: i_beta_neutrino    
    real (kind=pr),             intent(in)   :: i_n_nuc, i_d_nuc, i_n_muon
    TYPE (matterBarT0All_coef), intent(in)   :: coefbar
    TYPE (matterLepT0_coef),    intent(in)   :: coeflep
    ! output variables
    TYPE (matterbetaT0_den),    intent(out)  :: o_denbeta
    integer,                    intent(out)  :: ibeta
    ! local variables
    TYPE (matterBarT0All_den)      :: denbar
    TYPE (matterLepT0_den)         :: denlep
    TYPE (matterBarT0All_thermo)   :: mattmf
    TYPE (matterBarT0All_thermo)   :: mattpair
    TYPE (matterBarT0All_thermo)   :: mattall
    TYPE (matterLepT0_thermo)      :: mattlep
    !
    real (kind=pr)      :: n_e, n_muon, n_nue, n_numuon
    real (kind=pr)      :: n_muon0, n_muon1, n_muon2
    real (kind=pr)      :: mu_muon, x_muon, x_muon0, x_muon1, x_muon2
    real (kind=pr)      :: d_nuc1, d_nuc2, d_nucm
    real (kind=pr)      :: f1, f2, fm
    real (kind=pr)      :: ddn, dn_muon
    !
    integer             :: i
    integer             :: imax = 100
    !
    real (kind=pr)      :: i_xt = 0._pr
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !write(*,*)"Enter beta with n,p,e,muon:",i_n_nuc,i_d_nuc,i_n_muon
    !
    ! no neutrinos
    n_nue    = 0._pr
    n_numuon = 0._pr
    ibeta = 1
    !
    ! Solution with xd1 min
    !
    d_nuc1 = max(i_d_nuc-0.5_pr,-0.99999)
    dn_muon = 1._pr
    n_muon0 = 1._pr
    n_muon = i_n_muon / i_n_nuc
    x_muon = i_n_muon / i_n_nuc
    ! Search xmuon for xd1 fixed imposing mu_muon=mu_e
    do while (dabs(dn_muon).gt.1.d-12)

       call matterBarT0All_setup_matter(i_n_nuc, d_nuc1, .true., coefbar, denbar, mattmf, &
            & mattpair, mattall)
       n_e = 0.5_pr * ( 1.0_pr - d_nuc1 ) * i_n_nuc - n_muon
       call matterLepT0_setup_matter(i_beta_muon, i_beta_neutrino, n_e, n_muon, n_nue, &
            & n_numuon, coeflep, denLep, mattlep)

       !call eosT0Bar_compute_eos_bar(i_den,dn1,.true.,i_eosT0Bar,denBar,eosb)
       !call eosT0_set_den(denBar,x_muon,o_den)
       !call eosT0_compute_eos_leptons(o_den,.true.,eosl)
       ! condition at T=0
       if (i_xt.eq.0.0.and.mattlep%mu_e.gt.CST_mmuonc2) then 
          x_muon = ( ( mattlep%mu_e**2 - CST_mmuonc2**2 ) / CST_hbc**2 )**1.5 / &
               & ( 3._pr * CST_pi2 * denbar%n_nuc ) 
          n_muon = x_muon * denbar%n_nuc
          ! condition at T!=0
       else if (i_xt.ne.0.0.and.mattlep%mu_e.gt.(CST_mmuonc2-5*i_xt)) then
          n_muon = x_muon * denbar%n_nuc
          mu_muon = 0.5*(mattlep%mu_e + mattlep%mu_muon)
          !n_muon = fgas_R_rho(i_xt,n_muon,mu_muon,CST_mmuonc2)
          x_muon = n_muon / denbar%n_nuc
       else
          x_muon = 0._pr
       endif
!       write(*,*)"sol1:",i_den,den%n_nuc,xmuon,eosl%mu_e,CST_mmuonc2
!       call metaeos_T0_set_densities(i_den,xd1,xmuon,i_coef,den)
!       call metaeos_T0_leptons(i_coef,den,.true.,eosl)
       dn_muon = n_muon - n_muon0
       n_muon0 = n_muon
    enddo
    !x_muon1 = x_muon
    n_muon1 = n_muon
    call matterBarT0All_setup_matter(i_n_nuc, d_nuc1, .true., coefbar, denbar, mattmf, &
         & mattpair, mattall)
    n_e = 0.5_pr * ( 1.0_pr - d_nuc1 ) * i_n_nuc - n_muon
    call matterLepT0_setup_matter(i_beta_muon, i_beta_neutrino, n_e, n_muon, n_nue, &
         & n_numuon, coeflep, denLep, mattlep)
    !call eosT0Bar_compute_eos_bar(i_den,dn1,.true.,i_eosT0Bar,denBar,eosb)
    f1  = mattlep%mu_e - ( CST_mnc2 - CST_mpc2 + mattall%nu_np)
    !write(*,*)'1:',d_nuc1,f1,n_e
    !
    ! Solution with xd2 max
    !
    d_nuc2 = min(i_d_nuc+0.5_pr,0.99999)
    dn_muon = 1._pr
    n_muon0 = 1._pr
    n_muon = i_n_muon
    ! Search xmuon for xd2 fixed imposing mu_muon=mu_e
    do while (dabs(dn_muon).gt.1.d-12)
       !
       call matterBarT0All_setup_matter(i_n_nuc, d_nuc2, .true., coefbar, denbar, mattmf, &
            & mattpair, mattall)
       n_e = 0.5_pr * ( 1.0_pr - d_nuc2 ) * i_n_nuc - n_muon
       call matterLepT0_setup_matter(i_beta_muon, i_beta_neutrino, n_e, n_muon, n_nue, &
            & n_numuon, coeflep, denLep, mattlep)
       !
       ! condition at T=0
       if (i_xt.eq.0.0.and.mattlep%mu_e.gt.CST_mmuonc2) then 
          x_muon = ( ( mattlep%mu_e**2 - CST_mmuonc2**2 ) / CST_hbc**2 )**1.5 / &
               & ( 3._pr * CST_pi2 * denbar%n_nuc ) 
          n_muon = x_muon * denbar%n_nuc
          ! condition at T!=0
       else if (i_xt.ne.0.0.and.mattlep%mu_e.gt.(CST_mmuonc2-5*i_xt)) then
          n_muon = x_muon * i_n_nuc
          mu_muon = 0.5 * ( mattlep%mu_e + mattlep%mu_muon )
          !n_muon = fgas_R_rho(i_xt,n_muon,mu_muon,CST_mmuonc2)
          x_muon = n_muon / i_n_nuc
       else
          x_muon = 0._pr
       endif
       dn_muon = n_muon - n_muon0
       n_muon0 = n_muon
    enddo
    !x_muon2 = x_muon
    n_muon2 = n_muon
    call matterBarT0All_setup_matter(i_n_nuc, d_nuc2, .true., coefbar, denbar, mattmf, &
         & mattpair, mattall)
    n_e = 0.5_pr * ( 1.0_pr - d_nuc2 ) * i_n_nuc - n_muon
    call matterLepT0_setup_matter(i_beta_muon, i_beta_neutrino, n_e, n_muon, n_nue, &
         & n_numuon, coeflep, denLep, mattlep)
    !call metaeos_T0_baryons(i_coef,den,.false.,i_withq,eosb,eosq)
    f2  = mattlep%mu_e - ( CST_mnc2 - CST_mpc2 + mattall%nu_np)
    !write(*,*)'2:',d_nuc2,f2,n_e
    !
    if (f1*f2.gt.0._pr) then
       o_denbeta%d_nuc    = 1._pr
       o_denbeta%n_muon   = 0._pr
       o_denbeta%n_e      = n_e
       o_denbeta%n_nue    = 0._pr
       o_denbeta%n_numuon = 0._pr
       ibeta = 0
    else
       !
       ! Calculate xd by dichotomy:
       ! first define the boundaries xd1 and xd2
       ! (done before), then fix the mean value xdm
       ! Finally decide where is the zero in the
       ! smaller intervalle [xd1,xdm] or [xdm,xd2]
       !
       ddn = 1.0
       i = 1
       !x_muon = i_n_muon / i_n_nuc
       !
       do while (dabs(f2).gt.1.d-8)
!       do while (dabs(f2).gt.1.d-8.and.dxd.gt.0.1)
          !
          ! Calculate xmuon imposing mu_muon=mu_e
          ! for a fixed value of xd = xdm.
          ! This relation is solved self-consistently
          ! since we first assume a value for xmuon
          ! then calculate mu_e, and deduce n_muon
          ! from n_muon, we deduce the new value for xmuon
          !
          d_nucm = 0.5 * ( d_nuc1 + d_nuc2 )
          dn_muon = 1.0
          n_muon0 = n_muon
          do while (dabs(dn_muon).gt.1.d-12)
             !
             call matterBarT0All_setup_matter(i_n_nuc, d_nucm, .true., coefbar, denbar, &
                  & mattmf, mattpair, mattall)
             n_e = 0.5_pr * ( 1.0_pr - d_nucm ) * i_n_nuc - n_muon
             call matterLepT0_setup_matter(i_beta_muon, i_beta_neutrino, n_e, n_muon, &
                  & n_nue, n_numuon, coeflep, denLep, mattlep)
             !
             !call eosT0Bar_compute_eos_bar(i_den,dnm,.true.,i_eosT0Bar,denBar,eosb)
             !call eosT0_set_den(denBar,x_muon,o_den)
             !call eosT0_compute_eos_leptons(o_den,.true.,eosl)
             ! condition at T=0
             if (i_xt.eq.0.0.and.mattlep%mu_e.gt.CST_mmuonc2) then
!                write(*,*)"T=0",xmuon
                x_muon = ( ( mattlep%mu_e**2 - CST_mmuonc2**2 ) / CST_hbc**2 )**1.5 / &
                     & ( 3._pr * CST_pi2 * denbar%n_nuc ) 
                n_muon = x_muon * i_n_nuc
                ! condition at T!=0
             else if (i_xt.ne.0.0.and.mattlep%mu_e.gt.(CST_mmuonc2-5*i_xt)) then
                n_muon = x_muon * i_n_nuc
                mu_muon = 0.5 * ( mattlep%mu_e + mattlep%mu_muon )
                !n_muon = fgas_R_rho(i_xt,n_muon,mu_muon,CST_mmuonc2)
                x_muon = n_muon / i_n_nuc
             else
                n_muon = 0._pr
             endif
!             call metaeos_T0_set_densities(i_den,xdm,xmuon,i_coef,i_withq,den)
             !          call eos_T0_set_densities(i_den,xdm,xmuon,i_coef,den)
             !          call eos_T0_leptons(i_coef,den,.true.,eosl)
             dn_muon = n_muon - n_muon0
             n_muon0 = n_muon
          enddo
          call matterBarT0All_setup_matter(i_n_nuc, d_nucm, .true., coefbar, denbar, &
               & mattmf, mattpair, mattall)
          !call eosT0Bar_compute_eos_bar(i_den,dnm,.true.,i_eosT0Bar,denBar,eosb)
          fm  = mattlep%mu_e - ( CST_mnc2 - CST_mpc2 + mattall%nu_np)
          !write(*,*)'m:',d_nucm,fm,n_e,mattlep%mu_e,mattlep%mu_muon,CST_mmuonc2
    
          !if (i_coef%iquark.eq.0) fm  = eosl%mu_e - ( CST_mnc2 - CST_mpc2 + eosb%mu_np)
          !if (i_coef%iquark.ge.1) fm  = eosl%mu_e - ( CST_mnc2 - CST_mpc2 + eosq%munp)
!          write(*,*)"    ",den%n_nuc,i,fm,xdm,eosb%mu_np,eosq%munp,eosl%mu_e,eosl%mu_muon
          
          if ( f1 * fm .le. 0.0) then
             d_nuc2 = d_nucm
             f2 = fm
          else if ( f2 * fm .le. 0.0) then
             d_nuc1 = d_nucm
             f1 = fm
          else
             write(*,*)"!! issues min: ",denbar%n_nuc
             write(*,*)"!! issues min: ",f1,fm,f2
             write(*,*)"!! issues min: ",d_nuc1,d_nucm,d_nuc2,ddn
             stop "!! issues with min"
          endif

          ddn = ( d_nuc2 - d_nuc1 )**2 + ( mattlep%mu_e - mattlep%mu_muon )**2
          i = i + 1
          if (i.gt.imax) then
             write(*,*)"!! issues ",i,ddn,f1,fm,f2
             stop "!! issues with the number of iterations (dn)"
          endif
      
       enddo
       !
       o_denbeta%d_nuc    = d_nucm
       o_denbeta%n_e      = n_e
       o_denbeta%n_muon   = n_muon
       o_denbeta%n_nue    = 0._pr
       o_denbeta%n_numuon = 0._pr
       !
    endif

    ! check: nu_e = nu_muon when muon are present
   ! if ( mattlep%nu_e.gt.CST_mmuonc2.and.dabs(mattlep%nu_e-mattlep%nu_muon).gt.1.0) then
    if ( mattlep%mu_e.gt.CST_mmuonc2.and.dabs(mattlep%mu_e-mattlep%mu_muon).gt.1.0) then
       write(*,*)"!! issues nu: ",i,mattlep%mu_e,mattlep%mu_muon,i_n_nuc,ddn
       stop "!! issues with mu_e and mu_muon"
    endif
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBetaT0_npemuon
  !
  !
end module matterBetaT0Core
