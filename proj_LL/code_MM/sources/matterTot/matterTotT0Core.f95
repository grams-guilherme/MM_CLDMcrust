
! =============================================================
!
!                        MODULE MatterTotT0Core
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
! Date: 01-12-2021
! Latest revision - 01-12-2021
! -------------------------------------------------------------

module matterTotT0Core

  use acc; use cst; use commType;
  use matterTotT0Type;
  use matterBarT0AllCore; use matterBarT0AllType;
  use matterLepT0Core; use matterLepT0Type;
  use matterLepT0Coef;
  use matterLepT0Den;

  implicit none

  public &
       matterTotT0_setup_matter

  private &
       matterTotT0_beta_npe, &
       matterTotT0_beta_npemuon
  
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
  subroutine matterTotT0_setup_matter(n_nuc, d_nuc, y_e, y_muon, &
       & fmuon, fneutrino, fbnuc, fblep, coefbar, coeflep, dentot, &
       & mattall, mattlep, matttot)
    !
    implicit none
    !
    ! input variables
    !
    real (kind=pr),                           intent(in)  :: n_nuc, d_nuc
    real (kind=pr),                           intent(in)  :: y_e, y_muon
    TYPE (matterBarT0All_coef),               intent(in)  :: coefbar
    TYPE (matterLepT0_coef),                  intent(in)  :: coeflep
    character(len=common_length_1), intent(in)  :: fmuon
    character(len=common_length_1), intent(in)  :: fneutrino
    character(len=common_length_1), intent(in)  :: fbnuc
    character(len=common_length_1), intent(in)  :: fblep
    !
    ! output variables
    !
    TYPE (matterTotT0_den),        intent(out) :: dentot
    TYPE (matterBarT0All_thermo),  intent(out) :: mattall
    TYPE (matterLepT0_thermo),     intent(out) :: mattlep
    TYPE (matterTotT0_thermo),     intent(out) :: matttot
    !
    ! local variables
    !
    TYPE (matterBarT0All_den)     :: denbar
    TYPE (matterLepT0_den)        :: denlep
    TYPE (matterBarT0All_thermo)  :: mattmf, mattpair
    !
    real (kind=pr)                :: d_nuc2, n_e, n_muon, n_nue, n_numuon
    real (kind=pr)                :: n_e_thresh
    real (kind=pr)                :: y_lep
    !
    integer                       :: ibeta
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    !if (lverb) write(*,*)" - enter matterTotT0_compute_beos"
    !
    ! ------------------------------------
    ! Fix first particle number
    ! ------------------------------------
    !
    n_nue    = 0._pr
    n_numuon = 0._pr
    !
    ! fix beta equilibrium or fix particle fractions
    !
    if (fbnuc.eq."y".and.fblep.eq."y") then
       !
       ! beta equilibrium for nucleons and leptons
       !
       select case (trim(adjustl(fmuon)))
       !
       case ("n")
          ! calculate beta equilibrium with n, p, e only
          call matterTotT0_beta_npe(fmuon, fneutrino, n_nuc, d_nuc, coefbar, coeflep, dentot, ibeta)
       case ("y")
          ! calculate beta equilibrium with n, p, e, muon
          n_muon = y_muon * n_nuc
          call matterTotT0_beta_npemuon(fmuon, fneutrino, n_nuc, d_nuc, n_muon, coefbar, &
               & coeflep, dentot, ibeta)
       case default
          write(*,*)"fmuon badly defined (different from 'y' or 'n')",fmuon
          stop
          !
       end select
       !
       d_nuc2   = dentot%d_nuc
       n_e      = dentot%n_e
       n_muon   = dentot%n_muon
       n_nue    = dentot%n_nue
       n_numuon = dentot%n_numuon
       !
    elseif (fbnuc.eq."n".and.fblep.eq."y") then
       !
       ! the electron number is fixed from inputs.
       ! the muon fraction is determined from lepton beta equilibrium.
       ! But muons are present or are neglected.
       !
       call matterBarT0All_setup_matter(n_nuc, d_nuc, .true., coefbar, denbar, mattmf, &
                  & mattpair, mattall)  ! Only required to setup baryon matter in qyc
       select case (trim(adjustl(fmuon)))
       !
       case ("n")
          ! case without muons
          n_e    = y_e * denbar%n_b
          n_muon = 0._pr
          d_nuc2  = 1.0_pr - 2.0_pr * y_e ! Charge neutrality condition; this works also for the qyc model
          !write(*,*)n_nuc, n_e, y_e, d_nuc
       case ("y")
          ! case with muons
          n_e    = y_e * denbar%n_b
          !
          ! Threshold electron density required for the appearance of muons at beta equilibrium
          n_e_thresh = ( CST_mmuonc2**2/CST_hbc**2 - CST_mec2**2/CST_hbc**2)**CST_p32 / &
                     & ( 3._pr * CST_pi2 )
          !
          if (n_e.lt.n_e_thresh) then
                  n_muon = 0._pr
          else
                  n_muon = ( ((3._pr*CST_pi2*n_e)**CST_p23 - CST_mmuonc2**2/CST_hbc**2 + CST_mec2**2/CST_hbc**2))**CST_p32 / &
                        & ( 3._pr * CST_pi2 ) 
          endif
          d_nuc2  = 1.0_pr - 2.0_pr * ( y_e +  n_muon / denbar%n_b )
       case default
          stop "f_muon badly defined (different from y or n)"
          !
       end select
       !
    elseif (fbnuc.eq."n".and.fblep.eq."n") then
       !
       ! the electron number is fixed from inputs.
       ! the muon fraction is also fixed from inputs
       !
       call matterBarT0All_setup_matter(n_nuc, d_nuc, .true., coefbar, denbar, mattmf, &
                  & mattpair, mattall)
       select case (trim(adjustl(fmuon)))
       !
       case ("n")
          ! case without muons
          n_e    = y_e * denbar%n_b
          n_muon = 0._pr
          d_nuc2  = 1.0_pr - 2.0_pr * y_e ! Neutrality condition
       case ("y")
          ! case with muons
          n_e    = y_e * denbar%n_b
          n_muon = y_muon * denbar%n_b
          d_nuc2  = 1.0_pr - 2.0_pr * ( y_e +  y_muon )
       case default
          stop "f_muon badly defined (different from y or n)"
          !
       end select
    endif
    !
    !
    ! ------------------------------------
    ! Determine the EOS for the particule
    ! number previously fixed
    ! ------------------------------------
    !
    call matterBarT0All_setup_matter(n_nuc, d_nuc2, .false., coefbar, denbar, mattmf, &
         & mattpair, mattall)
    !
    call matterLepT0_setup_matter(fmuon, fneutrino, n_e, n_muon, n_nue, n_numuon, &
         & coeflep, denlep, mattlep)
    !
    !write(*,*)'matterTotT0_setup_matter:', n_nuc,matttot%cs2_b, matttot%k_b, matttot%h_b 
!    write(*,*)'matterBetaT0setupMatter:',n_nuc,n_e,mattlep%pre_e,mattlep%pre_muon, &
!         & mattlep%pre_nue, mattlep%pre_numuon, mattlep%pre_lep
    ! define denbeta
    !
    ! ------------------------------------
    ! Store all results
    ! ------------------------------------
    !
    dentot%n_sat = denbar%n_sat
    dentot%n_nuc = denbar%n_nuc
    dentot%d_nuc = denbar%d_nuc
    dentot%kf_nuc = denbar%kf_nuc
    dentot%n_n   = denbar%n_n
    dentot%n_p   = denbar%n_p
    dentot%n_q   = denbar%n_q
    dentot%n_u   = denbar%n_u
    dentot%n_d   = denbar%n_d
    dentot%n_b   = denbar%n_b
    dentot%d_b   = denbar%d_b
    dentot%x_n   = denbar%x_n
    dentot%x_p   = denbar%x_p
    dentot%kf_n   = denbar%kf_n
    dentot%kf_p   = denbar%kf_p
    dentot%kf_u   = denbar%kf_u
    dentot%kf_d   = denbar%kf_d
    dentot%EF_n   = denbar%EF_n
    dentot%EF_p   = denbar%EF_p
    dentot%gF_n   = denbar%gF_n
    dentot%gF_p   = denbar%gF_p
    !
    dentot%n_lep     = denlep%n_lep
    dentot%n_e       = denlep%n_e
    dentot%kf_e      = denlep%kf_e
    dentot%n_muon    = denlep%n_muon
    dentot%kf_muon   = denlep%kf_muon
    dentot%n_nue     = denlep%n_nue
    dentot%kf_nue    = denlep%kf_nue
    dentot%n_numuon  = denlep%n_numuon
    dentot%kf_numuon = denlep%kf_numuon
    dentot%n_le      = denlep%n_le
    dentot%n_lmuon   = denlep%n_lmuon
    dentot%n_qCharge = denlep%n_q
    !
    dentot%y_e       = denlep%n_e / denbar%n_b
    dentot%y_le      = denlep%n_le / denbar%n_b
    dentot%y_muon    = denlep%n_muon / denbar%n_b
    dentot%y_lmuon   = denlep%n_lmuon / denbar%n_b
    dentot%y_lep     = denlep%n_lep / denbar%n_b
    dentot%y_qCharge = dentot%y_lep
    ! 	
    ! define mattbeta
    !
    y_lep = denlep%n_lep / denbar%n_b
    matttot%e2a_nuc   = mattall%e2a_nuc + y_lep * mattlep%e2n_lep
    matttot%e2a_b     = mattall%e2a_b + y_lep * mattlep%e2n_lep
    matttot%e2a_q     = mattall%e2a_q + y_lep * mattlep%e2n_lep
    matttot%e2v_nuc   = mattall%e2v_nuc + mattlep%e2v_lep
    matttot%e2v_b     = mattall%e2v_b + mattlep%e2v_lep
    matttot%e2v_q     = mattall%e2v_q + mattlep%e2v_lep
    matttot%rho_nuc   = mattall%rho_nuc + mattlep%rho_lep
    matttot%rho_b     = mattall%rho_b + mattlep%rho_lep
    matttot%rho_q     = mattall%rho_q + mattlep%rho_lep
    matttot%esym_nuc  = mattall%esym_nuc
    matttot%esym_b    = mattall%esym_b
    matttot%esym_q    = mattall%esym_q
    matttot%esym2_nuc = mattall%esym2_nuc
    matttot%esym2_b   = mattall%esym2_b
    matttot%esym2_q   = mattall%esym2_q
    matttot%mu_n      = mattall%mu_n
    matttot%mu_p      = mattall%mu_p
    matttot%mu_np     = mattall%mu_np
    matttot%nu_n      = mattall%nu_n
    matttot%nu_p      = mattall%nu_p
    matttot%nu_np     = mattall%nu_np
    matttot%mu_e      = mattlep%mu_e
    matttot%gap_n      = mattpair%gap_n
    matttot%gap_p      = mattpair%gap_p
    matttot%gap_lowd_n = mattpair%gap_lowd_n
    matttot%gap_lowd_p = mattpair%gap_lowd_p
    matttot%mu_muon   = mattlep%mu_muon
    matttot%mu_nue    = mattlep%mu_nue
    matttot%mu_numuon = mattlep%mu_numuon
    matttot%umf_n     = mattall%umf_n
    matttot%umf_p     = mattall%umf_p
    matttot%ms_n      = mattall%ms_n
    matttot%ms_p      = mattall%ms_p
    matttot%pre_nuc   = mattall%pre_nuc +  mattlep%pre_lep  
    matttot%pre_b     = mattall%pre_b   +  mattlep%pre_lep
    matttot%pre_q     = mattall%pre_q   +  mattlep%pre_lep
    matttot%k_nuc     = mattall%k_nuc   + y_lep * mattlep%k_lep ! Incompressibility at constant particle fractions
    matttot%k_b       = mattall%k_b     + y_lep * mattlep%k_lep
    matttot%k_q       = mattall%k_q     + y_lep * mattlep%k_lep
    matttot%h_nuc     = mattall%h_nuc   + y_lep * mattlep%h_lep 
    matttot%h_b       = mattall%h_b     + y_lep * mattlep%h_lep
    matttot%h_q       = mattall%h_q     + y_lep * mattlep%h_lep
    matttot%cs2_nuc   = matttot%k_nuc / ( 9.0_pr * matttot%h_nuc )  ! Sound speed at constant particle fractions
    matttot%cs2_b     = matttot%k_b / ( 9.0_pr * matttot%h_b )      ! Only baryon sound speed is significant
    matttot%cs2_q     = matttot%k_q / ( 9.0_pr * matttot%h_q )
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterTotT0_setup_matter
  !
  !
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
  ! Define an interval xd1 < xd2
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
  subroutine matterTotT0_beta_npe(i_fmuon, i_fneutrino, i_n_nuc, i_d_nuc, coefbar, coeflep, &
       & o_dentot, ibeta)
    !
    ! The beta equilibrium at finite T is not implemented
    ! Fermi momentum of e at finite T shall be calculated
    !
    implicit none
    !
    ! input variables
    character(len=common_length_1), intent(in)  :: i_fmuon
    character(len=common_length_1), intent(in)  :: i_fneutrino   
    real (kind=pr),             intent(in)   :: i_n_nuc, i_d_nuc
    TYPE (matterBarT0All_coef), intent(in)   :: coefbar
    TYPE (matterLepT0_coef),    intent(in)   :: coeflep
    ! output variables
    TYPE (matterTotT0_den),    intent(out)  :: o_dentot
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
    d_nuc1 = max(i_d_nuc-0.5_pr,-0.9999999)
    !d_nuc1 = -0.99999999
    !
    call matterBarT0All_setup_matter(i_n_nuc, d_nuc1, .true., coefbar, denbar, mattmf, mattpair, &
          mattall)
    !n_e = 0.5_pr * ( 1.0_pr - d_nuc1 ) * i_n_nuc ! Proton number
    n_e = denbar%n_charge
    call matterLepT0_setup_matter(i_fmuon, i_fneutrino, n_e, n_muon, n_nue, n_numuon, &
         & coeflep, denLep, mattlep)
    !
    if (coefbar%mfModel.eq."qyc") then
        f1  = mattlep%mu_e -  mattall%mu_np ! Neutron and proton have the same mass in the qyc model
    else
        f1  = mattlep%mu_e - ( CST_mnc2 - CST_mpc2 + mattall%nu_np)
    endif
    !write(*,*)'1:',d_nuc1,f1,n_e
    !write(50,*)i_n_nuc,mattlep%mu_e,mattall%nu_np,f1
    !write(60,*)i_n_nuc,mattall%mut_np, mattall%mu_pot_np  
    !
    d_nuc2 = 0.99999999
    !
    call matterBarT0All_setup_matter(i_n_nuc, d_nuc2, .true., coefbar, denbar, mattmf, mattpair, &
         & mattall)
    !n_e = 0.5_pr * ( 1.0_pr - d_nuc1 ) * i_n_nuc ! Proton number
    n_e = denbar%n_charge
    call matterLepT0_setup_matter(i_fmuon, i_fneutrino, n_e, n_muon, n_nue, n_numuon, &
         & coeflep, denLep, mattlep)
    if (coefbar%mfModel.eq."qyc") then
        f2  = mattlep%mu_e -  mattall%mu_np ! Neutron and proton have the same mass in the qyc model
    else
        f2  = mattlep%mu_e - ( CST_mnc2 - CST_mpc2 + mattall%nu_np)
    endif
    !
    !write(*,*)'2:',d_nuc2,f2,n_e
    !
    !f1 = 1.0
    !f2 = 1.0
    !
    if (f1*f2.gt.0._pr) then
       o_dentot%d_nuc    = 1._pr
       o_dentot%n_muon   = 0._pr
       o_dentot%n_e      = n_e
       o_dentot%n_nue    = 0._pr
       o_dentot%n_numuon = 0._pr
       ibeta = 0    ! Error Management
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
          !n_e = 0.5_pr * ( 1.0_pr - d_nuc1 ) * i_n_nuc ! Proton number
          n_e = denbar%n_charge
          call matterLepT0_setup_matter(i_fmuon, i_fneutrino, n_e, n_muon, n_nue, &
               & n_numuon, coeflep, denLep, mattlep)
          !
          if (coefbar%mfModel.eq."qyc") then
                fm  = mattlep%mu_e -  mattall%mu_np ! Neutron and proton have the same mass in the qyc model
          else
                fm  = mattlep%mu_e - ( CST_mnc2 - CST_mpc2 + mattall%nu_np)
          endif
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
             if (dabs(fm).lt.1d-6.and.d_nucm.gt.0.99999) then
                     exit                                  ! This is a known error; due to working precision the desired accuracy
                                                           ! sometimes cannot be reached
             endif
             write(*,*)"!! issues ",i,d_nuc1,d_nuc2,d_nucm,f1,fm,f2,n_e,n_muon
             stop "!! Dichotomy to find the beta equilibrated composition took too many iterations"
          endif
          
       enddo
       !
       !call matterBarT0All_setup_matter(i_n_nuc, d_nucm, .true., coefbar, denbar, mattmf, &
       !        & mattpair, mattall)
       o_dentot%d_nuc    = d_nucm
       o_dentot%n_e      = n_e
       o_dentot%n_muon   = 0._pr
       o_dentot%n_nue    = 0._pr
       o_dentot%n_numuon = 0._pr
       !
       !
    endif
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterTotT0_beta_npe
  !
  !
  subroutine matterTotT0_beta_npemuon(i_fmuon, i_fneutrino, i_n_nuc, i_d_nuc, i_n_muon, &
        & coefbar, coeflep, o_dentot, ibeta)
    !
    ! The beta equilibrium at finite T is not implemented
    ! Fermi momentum of e at finite T shall be calculated
    !
    implicit none
    !
    ! input variables
    character(len=common_length_1), intent(in)  :: i_fmuon
    character(len=common_length_1), intent(in)  :: i_fneutrino    
    real (kind=pr),             intent(in)   :: i_n_nuc, i_d_nuc, i_n_muon
    TYPE (matterBarT0All_coef), intent(in)   :: coefbar
    TYPE (matterLepT0_coef),    intent(in)   :: coeflep
    ! output variables
    TYPE (matterTotT0_den),    intent(out)  :: o_dentot
    integer,                    intent(out)  :: ibeta
    ! local variables
    TYPE (matterBarT0All_den)      :: denbar
    TYPE (matterLepT0_den)         :: denlep
    TYPE (matterBarT0All_thermo)   :: mattmf
    TYPE (matterBarT0All_thermo)   :: mattpair
    TYPE (matterBarT0All_thermo)   :: mattall
    TYPE (matterLepT0_thermo)      :: mattlep
    !
    real (kind=pr)      :: n_e, n_muon, n_nue, n_numuon, n_e_thresh
    real (kind=pr)      :: n_muon0
    real (kind=pr)      :: mu_muon, x_muon, x_muon0, x_muon1, x_muon2
    real (kind=pr)      :: d_nuc1, d_nuc2, d_nucm
    real (kind=pr)      :: f1, f2, fm
    real (kind=pr)      :: ddn, dn_muon
    !
    integer             :: i,j
    integer             :: imax = 100
    integer             :: jmax = 10000
    !
    real (kind=pr)      :: i_xt = 0._pr ! Temperature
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
    ! Threshold electron density required for the appearance of muons at beta equilibrium
    !
    n_e_thresh = ( CST_mmuonc2**2/CST_hbc**2 - CST_mec2**2/CST_hbc**2)**CST_p32 / &
               & ( 3._pr * CST_pi2 ) 
    !
    ! Solution with xd1 min
    !
    d_nuc1 = max(i_d_nuc-0.5_pr,-0.9999999)
    ! Compute densities and chemical potentials
    call matterBarT0All_setup_matter(i_n_nuc, d_nuc1, .true., coefbar, denbar, mattmf, &
            & mattpair, mattall)
    n_muon = 0._pr ! Initial guess for nmuon
    dn_muon = 1._pr
    n_muon0 = 1._pr !Stores the previous iteration of n_muon
    j = 1
    !
    ! Iterative algorithm to find nmuon and ne for d_nuc1 fixed imposing mu_muon=mu_e
    !
    do while (dabs(dn_muon).gt.1.d-12)
        !n_e = 0.5_pr * ( 1.0_pr - d_nuc1 ) * i_n_nuc - n_muon
        n_e = denbar%n_charge - n_muon
        if (n_e.lt.0._pr) then
             write(*,*)" Error,  negative electron density",n_e,d_nuc1,n_muon, denbar%n_charge
             stop 
        endif
        !
       !write(*,*) denbar%n_b,denbar%n_charge,n_e,n_muon,j
       !
       ! Condition at T=0
       if (i_xt.eq.0._pr.and.n_e.gt.n_e_thresh) then 
          n_muon = ( ((3._pr*CST_pi2*n_e)**CST_p23 - CST_mmuonc2**2/CST_hbc**2 + CST_mec2**2/CST_hbc**2))**CST_p32 / &
               & ( 3._pr * CST_pi2 ) 
       ! Condition at T!=0
       else if (i_xt.ne.0.0.and.(((3._pr*CST_pi2*n_e)**CST_p23)*CST_hbc + CST_mec2**2)**CST_p12.gt.(CST_mmuonc2-5*i_xt)) then
          n_muon = x_muon * denbar%n_nuc
          mu_muon = 0.5*(mattlep%mu_e + mattlep%mu_muon)
          !n_muon = fgas_R_rho(i_xt,n_muon,mu_muon,CST_mmuonc2)
       else
          n_muon = 0._pr
       endif
       dn_muon = n_muon - n_muon0
       n_muon0 = n_muon
       j = j+1
       if (j.gt.jmax) then
             write(*,*)"!! issues ",n_e, n_muon, denbar%n_charge
             stop "!! issues with the number of iterations in beta equilibrium code"
       endif
    enddo
    x_muon = n_muon/denbar%n_b
    n_e = denbar%n_charge-n_muon
    call matterLepT0_setup_matter(i_fmuon, i_fneutrino, n_e, n_muon, n_nue, &
         & n_numuon, coeflep, denLep, mattlep)
    if (coefbar%mfModel.eq."qyc") then
        f1  = mattlep%mu_e -  mattall%mu_np  ! Neglect the mass gap in the qyc model
    else
        f1  = mattlep%mu_e - ( CST_mnc2 - CST_mpc2 + mattall%nu_np)
    endif
    !write(*,*)'1: ',d_nuc1,f1,n_e,n_muon
    !
    ! Solution with xd2 max
    !
    d_nuc2 = min(i_d_nuc+0.5_pr,0.99999999)
    call matterBarT0All_setup_matter(i_n_nuc, d_nuc2, .true., coefbar, denbar, mattmf, &
            & mattpair, mattall)
    n_muon = 0._pr ! Initial guess
    dn_muon = 1._pr
    n_muon0 = 1._pr !Stores the previous iteration of n_muon
    j = 1 
    !
    ! Iterative algorithm to find nmuon and ne for d_nuc2 fixed imposing mu_muon=mu_e
    !
    do while (dabs(dn_muon).gt.1.d-12)
        !n_e = 0.5_pr * ( 1.0_pr - d_nuc1 ) * i_n_nuc - n_muon
        n_e = denbar%n_charge - n_muon
        if (n_e.lt.0._pr) then
             n_e = denbar%n_charge
             n_muon = 0._pr
             exit   
        endif
        !
        !write(*,*) denbar%n_b,denbar%n_charge,n_e,n_muon,j
       !
       ! Condition at T=0
       if (i_xt.eq.0._pr.and.n_e.gt.n_e_thresh) then 
          n_muon = ( ((3._pr*CST_pi2*n_e)**CST_p23 - CST_mmuonc2**2/CST_hbc**2 + CST_mec2**2/CST_hbc**2))**CST_p32 / &
               & ( 3._pr * CST_pi2 ) 
       ! Condition at T!=0
       else if (i_xt.ne.0.0.and.(((3._pr*CST_pi2*n_e)**CST_p23)*CST_hbc + CST_mec2**2)**CST_p12.gt.(CST_mmuonc2-5*i_xt)) then
          n_muon = x_muon * denbar%n_nuc
          mu_muon = 0.5*(mattlep%mu_e + mattlep%mu_muon)
          !n_muon = fgas_R_rho(i_xt,n_muon,mu_muon,CST_mmuonc2)
       else
          n_muon = 0._pr
       endif
       dn_muon = n_muon - n_muon0
       n_muon0 = n_muon
       j = j+1
       if (j.gt.jmax) then
             write(*,*)"!! issues ",n_e, n_muon, denbar%n_charge
             stop "!! issues with the number of iterations in beta equilibrium code"
       endif
    enddo
    x_muon = n_muon/denbar%n_b
    n_e = denbar%n_charge-n_muon
    call matterLepT0_setup_matter(i_fmuon, i_fneutrino, n_e, n_muon, n_nue, &
         & n_numuon, coeflep, denLep, mattlep)
    if (coefbar%mfModel.eq."qyc") then
        f2  = mattlep%mu_e -  mattall%mu_np  ! Neglect the mass gap in the qyc model
    else
        f2  = mattlep%mu_e - ( CST_mnc2 - CST_mpc2 + mattall%nu_np)
    endif
    !write(*,*)'2:',d_nuc2,f2,n_e
    !
    x_muon = i_n_muon / i_n_nuc
    n_muon = x_muon * denbar%n_b ! Start from previous iteration value

    if (f1*f2.gt.0._pr) then
       o_dentot%d_nuc    = 1._pr
       o_dentot%n_muon   = 0._pr
       o_dentot%n_e      = n_e
       o_dentot%n_nue    = 0._pr
       o_dentot%n_numuon = 0._pr
       ibeta = 0
    else
       !
       ! Calculate xd by dichotomy:
       ! first define the boundaries d_nuc1 and d_nuc2
       ! (done before), then fix the mean value d_nucm
       ! Finally decide where is the zero in the
       ! smaller intervall [d_nuc1,d_nucm] or [d_nucm,d_nuc2]
       !
       ddn = 1.0 ! Keep track of error estimate
       i = 1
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
          j = 1 
          call matterBarT0All_setup_matter(i_n_nuc, d_nucm, .true., coefbar, denbar, &
               & mattmf, mattpair, mattall)
          ! Search nmuon and ne for d_nucm fixed, imposing mu_muon=mu_e
          do while (dabs(dn_muon).gt.1.d-12)
              !n_e = 0.5_pr * ( 1.0_pr - d_nuc1 ) * i_n_nuc - n_muon
              n_e = denbar%n_charge - n_muon
              if (n_e.lt.0._pr) then
                   n_e = denbar%n_charge
                   n_muon = 0._pr
                   exit   
              endif
              !
             ! Condition at T=0
             if (i_xt.eq.0._pr.and.n_e.gt.n_e_thresh) then 
                n_muon = ( ((3._pr*CST_pi2*n_e)**CST_p23 - CST_mmuonc2**2/CST_hbc**2 + CST_mec2**2/CST_hbc**2))**CST_p32 / &
                     & ( 3._pr * CST_pi2 ) 
             ! Condition at T!=0
             else if (i_xt.ne.0.0.and.(((3._pr*CST_pi2*n_e)**CST_p23)*CST_hbc + CST_mec2**2)**CST_p12.gt.(CST_mmuonc2-5*i_xt)) then
                n_muon = x_muon * denbar%n_nuc
                mu_muon = 0.5*(mattlep%mu_e + mattlep%mu_muon)
                !n_muon = fgas_R_rho(i_xt,n_muon,mu_muon,CST_mmuonc2)
             else
                n_muon = 0._pr
             endif
             dn_muon = n_muon - n_muon0
             n_muon0 = n_muon
             j = j+1
             if (j.gt.jmax) then
                   write(*,*)"!! issues ",n_e, n_muon, denbar%n_charge
                   stop "!! issues with the number of iterations in beta equilibrium code"
             endif
          enddo
          x_muon = n_muon/denbar%n_b
          n_e = denbar%n_charge-n_muon
          call matterLepT0_setup_matter(i_fmuon, i_fneutrino, n_e, n_muon, n_nue, &
         & n_numuon, coeflep, denLep, mattlep)
          if (coefbar%mfModel.eq."qyc") then
                fm  = mattlep%mu_e -  mattall%mu_np  ! Neglect the mass gap in the qyc model
          else
                fm  = mattlep%mu_e - ( CST_mnc2 - CST_mpc2 + mattall%nu_np)
          endif
          !write(*,*)'m:',d_nucm,fm,n_e,mattlep%mu_e,mattlep%mu_muon,CST_mmuonc2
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
          ddn = ( d_nuc2 - d_nuc1 )**2 
          if (n_muon.gt.0._pr) then
                ddn = ddn + ( mattlep%mu_e - mattlep%mu_muon )**2
          endif
          i = i + 1
          if (i.gt.imax) then
             if (dabs(fm).lt.1d-6.and.d_nucm.gt.0.99999) then
                     exit                                  ! This is a known error; due to working precision the desired accuracy
                                                           ! sometimes cannot be reached
             endif
             write(*,*)"!! issues ",i,d_nuc1,d_nuc2,d_nucm,f1,fm,f2,n_e,n_muon
             stop "!! Dichotomy to find the beta equilibrated composition took too many iterations"
          endif
       enddo
       !
       o_dentot%d_nuc    = d_nucm
       o_dentot%n_e      = n_e
       o_dentot%n_muon   = n_muon
       o_dentot%n_nue    = 0._pr
       o_dentot%n_numuon = 0._pr
       !
    endif
    !Check that mu_e and mu_muon are the same
    if ( mattlep%mu_e.gt.CST_mmuonc2.and.dabs(mattlep%mu_e-mattlep%mu_muon).gt.1.0) then
       write(*,*)"!! issues muon chemical potential: ",i,mattlep%mu_e,mattlep%mu_muon,i_n_nuc,ddn
       stop "!! issues with mu_e and mu_muon"
    endif
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterTotT0_beta_npemuon
  !
  !
end module matterTotT0Core
