! =============================================================
!
!                        MODULE  nsUnifMod
!
! =============================================================
!
!
! --------------------------NOTES------------------------------
!
!  Build the EOS in the crust.
!  for the TOV solver.
!             nb   baryon number density in fm-3
!             rho  energy-density in g/cm3
!             pre  pressure in dynes/cm2
!
! -------------------------------------------------------------
! Code by Guilherme Grams and Jerome Margueron
! Date: 29-04-2021
! Latest revision - 24-06-2022
! -------------------------------------------------------------

MODULE neutronStarCore

  use acc; use cst; use commType;
  use matterBarT0AllType;
  use matterBarT0AllCoef;
  use matterTotT0Type;
  use matterTotT0Core;
  use nucleusCLDMCoef;
  use nucleusType;
  use matterLepT0Core;
  use matterLepT0Coef;
  use matterLepT0Type;
  use neutronStarType;

  !    GLOBAL VARIABLES 
  real (kind=pr),              private :: GLOBAL_nBar
  real (kind=pr),              private :: GLOBAL_Zcl, GLOBAL_Ye
  TYPE (matterBarT0All_coef),  private :: GLOBAL_coef_meta
  TYPE (nucleusCLDM_coef),     private :: GLOBAL_coef_fs
  character(len=common_length_1),     private   :: GLOBAL_fmuon
  character(len=common_length_1),     private   :: GLOBAL_fneutrino
  !
contains

  subroutine neutronStar_compute_nseos(i_ns_massRef,i_coef_meta, i_fmuon, i_fneutrino, i_fbnuc, i_fblep, i_coeflep, i_coef_fs, i_aInit, i_flags_ns, i_nBVec, i_nDen, o_uMEosUM, o_uMEosBeta)
    !subroutine nsUnif_compute_eos(coef_meta,nsUnif_inp,nsUnif_param, nseosUM,nseosBeta,nseosGS)

    use spl;
    !  USE metaEosT0;  USE metaEosT0Type;

    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    real (kind=pr), dimension(3) ,       intent(in)  :: i_ns_massRef
    TYPE (matterBarT0All_coef),      intent(in)            :: i_coef_meta
    character(len=common_length_1), intent(in)   :: i_fmuon
    character(len=common_length_1), intent(in)   :: i_fneutrino
    character(len=common_length_1), intent(in)   :: i_fbnuc
    character(len=common_length_1), intent(in)   :: i_fblep
    TYPE (matterLepT0_coef),         intent(in)            :: i_coeflep
    TYPE (nucleusCLDM_coef),         intent(in)            :: i_coef_fs
    real (kind=pr), dimension(4),    intent(in)            :: i_aInit
    integer, dimension(2),           intent(in)            :: i_flags_ns
    real (kind=pr),dimension(i_nDen),intent(in)            :: i_nBVec   
    integer,                         intent(in)            :: i_nDen
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! --------------------- 
    !
    TYPE (neutronStar_UnifiedEoS) , intent(out)  :: o_uMEosUM, o_uMEosBeta
    !
    ! ---------------------
    ! LOCAL VARIABLES 
    ! ---------------------  
    TYPE (neutronStar_eos_outputs) :: o_nsEos_beta
    !
    ! Object variables
    TYPE (neutronStar_crust)        :: crustGS, crustBeta, crust28, crust40, crust50
    TYPE (neutronStar_crust)        :: crustGS0, crustBeta0
    TYPE (matterTotT0_den)      :: dentot
    TYPE (matterBarT0All_den)    :: eosDen_unif
    TYPE (matterBarT0All_thermo) :: mattall
    TYPE (matterLepT0_thermo)    :: mattlep
    TYPE (matterTotT0_thermo)    :: mattot, mattot0
    TYPE (neutronStar_pastaInputs)  :: pastaIn
    TYPE (neutronStar_pastaOutputs) :: pastaOut
    TYPE (neutronStar_UnifiedEoS)   :: uMEosGS  !
    real (kind=pr) ,dimension(4)      :: varBeta, var28, var40, var50, varGS, varGS0
    real (kind=pr),dimension(:,:),allocatable  :: unifVec
    !
    real (kind=pr)            :: massRef
    real (kind=pr)            :: previous_xdunif
    real (kind=pr)            :: y_eTot, y_muonTot
    !
    ! density to start GS calculation
    !
    real (kind=pr), parameter :: den_GS =  1.0d-2
    !
    integer        :: ifirst
    integer        :: iGSsol, flagdoGS
    integer        :: ifailBeta, ifail28, ifail40, ifail50
    integer        :: ip, iz, id, idMax, id0
    !  integer        :: iden, iz, ip, ipmax, ip_cl,ip_unif, ii
    integer        :: flagOuterCrustBeta, flagOuterCrustGS
    integer        :: flagCrust
    real (kind=pr) :: AclBeta, nclBeta, YeBeta, ngBeta, ZclBeta
    real (kind=pr) :: ZclBeta0
    real (kind=pr) :: Zcl, Acl, ncl, Ye, ng
    real (kind=pr) :: e2a_min, vsc_fr_UM
    integer        :: ZclGS
    integer        :: ibeta
    ! loop variables 
    integer        :: NPOINT
    real (kind=pr) :: den_step_log, den_step_lin, den_step_core, nBar, nBar0
    ! Maxwell construction
    real (kind=pr) :: xh
    real (kind=pr) :: rho_Mw, pres_Mw, mu_n_Mw, cs_Mw, enth_Mw
    integer        :: i
    ! numeric adiab index
    real (kind=pr) :: dp_dnb, gamma_num
    ! character variables to name output
    character (len=1) :: cFS1 
    character (len=4) :: cFit  
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    ! save meta coeficients in GLOBAL type
    !GLOBAL_coef_meta  = coef_meta
    !
    ! define character to name output
    !
    ! write(cFS1,'(i1)')  nsUnif_inp%FS
    ! if(nsUnif_inp%fit.eq.1) write(cFit,'(a4)')"Etot"
    ! if(nsUnif_inp%fit.eq.2) write(cFit,'(a3)')"E2A"
    !
    if (lverb) write(*,*)" Crust EOS:"
    !
    ! set up flags and initial conditions
    !
    flagdoGS        = i_flags_ns(1)! 1 do ground state with shell effects
    flagCrust       = i_flags_ns(2)! 1 do crust, 0 just uniform matter
    ! initialize guess.
    varBeta(1)    = i_aInit(1) ! Acl
    varBeta(2)    = i_aInit(2) ! ncl
    varBeta(3)    = i_aInit(3) ! Ye
    varBeta(4)    = i_aInit(4) ! ng = 0, start always in outer-crust
    !
    ifailBeta = 0; ifail28 = 0; ifail40 = 0; ifail50 = 0;
    previous_xdunif = 0.9 
    ip = 1 ! iteration inside the crust-core phase transition (pasta phase)
    flagOuterCrustBeta = 1 ! 1 = do outer crust, 0 = do inner crust
    flagOuterCrustGS = 1 ! 1 = do outer crust, 0 = do inner crust
    !
    ! define mass reference: Mass ref = neutron mass - BE_nuc_ref
    massRef = CST_mnc2 - i_ns_massRef(1)  
    ! Open output files
    !
    ! Results:
    !open(unit=22,file="../res/nsUnif-v1.1/CrustBeta-"//trim(nsUnif_inp%nucEP)//"-FS"//cFS1//"-Fit-"//trim(cFit)//".out",status="unknown")
    ! EOS:
    !
    open(unit=30,file= "GGeos.dat",status="unknown")
    !open(unit=61,file= "../res/Compose/DHSL69-dirCode-cutPT.out",status="unknown")
    !open(unit=71,file= "../res/nsUnif-v1.1/thermo-Beta-"//trim(nsUnif_inp%nucEP)//"-FS"//cFS1//"-Fit"//trim(cFit)//".out",status="unknown")!save  beta here
    ! Phase transition properties:
    !open(unit=91,file="../res/nsUnif-v1.1/phase_transitions-"//trim(nsUnif_inp%nucEP)//"-FS"//cFS1//"-Fit"//trim(cFit)//".out",status="unknown")
    !
    !write(61,*)"#  i, eosCompose(:)"                
    !write(60,*)"#   nB(fm-3),  p_tot_Unif (MeV/fm^3), mu_n_unif (MeV), E/A_unif (MeV), rhoUnif (MeV), cs, E/A_lep (MeV)"                
    !write(71,*)"#   nB(fm-3),  E/A_tot (MeV/fm^3), press_tot (MeV/fm^3), mu_n_beta (MeV), cs. E/A_el (MeV), E/A_gas (MeV)"                
    !write(22,*)"#   nB(fm-3), Acl, Zcl, Icl, Itot, Ye, u, E/A_cl (MeV), E/A_bulk (MeV), E/A_coul (MeV), E/A_surf (MeV), E/A_curv (MeV)"                    
    !
    ! ============================
    ! loop on baryon density 
    ! ============================
    !
    y_eTot = 0.0
    y_muonTot = 0.0
    !
    ifirst = 0
    !
	if (lverb) write(*,'(a15,5e14.4)')"init cond = ", i_aInit(:)
	if (lverb) write(*,'(a15,5e14.4)')"i_coef_fs = ", i_coef_fs%Csurf, i_coef_fs%sigSurf
	
    loopDen: do id = 1, i_nDen
       !
       !write(*,*)'========init loop calc================='
       !GLOBAL_nBar = nBVec(id) i_nBVec(i_nDen)
       GLOBAL_nBar = i_nBVec(id)
       if (lverb) write(*,*)
       if (lverb) write(*,'(a15,5e10.4)')"nBar = ",GLOBAL_nBar
       !
       ! uniform matter quantities
       !
       if (lverb) write(*,*)"------ Uniform matter properties ------"
       call matterTotT0_setup_matter(GLOBAL_nBar, previous_xdunif, y_eTot, y_muonTot, i_fmuon, i_fneutrino,  i_fbnuc, i_fblep,  i_coef_meta, &
            & i_coeflep, dentot, mattall, mattlep, mattot)        !
       previous_xdunif = dentot%d_nuc
       !
       if (lverb) write(*,*)'uniform mattot (in NS) = e2a, pre, rho '
       if (lverb) write(*,'(10f14.3)') mattot%e2a_b,  mattot%pre_b,  mattot%rho_b
       if (lverb) write(*,*)'d_nuc =',  dentot%d_nuc
       if (lverb) write(*,*)'in beta-eq: p_b, p_e =',mattall%pre_b, mattlep%pre_lep * dentot%n_lep / dentot%n_b
       if (lverb) write(*,*)'lep, e2a, p =',mattlep%e2n_lep, mattlep%pre_lep 
       if (lverb) write(*,'(a19,10f14.5)')"esym, esym2 =",mattall%esym_b,mattall%esym2_b
       o_uMEosUM%eos(1,id)  = GLOBAL_nBar
       o_uMEosUM%eos(2,id)  = mattot%rho_b * CONV_MeV_fm3_to_g_cm3      ! total energy density in g.cm-3
       !o_uMEosUM%eos(2,id)  =(mattot%e2a_b + CST_mnc2*GLOBAL_nBar*dentot%x_n + CST_mpc2*GLOBAL_nBar*denbeta%x_p)*GLOBAL_nBar * CONV_MeV_fm3_to_g_cm3      ! total energy density in g.cm-3
       o_uMEosUM%eos(3,id)  = mattot%pre_b * CONV_MeV_fm3_to_dyn_cm2    ! pressure in dyn.cm 2
       o_uMEosUM%eos(4,id)  = mattot%cs2_b
       o_uMEosUM%eos(5,id)  = mattot%e2a_b 
       !o_uMEosUM%eos(1,id)  = GLOBAL_nBar
       !o_uMEosUM%eos(2,id)  = mattall%e2a_b     ! total energy density in g.cm-3
       !o_uMEosUM%eos(3,id)  = mattall%pre_b     ! pressure in dyn.cm 2
       !o_uMEosUM%eos(4,id)  = mattlep%e2n_lep*0.5*(1.0-denbeta%d_nuc)
       !o_uMEosUM%eos(5,id)  = mattlep%pre_lep!*0.5*(1.0-denbeta%d_nuc)
       !o_uMEosUM%eos(5,id)  = mattot%h_b
       !
       ! define vcs at frozen compositon in UM
       vsc_fr_UM = (mattot%k_nuc +GLOBAL_Ye*mattlep%k_lep)/(9._pr*mattot%h_b)

      
       ! *********************************************
       !          eosCompose
       ! *********************************************
       ! nb
       o_uMEosUM%eosCompose(1,id) = GLOBAL_nBar
       ! tot press
       o_uMEosUM%eosCompose(2,id) = mattot%pre_b
       ! neutron chemical potential, without the mass term
       o_uMEosUM%eosCompose(3,id) = mattot%nu_n  
       ! charge chemical potential, with the mass term
       o_uMEosUM%eosCompose(4,id) = mattot%mu_p - mattot%mu_n
       ! leptons effective chemical potential
       o_uMEosUM%eosCompose(5,id) = ( mattot%mu_e * dentot%n_e + mattot%mu_muon * dentot%n_muon)/dentot%n_lep
       ! energy per particle, without the mass term
       o_uMEosUM%eosCompose(6,id) = mattot%e2a_b  
       !
       ! fraction of free neutrons
       o_uMEosUM%eosCompose(7,id)  = dentot%x_n  
       ! fraction of free protons
       o_uMEosUM%eosCompose(8,id)  = dentot%x_p 
       ! fraction of free electrons
       o_uMEosUM%eosCompose(9,id)  = dentot%y_e
       ! fraction of free muons
       o_uMEosUM%eosCompose(10,id) = dentot%y_muon
       ! mass number Acl
       o_uMEosUM%eosCompose(11,id) = 0.0_pr ! Acl = zero in unif matter
       ! number of protons in cluster Zcl
       o_uMEosUM%eosCompose(12,id) = 0.0_pr ! Zcl = zero in unif matter
       ! fraction of clusters
       o_uMEosUM%eosCompose(13,id) = 0.0_pr ! no clusters in unif matter
       ! vsc2
       o_uMEosUM%eosCompose(14,id) = vsc_fr_UM 
       !o_uMEosUM%eosCompose(14,id) = mattot%cs2_b 
       ! esym in UM
       o_uMEosUM%eosCompose(15,id) = mattall%esym_b
       ! esym2 in UM
       o_uMEosUM%eosCompose(16,id) = mattall%esym2_b            
       !
       o_uMEosUM%eos2(1,id)  = GLOBAL_nBar!*CST_GMsun2c2!*1.d39 *CST_mNi64g/CST_Msol ! rho in solar units
       o_uMEosUM%eos2(2,id)  = (mattot%e2a_b + i_ns_massRef(1))! /CST_mNi64c2 !mattot%rho_b
       o_uMEosUM%eos2(3,id)  = mattot%pre_b
       o_uMEosUM%eos2(4,id)  = GLOBAL_nBar*massRef*1.d39*CST_GMsun2c2/CST_Msol ! rho in solar units
       !o_uMEosUM%eos2(3,id)  = 0._pr
       !        if (id.ne.1) o_uMEosUM%eos2(3,id) = (log(mattot%pre_b) - log(mattbeta0%pre_b)) / (log(GLOBAL_nBar*CST_mNi64c2) - log(nBar0*CST_mNi64c2))
       !if (id.ne.1) o_uMEosUM%eos2(4,id) = sqrt((mattot%pre_b - mattbeta0%pre_b) / (mattot%rho_b - mattbeta0%rho_b))
       !
       ! For our analysis:
       !write(*,*)GLOBAL_nBar,o_uMEosUM%eosCompose(5,id)
       !write(60,*)GLOBAL_nBar,mattbeta%pre_b,mattot%nu_n,mattot%e2a_b,mattot%rho_b,mattot%cs2_b,mattlep%e2n_e
       !write(60,*)id,o_uMEosUM%eos(:,id),0.5*(1.0-denbeta%d_nuc)
       !write(70,*)id, GLOBAL_nBar,mattot%e2a_b,  mattot%pre_b,o_uMEosUM%eos2(4,id)

       ! non-uniform matter: beta and fixed Z (shell)
       !     
       if (flagCrust.eq.1) then ! calculate clusterized matter while eClBeta < eUnif
          !
          ! beta equilibrium
          !
          !if (lverb) write(*,*)"**** Beta equilibrium matter properties"
          call neutronStar_compute_eos_umeos_beta(i_fmuon, i_fneutrino, i_coef_meta,i_coef_fs,flagOuterCrustBeta,varBeta,crustBeta,ifailBeta)
          !call neutronStar_compute_eos_umeos_beta(neutronStar_inp,neutronStar_param,flagOuterCrustBeta,varBeta,crustBeta,ifailBeta)
          !
          crustGS = crustBeta ! if nb < 0.01 Ground State is Beta-eq
          AclBeta = varBeta(1)
          nclBeta = varBeta(2)
          YeBeta  = varBeta(3)
          ngBeta  = varBeta(4)
          ZclBeta = YeBeta * AclBeta * ( 1._pr - ngBeta / nclBeta ) / ( 1._pr - ngBeta / GLOBAL_nBar )
          if (lverb) write(*,*)' *********** crust properties ***********'
          if (lverb) write(*,'(a15,5f14.2)')'Acl, Zcl, Ye =',AclBeta,ZclBeta,YeBeta
          if (lverb) write(*,'(a15,5e10.3)')'  ncl, ng    =',nclBeta,ngBeta
          if (lverb) write(*,'(a19,10f14.5)')"e_totCrust, e_totUM =",crustBeta%e2a_tot,mattot%e2a_b
          if (lverb) write(*,'(a19,10f14.5)')"e_cl, e_bulk =",crustBeta%E_cl/AclBeta,crustBeta%e2acl_bulk
          if (lverb) write(*,'(a19,10f14.5)')"e_coul, e_surf =",crustBeta%E_coul/AclBeta,crustBeta%E_surf/AclBeta
          if (lverb) write(*,'(a19,10f14.5)')"mu_n, mu_p =",crustBeta%mu_cl_n,crustBeta%mu_cl_p
          if (lverb) write(*,*)
          !
          
          ! Store unified EOS properties at beta equilibrium:
          !
          if (ifailBeta.eq.0) then
             !
             ! save eos
             !
             o_uMEosBeta%eos(1,id) = GLOBAL_nBar
             o_uMEosBeta%eos(2,id) = crustBeta%rho * CONV_MeV_fm3_to_g_cm3         ! total energy density in g.cm-3
             !o_uMEosBeta%eos(2,id) = (crustBeta%e2a_tot + i_ns_massRef(1))*GLOBAL_nBar  * CONV_MeV_fm3_to_g_cm3         ! total energy density in g.cm-3
             o_uMEosBeta%eos(3,id) = crustBeta%p_tot * CONV_MeV_fm3_to_dyn_cm2     ! pressure in dyn.cm 2  ! add this to nuc data toolkit
             o_uMEosBeta%eos(4,id) = 0._pr
             if (id.ne.1) o_uMEosBeta%eos(4,id) = (crustBeta%p_tot - crustBeta0%p_tot) / (crustBeta%rho - crustBeta0%rho)
             o_uMEosBeta%eos(5,id) = crustBeta%e2a_tot
             !o_uMEosBeta%eos(5,id) = crustBeta%enthalpy
             !
             dp_dnb = 0.0
             if (id.ne.1) dp_dnb = (crustBeta%p_tot - crustBeta0%p_tot) / (GLOBAL_nBar - nBar0)		
             gamma_num = (GLOBAL_nBar/crustBeta%p_tot) * dp_dnb              
             !
             ! sound speed analytically at fr YE
             !vsc_fr = crust%cs2_crust_fr
 
             !write(*,*)'       sound speed '
             !write(*,*)'              gamma'
             !write(*,*)' analyl = ',crustBeta%gamma_crust_fr,' ; num = ',gamma_num
             !write(20,*)GLOBAL_nBar, vsc_fr_UM   
             write(30,*)GLOBAL_nBar, o_uMEosBeta%eos(2,id)*CONV_g_cm3_to_fm4, o_uMEosBeta%eos(3,id)*CONV_dyn_cm2_to_fm4,crustBeta%cs2_crust_fr
             !write(33,*)GLOBAL_nBar,crustBeta%gamma_crust_fr,gamma_num
             !write(33,*)GLOBAL_nBar,crustBeta%cs2_crust,o_uMEosBeta%eos(4,id)
             !write(*,*)'              gamma'
             !write(*,*)'              gamma'
             
             o_uMEosBeta%eos2(1,id)  = GLOBAL_nBar!*CST_GMsun2c2!*1.d39 *CST_mNi64g/CST_Msol ! rho in solar units
             o_uMEosBeta%eos2(2,id)  = (crustBeta%e2a_tot + i_ns_massRef(1))! /CST_mNi64c2 !mattot%rho_b
             o_uMEosBeta%eos2(3,id)  = crustBeta%p_tot   
             o_uMEosBeta%eos2(4,id)  = GLOBAL_nBar*massRef*1.d39*CST_GMsun2c2/CST_Msol ! rho in solar units
             !o_uMEosBeta%eos2(1,id)  = GLOBAL_nBar*CST_GMsun2c2*1.d39 *CST_mNi64g/CST_Msol ! rho in solar units
             !o_uMEosBeta%eos2(2,id)  = (crustBeta%e2a_tot + CST_mnc2 - CST_mNi64c2) /CST_mNi64c2
             !o_uMEosBeta%eos2(3,id)  = 0._pr
             !              if (id.ne.1) o_uMEosBeta%eos2(3,id) = (log(crustBeta%p_tot) - log(crustBeta0%p_tot)) / (log(GLOBAL_nBar*CST_mNi64c2) - log(nBar0*CST_mNi64c2))
             !if (id.ne.1) o_uMEosBeta%eos2(3,id) = (log(crustBeta%p_tot) - log(crustBeta0%p_tot)) / (log(GLOBAL_nBar) - log(nBar0))
             !o_uMEosBeta%eos2(4,id)  = sqrt(o_uMEosBeta%eos(4,id))              
             !
             ! save crust properties
             o_uMEosBeta%crust(1,id) = AclBeta
             o_uMEosBeta%crust(2,id) = nclBeta
             o_uMEosBeta%crust(3,id) = YeBeta  ! 
             o_uMEosBeta%crust(4,id) = ngBeta
             o_uMEosBeta%crust(5,id) = ZclBeta
             o_uMEosBeta%crust(6,id) = crustBeta%xi
             o_uMEosBeta%crust(7,id) = crustBeta%e2a_tot              ! add this to nuc data toolkit
             o_uMEosBeta%crust(8,id) = crustBeta%E_cl/AclBeta
             o_uMEosBeta%crust(9,id) = crustBeta%e2acl_bulk
             o_uMEosBeta%crust(10,id) = crustBeta%E_coul/AclBeta
             o_uMEosBeta%crust(11,id) = crustBeta%E_surf/AclBeta
             o_uMEosBeta%crust(12,id) = crustBeta%E_curv/AclBeta
             o_uMEosBeta%crust(13,id) = crustBeta%e2v_g / GLOBAL_nBar
             o_uMEosBeta%crust(14,id) = crustBeta%VWS
             o_uMEosBeta%crust(15,id) = crustBeta%mu_cl_n  ! add this to nuc data toolkit
             o_uMEosBeta%crust(16,id) = crustBeta%mu_cl_p  ! add this to nuc data toolkit
             o_uMEosBeta%crust(17,id) = crustBeta%u
             o_uMEosBeta%crust(18,id) = crustBeta%mu_cl_isol_n
             o_uMEosBeta%crust(19,id) = crustBeta%mu_cl_isol_p
             !
             !       write(33,*)'NS beta: condition. Nb, Ye =',o_uMEosBeta%eos(1,id),o_uMEosBeta%crust(3,id),' T = 0'
             !       write(33,*)'NS beta: solution Acl, ncl, ng =',o_uMEosBeta%crust(1,id),o_uMEosBeta%crust(2,id),o_uMEosBeta%crust(4,id)
             !       write(33,*)'NS beta: Icl =',o_uMEosBeta%crust(6,id)
             !       write(33,*)
             !       write(33,*)'esurf, ecoul =',o_uMEosBeta%crust(11,id),o_uMEosBeta%crust(10,id)
             !       write(33,*)'pbulk, psurf, pcoul =',crustBeta%Pcl_bulk  , crustBeta%P_surf, crustBeta%P_coul
             !       write(33,*)
             ! *********************************************
             !          eosCompose
             ! *********************************************
             ! nb
             o_uMEosBeta%eosCompose(1,id) = GLOBAL_nBar
             ! tot press
             o_uMEosBeta%eosCompose(2,id) = crustBeta%p_tot
             ! neutron chemical potential, without the mass term
             o_uMEosBeta%eosCompose(3,id) = crustBeta%mu_cl_n
             ! proton chemical potential, without the mass term ???????
             o_uMEosBeta%eosCompose(4,id) = crustBeta%mu_cl_p + CST_mpc2 -(crustBeta%mu_cl_n + CST_mnc2)
             ! leptons chemical potential, without the mass term ???????
             o_uMEosBeta%eosCompose(5,id) = crustBeta%mu_el        ! add this to nuc data toolkit
             ! energy per particle, without the mass term
             o_uMEosBeta%eosCompose(6,id) = crustBeta%e2a_tot
             !
             ! fraction of free neutrons
             o_uMEosBeta%eosCompose(7,id) = ngBeta/GLOBAL_nBar
             ! fraction of free protons
             o_uMEosBeta%eosCompose(8,id) = 0.0_pr !denbeta%x_p
             ! fraction of free electrons
             o_uMEosBeta%eosCompose(9,id) = YeBeta
             ! fraction of free muons
             o_uMEosBeta%eosCompose(10,id) = dentot%n_muon/GLOBAL_nBar
             ! mass number Acl
             o_uMEosBeta%eosCompose(11,id) = AclBeta 
             ! number of protons in cluster Zcl
             o_uMEosBeta%eosCompose(12,id) = ZclBeta
             ! fraction of clusters
             o_uMEosBeta%eosCompose(13,id) = AclBeta/(AclBeta + crustBeta%N_g)		  
             ! vsc2
             !o_uMEosBeta%eosCompose(14,id) = o_uMEosBeta%eos(4,id) 
             ! sound speed at fixed composition
             o_uMEosBeta%eosCompose(14,id) = crustBeta%cs2_crust_fr
             ! esym in UM
             o_uMEosBeta%eosCompose(15,id) = mattall%esym_b
             ! esym2 in UM
             o_uMEosBeta%eosCompose(16,id) = mattall%esym2_b  
             !
             uMEosGS = o_uMEosBeta
             !
          endif
          !
          ! outer/inner crust transition: check the sign of the chemical potential
          !
          if (crustBeta%mu_cl_n.ge.0._pr.and.flagOuterCrustBeta.eq.1) then
             !
             if (lverb) write(*,*)
             if (lverb) write(*,*)'END OF OUTER CRUST BETA'
             if (lverb) write(*,*)'mu_cl_n > 0: GO TO INNER CRUST: CLUSTER + GAS'
             if (lverb) write(*,*)'GLOBAL_nBar:',nBar0,'Ye:',YeBeta,'mu_cl_n:',crustBeta0%mu_cl_n
             if (lverb) write(*,*)
             !
             ! store TOV outputs, nb and rho drip
             !
             o_uMEosUM%i_drip     = id0
             o_uMEosUM%nb_drip    = nBar0
             o_uMEosUM%rho_drip   = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3 
             !            
             o_uMEosBeta%i_drip   = id0
             o_uMEosBeta%nb_drip  = nBar0
             o_uMEosBeta%rho_drip = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3 
             !
             uMEosGS%i_drip     = id0
             uMEosGS%nb_drip    = nBar0
             uMEosGS%rho_drip   = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3
             !
             ! exit outercrust
             flagOuterCrustBeta = 0 ! 1 = do outer crust, 0 = do inner crust
             ! initilize the gas density
             varBeta(4) = 1.d-3 * GLOBAL_nBar
             !
          endif
          !
          ! crust-core transition (in beta equilibrium): in terms of E/A 
          !
          if (crustBeta%e2a_tot.gt.mattot%e2a_b) then
             !
             if (lverb) write(*,*)'end of inner crust' 
             if (lverb) write(*,*)'enter core at nb0=',nbar0,'exit crust'
             if (lverb) write(*,*)'e_unif_tot0 =',mattot0%e2a_b,'e_unif_tot =',mattot%e2a_b
             if (lverb) write(*,*)'eBeta0 =',crustBeta0%e2a_tot,'eBeta =',crustBeta%e2a_tot
             !
             ! store outputs to TOV
             o_uMEosUM%i_cc   = id0
             o_uMEosUM%nb_cc  = nBar0
             o_uMEosUM%rho_cc = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3  
             o_uMEosUM%nb_pasta  = nBar0
             o_uMEosUM%nb_core   = nBar0
             o_uMEosUM%rho_pasta = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3
             o_uMEosUM%rho_core  = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3
             !
             o_uMEosBeta%i_cc   = id0
             o_uMEosBeta%nb_cc  = nBar0
             o_uMEosBeta%rho_cc = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3  
             o_uMEosBeta%nb_pasta  = nBar0
             o_uMEosBeta%nb_core   = nBar0
             o_uMEosBeta%rho_pasta = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3
             o_uMEosBeta%rho_core  = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3
             !
             flagCrust = 0
             !
          endif
          !
          ! now work at fixed Z (shell)
          !
          iGSsol = 0
          !
          if (flagdoGS.ne.0.and.GLOBAL_nBar.gt.den_GS) then
             !
             ! This condition may change dependong on the calculation you are doing
             ! if the shell calculation starts in the inner crust, then we shall set flagOuterCrustShell = 0
             ! if we start the shell calculation already in the outer crust, flagOuterCrustShell will be set later
             !if (den_GS.gt.uMEosBeta%nb_cc.and.flagOuterCrustBeta.eq.0) flagOuterCrustGS = 0 ! 1 = do outer crust, 0 = do inner crust
             flagOuterCrustGS = 0 ! 1 = do outer crust, 0 = do inner crust
             !
             ifirst = ifirst + 1
             !
             if (ifirst.eq.1) write(72,*)"# fixed Z solution:"
             !
             !write(*,*)"**** Fixed Z matter properties"
             !           
             ! loop on different shells, within the same baryon density 
             do iz = 1,3 ! iz=1 -> Z=28, iz=2 -> Z=40, iz=3 -> Z=50
                !
                if (iz.eq.1) then
                   !
                   Zcl = 28._pr
                   if (ifirst.eq.1.or.ifail28.eq.1) var28 = varBeta
                   call neutronStar_compute_eos_umeos_GS(i_fmuon, i_fneutrino, i_coef_meta,i_coef_fs,flagdoGS,flagOuterCrustGS,Zcl,var28,crust28,ifail28)
                   !call neutronStar_compute_eos_umeos_GS(neutronStar_inp,neutronStar_param,flagOuterCrustGS,Zcl,var28,crust28,ifail28)
                   if (lverb) write(*,*)'Z28: E/A=',crust28%e2a_tot 
                   Acl = var28(1)
                   ncl = var28(2)
                   Ye = var28(3)
                   ng = var28(4)
                   !if (ifail28.eq.0) write(28,*)GLOBAL_nBar,Acl,Zcl,crust28%xi,(1._pr-2._pr*Ye),Ye,crust28%u, &
                   !     &  crust28%E_cl/Acl,crust28%e2acl_bulk,crust28%E_coul/Acl,&
                   !     &  crust28%E_surf/Acl,crust28%E_curv/Acl, &
                   !     &  crust28%p_tot,crust28%mu_cl_n, crust28%e2a_tot
                   !
                elseif (iz.eq.2) then
                   !
                   Zcl = 40._pr
                   if (ifirst.eq.1.or.ifail40.eq.1) var40 = varBeta
                   call neutronStar_compute_eos_umeos_GS(i_fmuon, i_fneutrino, i_coef_meta,i_coef_fs,flagdoGS,flagOuterCrustGS,Zcl,var40,crust40,ifail40)
                   !call neutronStar_compute_eos_umeos_GS(neutronStar_inp,neutronStar_param,flagOuterCrustGS,Zcl,var40,crust40,ifail40)
                   if (lverb) write(*,*)'Z40: E/A=',crust40%e2a_tot 
                   Acl = var40(1)
                   ncl = var40(2)
                   Ye = var40(3)
                   ng = var40(4)
                   !if (ifail40.eq.0) write(40,*)GLOBAL_nBar,Acl,Zcl,crust40%xi,(1._pr-2._pr*Ye),Ye,crust40%u, &
                   !     &  crust40%E_cl/Acl,crust40%e2acl_bulk,crust40%E_coul/Acl,&
                   !     &  crust40%E_surf/Acl,crust40%E_curv/Acl, &
                   !     &  crust40%p_tot,crust40%mu_cl_n, crust40%e2a_tot
                   !
                elseif (iz.eq.3) then
                   !
                   Zcl = 50._pr
                   if (ifirst.eq.1.or.ifail50.eq.1) var50 = varBeta
                   call neutronStar_compute_eos_umeos_GS(i_fmuon, i_fneutrino, i_coef_meta,i_coef_fs,flagdoGS,flagOuterCrustGS,Zcl,var50,crust50,ifail50)
                   !call neutronStar_compute_eos_umeos_GS(neutronStar_inp,neutronStar_param,flagOuterCrustGS,Zcl,var50,crust50,ifail50)
                   if (lverb) write(*,*)'Z50: E/A=',crust50%e2a_tot 
                   Acl = var50(1)
                   ncl = var50(2)
                   Ye = var50(3)
                   ng = var50(4)
                   !if (ifail50.eq.0) write(50,*)GLOBAL_nBar,Acl,Zcl,crust50%xi,(1._pr-2._pr*Ye),Ye,crust50%u, &
                   !     &  crust50%E_cl/Acl,crust50%e2acl_bulk,crust50%E_coul/Acl,&
                   !     &  crust50%E_surf/Acl,crust50%E_curv/Acl, &
                   !     &  crust50%p_tot,crust50%mu_cl_n, crust50%e2a_tot
                   !
                endif
                !
             enddo
             !
             !	check the lower energy among different shells
             !
             if (lverb) write(*,*)"**** GS for fixed Z matter properties"
             e2a_min = min(crust28%e2a_tot,crust40%e2a_tot,crust50%e2a_tot,1.d8)
             !
             !              iGSsol = 0
             if (crust28%e2a_tot.eq.e2a_min) then ! solution for Z=28
                write(*,*)"Solution for Z=28"
                crustGS = crust28
                varGS = var28
                ZclGS = 28
             elseif (crust40%e2a_tot.eq.e2a_min) then ! solution for Z=40
                write(*,*)"Solution for Z=40"
                crustGS = crust40
                varGS = var40
                ZclGS = 40
             elseif (crust50%e2a_tot.eq.e2a_min) then ! solution for Z=50
                write(*,*)"Solution for Z=50"
                crustGS = crust50
                varGS = var50
                ZclGS = 50
             else ! no solution
                write(*,*)"No solution for Z"
                iGSsol = 1
             end if
             !
             if (lverb) write(*,*)'Z(GS), Z(Beta), E/A(GS and unif) =',ZclGS, ZclBeta, crustGS%e2a_tot, mattot%e2a_b 
             if (lverb) write(*,*)'energies, 28, 40, 50, Beta =',crust28%e2a_tot,crust40%e2a_tot,crust50%e2a_tot,crustBeta%e2a_tot
             !
             if (iGSSol.eq.0) then
                uMEosGS%eos(1,id)  = GLOBAL_nBar
                uMEosGS%eos(2,id)  = crustGS%rho   *  CONV_MeV_fm3_to_g_cm3   ! total energy density in g.cm-3
                uMEosGS%eos(3,id)  = crustGS%p_tot * CONV_MeV_fm3_to_dyn_cm2  ! pressure in dyn.cm 2
                uMEosGS%eos(4,id) = 0._pr
                if (id.ne.1) uMEosGS%eos(4,id) = (crustGS%p_tot - crustGS0%p_tot) / (crustGS%rho - crustGS0%rho)
                uMEosGS%eos(5,id) = crustGS%enthalpy
                !
                uMEosGS%eos2(1,id) = crustGS%mu_cl_n
                uMEosGS%eos2(2,id) = crustGS%rho
                uMEosGS%eos2(3,id) = crustGS%p_tot
                uMEosGS%eos2(4,id) = uMEosGS%eos(4,id)
                ! For our analysis:
                !
             endif
             !
             ! check the sign of the chemical potential for the outer / inner crust transition
             !
             if (crustGS%mu_cl_n.ge.0._pr.and.flagOuterCrustGS.eq.1) then
                if (lverb) write(*,*)
                if (lverb) write(*,*)'END OF OUTER CRUST SHELL'
                if (lverb) write(*,*)'mu_cl_n > 0: GO TO INNER CRUST: CLUSTER + GAS'
                if (lverb) write(*,*)'GLOBAL_nBar:',nBar0,'Ye:',varGS0(3),'mu_cl_n:',crustGS0%mu_cl_n
                if (lverb) write(*,*)

                uMEosGS%nb_drip  = nBar0
                uMEosGS%rho_drip = crustGS0%rho * CONV_MeV_fm3_to_g_cm3
                flagOuterCrustGS = 0 ! 1 = do outer crust, 0 = do inner crust
             endif
             !
             write(*,*)
             !
          endif ! shell exploration
          !
          ! store properties for the crust-core phase transition
          !
          if (iGSsol.eq.0.and.flagdoGS.eq.1) then ! write in the GS file
             ! For the TOV input file:
             !write(73,*)uMEosGS%eos(:,id)
             ! for our own analysis:
             !write(72,*)GLOBAL_nBar, crustGS%rho, crustGS%p_tot, crustGS%mu_cl_n, uMEosGS%eos(4,id)
          endif
          !
          if (iGSsol.eq.0.and.GLOBAL_nBar.gt.0.012) then !Save quantities to pasta phase
             pastaIn%yunif(ip)   = o_uMEosUM%eos2(1,id) !eos_unif%mu_n
             pastaIn%rhounif(ip) = o_uMEosUM%eos2(2,id) !eos_unif%rho
             pastaIn%xunif(ip)   = o_uMEosUM%eos2(3,id) !eos_unif%p
             pastaIn%csunif(ip)  = o_uMEosUM%eos2(4,id) !eos_unif%cs
             pastaIn%enthunif(ip)= o_uMEosUM%eos(5,id) !enthalpy
             pastaIn%ycl(ip)     = uMEosGS%eos2(1,id) ! crustGS%mu_cl_n 
             pastaIn%rhocl(ip)   = uMEosGS%eos2(2,id) ! crustGS%rho
             pastaIn%xcl(ip)     = uMEosGS%eos2(3,id) ! crustGS%p_tot 
             pastaIn%cscl(ip)    = uMEosGS%eos2(4,id) ! uMEosGS%cs
             pastaIn%enthcl(ip)  = uMEosGS%eos(5,id) !enthalpy
             pastaIn%xNb(ip)     = GLOBAL_nBar
             !              pastaIn%id(ip)      = id
             if (ip.eq.1) pastaIn%idshift = id - 1
             !
             ip = ip + 1
             if(ip.gt.10000)then
                write(*,*)'dimension xunif > 1000, stop'
                stop
             endif
             !
          endif ! of store properties (...)
          !
       endif ! calculation of the crust properties
       !
       ! In the core: Complete the beta eq solution with UM
       !
       if (flagCrust.eq.0) then
          ! put crust properties to zero:
          !write(22,*)GLOBAL_nBar,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.
          ! complete with uniform matter:
          !write(71,*)GLOBAL_nBar, mattot%e2a_b, mattot%pre_b, mattot%mu_n, mattot%cs2_b, mattlep%e2n_e, 0.
          !
          ! complement with core sound speed
          write(30,*)GLOBAL_nBar, o_uMEosUM%eos(2,id)*CONV_g_cm3_to_fm4, o_uMEosUM%eos(3,id)*CONV_dyn_cm2_to_fm4, vsc_fr_UM
          !
          
          if (o_uMEosUM%eosCompose(9,id).lt.1e-10)then
			o_uMEosUM%eosCompose(9,id)=1e-10
		  endif
		  !
          o_uMEosBeta%crust(:,id) = 0._pr
          o_uMEosBeta%eos(:,id)   = o_uMEosUM%eos(:,id)
          o_uMEosBeta%eos2(:,id)  = o_uMEosUM%eos2(:,id)
          o_uMEosBeta%eosCompose(:,id) = o_uMEosUM%eosCompose(:,id)
          !
       endif
       !
       !write(61,*)id, o_uMEosBeta%eosCompose(:,id)   
       !         
       ! Store the previous iteration quantities
       !
       id0        = id
       nBar0      = GLOBAL_nBar
       crustBeta0 = crustBeta
       crustGS0   = crustGS
       mattot0  = mattot
       varGS0     = varGS
       ZclBeta0   = ZclBeta
       !
       !write(*,*)		
       !
    enddo loopDen
    !
    ! store maximum density and rho
    o_uMEosBeta%ndata   = i_nDen
    o_uMEosBeta%nb_max  = o_uMEosBeta%eos(1,i_nDen)
    o_uMEosBeta%rho_max = o_uMEosBeta%eos(2,i_nDen)  
    o_uMEosUM%nb_max    = o_uMEosUM%eos(1,i_nDen)
    o_uMEosUM%rho_max   = o_uMEosUM%eos(2,i_nDen)  
    !
    ! store TOV information with Beta equilibrium
    !write(110,*)"#  BetaEoSUnified outputs to TOV eqs:"
    !write(110,*)"#  ndata      = ", uMEosBeta%ndata
    !write(110,*)"#  nmax       =  same as ndata?"
    !write(110,*)"#  denb_max   = ", uMEosBeta%nb_max  ,"(fm-3)"
    !write(110,*)"#  rho_max    = ", uMEosBeta%rho_max ,"(g.cm-3)"
    !write(110,*)"#  rho_cc     = ", uMEosBeta%rho_cc ,"(g.cm-3)"
    !write(110,*)"#  i_cc       = ", uMEosBeta%i_cc
    !write(110,*)"#  rho_drip   = ", uMEosBeta%rho_drip ,"(g.cm-3)"
    !write(110,*)"#  EosNba (fm-3), EosRho (g.cm-3), EosPre (dyn cm^2), EosCs2  "
    !
    !do id =1,idmax
    !   write(110,*)uMEosBeta%eos(1,id),uMEosBeta%eos(2,id) ,uMEosBeta%eos(3,id) ,uMEosBeta%eos(4,id)  
    !enddo
    !
    ! ********************************************************************
    !   Calculate the crust-core phase transition properties for fized Z
    ! ********************************************************************
    !
    if (flagdoGS.eq.1) then 
       !
       pastaIn%ipmax = ip - 1
       !do ip=1, pastaIn%ipmax
       !      write(*,*)ip, pastaIn%xNb(ip), pastaIn%xunif(ip), pastaIn%yunif(ip), pastaIn%xcl(ip), pastaIn%ycl(ip) 
       !enddo
       !calculate pasta if shells (fixed Z)
       call neutronStar_pasta(pastaIn,pastaOut)
       !
       ! save densities and energies of pasta
       uMEosGS%nb_pasta  = pastaOut%Nb_cl
       uMEosGS%nb_core   = pastaOut%Nb_unif
       uMEosGS%rho_pasta = pastaIn%rhocl(pastaOut%ip_cl)*CONV_MeV_fm3_to_g_cm3
       uMEosGS%rho_core  = pastaIn%rhounif(pastaOut%ip_unif)*CONV_MeV_fm3_to_g_cm3
       uMEosGS%rho_cc    = pastaIn%rhounif(pastaOut%ip_unif)*CONV_MeV_fm3_to_g_cm3
       !
       ! -------------------
       !	 Maxwell construction
       ! -------------------
       do ip = 1, pastaIn%ipmax
          id = pastaIn%idshift + ip
          if (pastaIn%xNb(ip).le.pastaOut%Nb_cl) then
             !
             uMEosGS%eos(1,id)  = pastaIn%xNb(ip)
             uMEosGS%eos(2,id)  = pastaIn%rhocl(ip) *  CONV_MeV_fm3_to_g_cm3   ! total energy density in g.cm-3
             uMEosGS%eos(3,id)  = pastaIn%xcl(ip) * CONV_MeV_fm3_to_dyn_cm2  ! pressure in dyn.cm 2
             uMEosGS%eos(4,id)  = pastaIn%cscl(ip)
             uMEosGS%eos(5,id)  = pastaIn%enthcl(ip)
             uMEosGS%eos2(1,id) = pastaIn%ycl(ip)
             uMEosGS%eos2(2,id) = pastaIn%rhocl(ip)
             uMEosGS%eos2(3,id) = pastaIn%xcl(ip)
             uMEosGS%eos2(4,id) = pastaIn%cscl(ip)
             !
          elseif (pastaIn%xNb(ip).ge.pastaOut%Nb_unif) then
             !
             uMEosGS%eos(1,id)  = pastaIn%xNb(ip)
             uMEosGS%eos(2,id)  = pastaIn%rhounif(ip) *  CONV_MeV_fm3_to_g_cm3   ! total energy density in g.cm-3
             uMEosGS%eos(3,id)  = pastaIn%xunif(ip) * CONV_MeV_fm3_to_dyn_cm2  ! pressure in dyn.cm 2
             uMEosGS%eos(4,id)  = pastaIn%csunif(ip)
             uMEosGS%eos(5,id)  = pastaIn%enthunif(ip)
             uMEosGS%eos2(1,id) = pastaIn%yunif(ip)
             uMEosGS%eos2(2,id) = pastaIn%rhounif(ip)
             uMEosGS%eos2(3,id) = pastaIn%xunif(ip)
             uMEosGS%eos2(4,id) = pastaIn%csunif(ip)
             !
          else
             xh = ( pastaIn%xNb(ip) - pastaOut%Nb_cl ) / ( pastaOut%Nb_unif - pastaOut%Nb_cl )
             rho_Mw = ( 1._pr - xh ) * pastaIn%rhocl(pastaOut%ip_cl) + xh * pastaIn%rhounif(pastaOut%ip_unif)
             pres_Mw = ( 1._pr - xh ) * pastaIn%xcl(pastaOut%ip_cl) + xh * pastaIn%xunif(pastaOut%ip_unif)
             mu_n_Mw = ( 1._pr - xh ) * pastaIn%ycl(pastaOut%ip_cl) + xh * pastaIn%yunif(pastaOut%ip_unif)
             cs_Mw = 0._pr
             enth_Mw = ( 1._pr - xh ) * pastaIn%enthcl(pastaOut%ip_cl) + xh * pastaIn%enthunif(pastaOut%ip_unif)
             !
             uMEosGS%eos(1,id)  = pastaIn%xNb(ip)
             uMEosGS%eos(2,id)  = rho_Mw   *  CONV_MeV_fm3_to_g_cm3   ! total energy density in g.cm-3
             uMEosGS%eos(3,id)  = pres_Mw * CONV_MeV_fm3_to_dyn_cm2  ! pressure in dyn.cm 2
             uMEosGS%eos(4,id)  = cs_Mw
             uMEosGS%eos(5,id)  = enth_Mw
             uMEosGS%eos2(1,id) = mu_n_Mw
             uMEosGS%eos2(2,id) = rho_Mw
             uMEosGS%eos2(3,id) = pres_Mw
             uMEosGS%eos2(4,id) = cs_Mw
             !
          endif
       enddo
       !
       ! complete GS results with uniform matter
       !
       do ip = pastaIn%ipmax+1, idMax
          id = pastaIn%idshift + ip
          !
          uMEosGS%eos(:,id)  = o_uMEosUM%eos(:,id)
          uMEosGS%eos2(:,id) = o_uMEosUM%eos2(:,id)
          !
          if(o_uMEosUM%eos(1,id).gt.i_nBVec(i_nDen))exit
          !
       enddo
       !
       uMEosGS%nb_max  = uMEosGS%eos(1,id)
       uMEosGS%rho_max = uMEosGS%eos(2,id)
       !
    endif
    !
    !close(110); close(120)
    !
    !
    !    if (lverb_ns) write(*,*)"Cut points near crust-core transition"  
        call neutronStar_cutPT(o_uMEosBeta)
    !
    ! Defined EosLog output 
    !
    do i = 1, 3
       o_uMEosUM%eosLog(i,:)   = log10( o_uMEosUM%eos(i,:) )
       o_uMEosBeta%eosLog(i,:) = log10( o_uMEosBeta%eos(i,:) )
       !    uMEosGS%eosLog(i,:)   = log10( uMEosGS%eos(i,:) )
    enddo
    ! redefine vcs and enthalpy in linear scale
    o_uMEosUM%eosLog(4,:)   = o_uMEosUM%eos(4,:)
    o_uMEosUM%eosLog(5,:)   = o_uMEosUM%eos(5,:)
    o_uMEosBeta%eosLog(4,:) = o_uMEosBeta%eos(4,:)
    o_uMEosBeta%eosLog(5,:) = o_uMEosBeta%eos(5,:)
    !uMEosGS%eosLog(4,:)   = uMEosGS%eos(4,:)
    !
    ! Defined EosLog output
    !
    do i = 1, 4
       o_uMEosBeta%eos2Log(i,:) = log10( o_uMEosBeta%eos2(i,:) )
    enddo
    !  o_uMEosBeta%eos2Log(1,:) = log10( o_uMEosBeta%eos2(1,:) ) ! n
    !  o_uMEosBeta%eos2Log(2,:) = log10( o_uMEosBeta%eos2(2,:) ) ! internal specific energy  
    ! 
    ! call subroutine to convert object to guaranty continuity of pressure
    ! 
    !write(*,*)"do spline in the crust-core transition"  
    !call neutronStar_spline7order(o_uMEosBeta)
    !
    ! write to Compose - cut on phase transitions
    !
    !  id = 1
    !  do i = 1, o_uMEosBeta%i_cc-4
    !
    !	if(o_uMEosBeta%eosCompose(1,i).lt.o_uMEosBeta%eosCompose(1,o_uMEosBeta%i_drip-5).or.o_uMEosBeta%eosCompose(1,i).gt.o_uMEosBeta%eosCompose(1,o_uMEosBeta%i_drip+5))then
    !    write(61,*)id, o_uMEosBeta%eosCompose(:,i)   
    !id = id + 1
    !	endif
    !
    !enddo
    !
    !do i = o_uMEosBeta%i_cc + 4, o_uMEosBeta%ndata
    !
    !if(o_uMEosBeta%eosCompose(2,i).gt.o_uMEosBeta%eosCompose(2,o_uMEosBeta%i_cc-4))then
    ! write(61,*)id, o_uMEosBeta%eosCompose(:,i)   
    !id = id + 1
    !endif
    !
    ! enddo
    !  o_uMEosBeta%ndataFinal = id - 1
    !  write(*,*)o_uMEosBeta%ndataFinal,o_uMEosBeta%ndata   
    !  stop
    !
    ! in log to spline
    !
    do i = 1, 2
       !     o_uMEosUM%eosComposeLog(i,:)   = log10( o_uMEosUM%eosCompose(i,:) )
       o_uMEosBeta%eosComposeLog(i,:) = log10( o_uMEosBeta%eosCompose(i,:) )  
    enddo
    do i = 7, 10
       !     o_uMEosUM%eosComposeLog(i,:)   = log10( o_uMEosUM%eosCompose(i,:) )
       o_uMEosBeta%eosComposeLog(i,:) = log10( o_uMEosBeta%eosCompose(i,:) )  
    enddo
    !
    ! quantities that can be negative don't let in log, neither A, Z 
    do i = 3, 6
       !     o_uMEosUM%eosComposeLog(i,:)   =  o_uMEosUM%eosCompose(i,:) 
       o_uMEosBeta%eosComposeLog(i,:) =  o_uMEosBeta%eosCompose(i,:) 
    enddo
    do i = 11, 13
       !     o_uMEosUM%eosComposeLog(i,:)   =  o_uMEosUM%eosCompose(i,:) 
       o_uMEosBeta%eosComposeLog(i,:) =  o_uMEosBeta%eosCompose(i,:) 
    enddo
    !  o_uMEosBeta%eosComposeLog(14,:) = log10( o_uMEosBeta%eosCompose(14,:) )  
    o_uMEosBeta%eosComposeLog(14,:) = ( o_uMEosBeta%eosCompose(14,:) )  
    o_uMEosBeta%eosComposeLog(15,:) = o_uMEosBeta%eosCompose(15,:)  
    o_uMEosBeta%eosComposeLog(16,:) = o_uMEosBeta%eosCompose(16,:)  
    !
    !  write(*,*)"Convert Beta to ComPOSE format"  
    !  call neutronStar_write_EOS_Compose(o_uMEosBeta)  
    !
    ! call subroutine to convert object to interface with TOV solver
    ! 
    ! Define situation for the convertion: beta, GS or UM
    !write(*,*)"Convert UM"
    !call neutronStar_convert_tov(uMEosUM,o_nsEos_UM)
    !write(*,*)"Convert Beta"  
    !call neutronStar_convert_tov(o_uMEosBeta,o_nsEos_beta)
    !write(*,*)"Convert GS"
    !call neutronStar_convert_tov(uMEosGS,nseosGS)
    !
    ! END ROUTINE
    ! =====================
    !
  end subroutine neutronStar_compute_nseos
  !
  !
  subroutine neutronStar_convert_tov(uMEos,nseos)
    !
    use spl;
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    TYPE (neutronStar_UnifiedEoS) , intent(in)    :: uMeos
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! --------------------- 
    !
    TYPE (neutronStar_eos_outputs), intent(out) :: nseos
    !
    ! ---------------------
    ! LOCAL VARIABLES 
    ! --------------------- 
    !	
    integer        :: id, NPOINTLOG  
    real (kind=pr) :: den, den_step_log, den_step_lin
    !real (kind=pr), dimension(1) :: den, denLog
    !real (kind=pr), dimension(1) :: res_den, res_rho, res_pre, res_mu_n, res_cs2
    !real (kind=pr), dimension(1) :: res_denLog, res_rhoLog, res_preLog, res_mu_nLog
    real (kind=pr), dimension(:), allocatable :: help, au  
    real (kind=pr), dimension(:), allocatable :: res_data  
    !
    ! ---------------------
    ! START ROUTINE 
    ! --------------------- 
    ! Build the mesh in density
    !
    NPOINTLOG = 200
    den_step_log = ( log10(uMEos%nb_cc) - log10(uMEos%eos(1,1)) ) /(NPOINTLOG-1)
    den_step_lin  = 0.01
    !
    nseos%ndata = NPOINTLOG + (uMEos%eos(1,uMEos%ndata)-uMEos%nb_cc)/den_step_lin
    !
    ! store number of data points 
    !	
    do id = 1, NPOINTLOG
       nseos%EosLog(1,id) = log10(uMEos%eos(1,1)) + (id - 1)*den_step_log
    enddo
    !
    do id = NPOINTLOG + 1, nseos%ndata
       den = uMEos%nb_cc + den_step_lin*( id - NPOINTLOG )
       nseos%EosLog(1,id) = log10( den )
    enddo
    !  stop
    !
    ! define auxilary arrays
    allocate(help(uMeos%ndata)); allocate(au(uMeos%ndata));
    !
    ! convert from old mesh to new mesh
    !
    call spls3(uMeos%eosLog(1,:),uMeos%eosLog(2,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(2,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosLog(1,:),uMeos%eosLog(3,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(3,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosLog(1,:),uMeos%eosLog(4,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(4,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosLog(1,:),uMeos%eosLog(5,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(5,:),nseos%ndata,help,au,1,0)
    !
    ! determine the new i_cc
    !
    do id = 2, nseos%ndata
       !
       if (10**nseos%EosLog(2,id).le.uMEos%rho_drip ) then
          nseos%i_drip = id 
       else

       end if
       !
       if (10**nseos%EosLog(1,id).le.uMEos%nb_cc) then
          nseos%i_cc = id
       else
          exit
       end if
    enddo
    !
    !nseos%rho_cc   = uMeos%rho_cc
    nseos%rho_cc   = 10**nseos%EosLog(2,nseos%i_cc)
    nseos%rho_drip = uMeos%rho_drip 
    nseos%rho_max  = 10**nseos%EosLog(2,nseos%ndata)
    nseos%denb_max = 10**nseos%EosLog(1,nseos%ndata)
    !
    if (lverb) write(*,'(a25)')'# quantities to tov:'    
    if (lverb) write(*,'(a25,i6)')    '# ndata                 = ', nseos%ndata
    if (lverb) write(*,'(a25,5e15.5)')'# rho_drip              = ', nseos%rho_drip
    if (lverb) write(*,'(a25,5e15.5)')'# nb_cc    (crust-core) = ', 10**nseos%EosLog(1,nseos%i_cc)   
    if (lverb) write(*,'(a25,5e15.5)')'# rho_cc   (crust-core) = ', nseos%rho_cc    
    if (lverb) write(*,'(a25,i6)')    '# i_cc                  = ', nseos%i_cc
    if (lverb) write(*,'(a25,5e15.5)')'# denb_max              = ', nseos%denb_max
    if (lverb) write(*,'(a25,5e15.5)')'# rho_max               = ', nseos%rho_max
    !
    deallocate(help,au) 
    !  
    ! calculate the sound velocity using spline routine: vs2 = dP / drho
    ! 
    !allocate(help(nseos%ndata)); allocate(au(nseos%ndata)); allocate(res_data(nseos%ndata))
    !call spls3(nseos%eosLog(2,:),nseos%eosLog(3,:),nseos%ndata,nseos%eosLog(2,:),res_data(:),nseos%ndata,help,au,2,0)
    !nseos%EosLog(4,:) = res_data(:) * 10.**nseos%eosLog(3,:) / ( 10.**nseos%eosLog(2,:) * CST_clight**2 )
    !nseos%EosLog(4,:) = log10(nseos%EosLog(4,:))
    !deallocate(help,au,res_data)
    !  
    !write(*,'(a15)')'EOSunified : '
    !
    ! do id = 1,nseos%ndata
    !
    !  write EoS 
    !write(*,'(i6,5e15.5)')id,10**nseos%EosLog(1,id),10**nseos%EosLog(2,id)/CONV_MeV_fm3_to_g_cm3,10**nseos%EosLog(3,id)/CONV_MeV_fm3_to_dyn_cm2!,&
    !         & nseos%EosLog(4,id),10**nseos%EosLog(5,id) 
    ! 
    !  enddo
    !
    ! ------------------------
    ! END CONVERT TOV ROUTINE 
    ! ------------------------ 
    !
  end subroutine neutronStar_convert_tov

  !-----------------------------------------------------------------------

  subroutine neutronStar_cutPT(uMeos)
    !
    ! This routine cut the points near the phase transitions
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT OUTPUT VARIABLES
    ! ---------------------
    !
    TYPE (neutronStar_UnifiedEoS) , intent(inout)    :: uMeos
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !  
    integer        :: i, id
    integer        :: nDataCut,iCC_cut
    real (kind=pr) :: nbCC_cut
    real (kind=pr), dimension(4,neutronStar_nunif) :: eosCUT, eosCUTLog
    !
    !--------------------------------------------------------------------------
    ! cut phaste transitions
    !--------------------------------------------------------------------------
    !
    id = 1
    do i = 1, uMeos%i_cc
       !
       ! cut points near neutron drip
       if(uMeos%eos(1,i).lt.uMeos%eos(1,uMeos%i_drip).or.uMeos%eos(1,i).gt.uMeos%eos(1,uMeos%i_drip+3))then
          eosCUT(1,id) = uMeos%eos(1,i)
          eosCUT(2,id) = uMeos%eos(2,i)
          eosCUT(3,id) = uMeos%eos(3,i)
          eosCUT(4,id) = uMeos%eos(4,i)

          uMeos%eos2(:,id)       = uMeos%eos2(:,i)
          uMeos%eos(:,id)        = uMeos%eos(:,i)
          uMeos%eosCompose(:,id) = uMeos%eosCompose(:,i)
          !
          ! muons
          if(uMEos%eosCompose(10,i).eq.0.0_pr)then
             uMeos%eosCompose(10,id) = 0.9e-9
          endif
          !
          ! neutrons
          if(uMEos%eosCompose(7,i).eq.0.0_pr)then
             uMeos%eosCompose(7,id) = 1.e-6
          endif
          !
          ! protons
          if(uMEos%eosCompose(8,i).eq.0.0_pr)then
             uMeos%eosCompose(8,id) = 1.e-6
          endif
          !
          id = id + 1    
          !
       endif
       !
    enddo
    !
    iCC_cut  = id-1
    nbCC_cut = eosCUT(1,id-1)
    !
    ! cut points near crust-core transition
    do i = uMeos%i_cc+2, uMeos%ndata
       !
       if(uMeos%eos2(3,i).gt.uMeos%eos2(3,uMeos%i_cc))then
          eosCUT(1,id) = uMeos%eos(1,i)
          eosCUT(2,id) = uMeos%eos(2,i)
          eosCUT(3,id) = uMeos%eos(3,i)
          eosCUT(4,id) = uMeos%eos(4,i)

          uMeos%eos2(:,id)       = uMeos%eos2(:,i)
          uMeos%eos(:,id)        = uMeos%eos(:,i)
          uMeos%eosCompose(:,id) = uMeos%eosCompose(:,i)
          !
          ! muons
          if(uMEos%eosCompose(10,i).eq.0.0_pr)then
             uMeos%eosCompose(10,id) = 1.5e-9
          endif
          !
          ! protons
          if(uMEos%eosCompose(8,i).eq.0.0_pr)then
             uMeos%eosCompose(8,id) = 1.e-5
          endif
          !    
          id = id + 1
       endif
       !
    enddo
    !
    nDataCut = id -1

    !do i = 1, nDataCut
       !	write(*,*)'eos cut: ',i,eosCUT(:,i),eosCUT(3,i)/CONV_MeV_fm3_to_dyn_cm2
       !if (lverb_ns) write(*,*)'eos2 cut: ',uMeos%eos2(:,i)
       !    eosCUTLog(:,i) = log10(eosCUT(:,i))
       ! write type object to Omni EoS
       ! 

    !enddo

    if (lverb) write(*,*)'iCC_cut : ',iCC_cut
    if (lverb) write(*,*)'nbCC_cut : ',nbCC_cut
    if (lverb) write(*,*)'ndata init : ', uMeos%ndata
    if (lverb) write(*,*)'ndata after cut: ',nDataCut

    ! update points for Lorene and Omni routines
    uMeos%ndata    = nDataCut
    uMeos%nb_pasta = nbCC_cut
    uMeos%nb_cc    = nbCC_cut
    uMeos%nb_core  = nbCC_cut
    uMeos%i_cc     = iCC_cut
    uMeos%rho_cc   = uMeos%eos(2,iCC_cut)
    !
  end subroutine neutronStar_cutPT

  !-----------------------------------------------------------------------
  !-----------------------------------------------------------------------

  subroutine neutronStar_spline7order(uMEosBeta)
    !
    ! This routine performe a spline witha polynomial of order 7
    ! it splines the energy, the first, the second and third derivatives
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT OUTPUT VARIABLES
    ! ---------------------
    !
    TYPE (neutronStar_UnifiedEoS) , intent(inout)    :: uMEosBeta
    !
    !
    ! ---------------------
    ! LOCAL VARIABLES 
    ! --------------------- 
    !	
    integer        :: iden, nden, iden_1, iden_2
    integer        :: iFlag
    integer        :: i, nPoint
    integer        :: id
    real (kind=pr), dimension(uMEosBeta%ndata) :: dGamma_dn, de_dn, d2e_dn, d3e_dn
    real (kind=pr):: eSpl, PSpl, gammaSpl, vcsSpl, EnthSpl  
    real (kind=pr):: de_dnSpl, d2e_dnSpl, dP_dnSpl  
    real (kind=pr) :: n1, n2, e1, e2, de1, d2e1, d3e1, de2, d2e2, d3e2, dh
    real (kind=pr) :: n, h, a0, a1, a2, a3, a4, a5, a6, a7
    real (kind=pr) :: hh1, hh2
    !
    open(unit=25,file= "../res-v0.10/neutronStar/EoS-MM-beforeCorr-spl7ord.dat",status="unknown")
    open(unit=26,file= "../res-v0.10/neutronStar/EoS-MM-PostTreat-spl7ord.dat",status="unknown")
    ! ---------------------
    ! START spline 7th order routine  
    ! --------------------- 
    write(25,*)'# Check decontinuity on pressure:'
    write(25,*)"# i,  n_B [fm^{-3}],  rho [MeV/fm^3],   p [MeV/fm^3], Gamma, vcs, e2a, h"
    if (lverb_ns) write(*,*)"# Check decontinuity on pressure:"
    if (lverb_ns) write(*,*)"# i,  n_B [fm^{-3}],  e2a [MeV],   p [MeV/fm^3], vcs"
    !
    iFlag = 0
    nDen  = uMEosBeta%ndata
    ! Build the mesh in density
    !
    do iden = 1, nDen
       !
       ! derivative of gamma, to find n1 and n2
       !
       !      dGamma_dn(iden) = 0.0
       !      if (iden.gt.2) dGamma_dn(iden) = ((uMEosBeta%eos2(3,iden)) - (uMEosBeta%eos2(3,iden-1))) & 
       !          &  / ((uMEosBeta%eos2(1,iden)) - (uMEosBeta%eos2(1,iden-1)))
       !
       ! derivatives of the energy, to the spline
       !
       de_dn(iden) = 0.0
       if (iden.gt.1) de_dn(iden) = (uMEosBeta%eos(5,iden) - uMEosBeta%eos(5,iden-1)) & 
            &  / (uMEosBeta%eos(1,iden) - uMEosBeta%eos(1,iden-1))      
       !
       !      d2e_dn(iden) = 0.0
       !      if (iden.gt.2) d2e_dn(iden) = (de_dn(iden) - de_dn(iden-1)) & 
       !          &  / (uMEosBeta%eos(1,iden) - uMEosBeta%eos(1,iden-1))    
       !
       !      d3e_dn(iden) = 0.0
       !      if (iden.gt.3) d3e_dn(iden) = (d2e_dn(iden) - d2e_dn(iden-1)) & 
       !          &  / (uMEosBeta%eos(1,iden) - uMEosBeta%eos(1,iden-1))               
       !       
       if(uMEosBeta%eos(1,iden).gt.0.04)then
          ! 
          ! looking at the pressure
          if(iFlag.eq.0.and.uMEosBeta%eos2(3,iden).lt.uMEosBeta%eos2(3,iden-1))then
             ! looking at the derivative of gamma
             !if(abs(dGamma_dn(iden)).gt.100.0.and.iFlag.eq.0)then
             !if((d2e_dn(iden)).gt.0.0)then

             iden_1  = iden - 10

             write(*,*)'decontinuity (1) : iden_1 =',iden_1
             write(*,*)'decontinuity (1) : nb =',uMEosBeta%eos(1,iden_1),uMEosBeta%eos(1,iden)
             write(*,*)'decontinuity (1) : ener =',uMEosBeta%eos(5,iden_1),uMEosBeta%eos(5,iden)
             write(*,*)'decontinuity (1) : press =',uMEosBeta%eos2(3,iden_1),uMEosBeta%eos2(3,iden)
             !			 write(*,*)'decontinuity (1) : gamma =',uMEosBeta%eos2(3,iden-1),uMEosBeta%eos2(3,iden) 
             !			 write(*,*)'decontinuity (1) : dGamma_dn =',dGamma_dn(iden-1),dGamma_dn(iden) 
             !
             !
             ! define from crust-core transition point already calculated
             !			 iden_1  = uMEosBeta%i_cc - 20
             !			 iden_2  = uMEosBeta%i_cc + 20
             iFlag   = 1
             !
          endif
          !
          if(iFlag.eq.1)then
             !if(iFlag.eq.1.and.uMEosBeta%eos2(3,iden).ge.uMEosBeta%eos2(3,iden_1))then
             !
             ! looking at the pressure
             !if(uMEosBeta%eos(3,iden)/CONV_MeV_fm3_to_dyn_cm2.gt.uMEosBeta%eos(3,iden_1)/CONV_MeV_fm3_to_dyn_cm2)then
             ! looking at the derivative of gamma
             !			if(abs(dGamma_dn(iden)).lt.100.0)then
             !if(d2e_dnSpl(iden).gt.0.0)then
             iden_2 = iden +10
             write(*,*)'decontinuity (2) : iden_2 =',iden_2
             write(*,*)'decontinuity (2) : nb =',uMEosBeta%eos(1,iden_2)
             write(*,*)'decontinuity (2) : ener =',uMEosBeta%eos(5,iden_2)
             write(*,*)'decontinuity (2) : press =',uMEosBeta%eos(3,iden_2)/CONV_MeV_fm3_to_dyn_cm2
             !			   write(*,*)'decontinuity (2) : gamma =',uMEosBeta%eos2(3,iden-1),uMEosBeta%eos2(3,iden) 
             ! 			   write(*,*)'decontinuity (2) : dGamma_dn =',dGamma_dn(iden-1),dGamma_dn(iden)    
             !
             if(uMEosBeta%eos2(3,iden).ge.uMEosBeta%eos2(3,iden_1+9)) iFlag = 2
             !
             !endif		  
             !
          endif
          !
       endif
       !
       !  write EoS without spline correction
       !
       if (lverb_ns) write(*,'(i6,7e15.5)')iden,uMEosBeta%eos(1,iden),uMEosBeta%eos2(2,iden),uMEosBeta%eos2(3,iden),uMEosBeta%eos(4,iden)
       write(25,'(i6,7e15.5)')iden,uMEosBeta%eos(1,iden),uMEosBeta%eos(2,iden)/CONV_MeV_fm3_to_g_cm3,uMEosBeta%eos(3,iden)/CONV_MeV_fm3_to_dyn_cm2,&
            & uMEosBeta%eos2(3,iden),uMEosBeta%eos2(4,iden),uMEosBeta%eos(5,iden), &
            & (uMEosBeta%eos(2,iden)/CONV_MeV_fm3_to_g_cm3 + uMEosBeta%eos(3,iden)/CONV_MeV_fm3_to_dyn_cm2)/uMEosBeta%eos(1,iden)
       !
    enddo
    !
    write(*,*)'boundaries : ',iden_1,iden_2
    !  stop
    ! ******************************************************************
    ! calculate derivatives and
    ! save quantities at boundaries
    !
    nPoint  = iden_2 - iden_1   
    !
    ! density and energy at points 1 and 2
    ! 
    n1      = uMEosBeta%eos(1,iden_1)
    e1      = uMEosBeta%eos(5,iden_1)
    !
    n2   = uMEosBeta%eos(1,iden_2)
    e2   = uMEosBeta%eos(5,iden_2)
    !
    ! step to derivatives = step on density
    !
    hh1     = uMEosBeta%eos(1,iden_1) - uMEosBeta%eos(1,iden_1 - 1)
    hh2     = uMEosBeta%eos(1,iden_2) - uMEosBeta%eos(1,iden_2 - 1)
    !
    ! derivatives by finite difference. Error order = 4 for all
    !
    de1 = ( uMEosBeta%eos(5,iden_1-2) - 8._pr * uMEosBeta%eos(5,iden_1-1) &
         & + 8._pr * uMEosBeta%eos(5,iden_1+1) - uMEosBeta%eos(5,iden_1+2))/(12._pr * hh1)
    de2 = ( uMEosBeta%eos(5,iden_2-2) - 8._pr * uMEosBeta%eos(5,iden_2-1) &
         & + 8._pr * uMEosBeta%eos(5,iden_2+1) - uMEosBeta%eos(5,iden_2+2))/(12._pr * hh2)
    !
    !  de1 = uMEosBeta%eos2(3,iden_1)/n1**2
    !  de2 = uMEosBeta%eos2(3,iden_2)/n2**2

    write(*,*)'npoints  =',nPoint
    write(*,*)'n1 =',n1
    write(*,*)'n2 =',n2
    write(*,*)'1st derivative in 1 =',de1,de_dn(iden_1)
    write(*,*)'1st derivative in 2 =',de2,de_dn(iden_2)
    write(*,*)'press in 1 (crust)=',uMEosBeta%eos2(3,iden_1),de1*n1**2,de_dn(iden_1)*n1**2
    write(*,*)'press in 2 (core)=',uMEosBeta%eos2(3,iden_2),de2*n2**2,de_dn(iden_2)*n2**2
    stop
    !
    d2e1 = (- uMEosBeta%eos(5,iden_1-2) + 16._pr * uMEosBeta%eos(5,iden_1-1)        &
         & - 30._pr * uMEosBeta%eos(5,iden_1) + 16._pr * uMEosBeta%eos(5,iden_1+1) &
         & - uMEosBeta%eos(5,iden_1+2))/(12._pr * hh1**2) 
    d2e2 = (- uMEosBeta%eos(5,iden_2-2) + 16._pr * uMEosBeta%eos(5,iden_2-1)        &
         & - 30._pr * uMEosBeta%eos(5,iden_2) + 16._pr * uMEosBeta%eos(5,iden_2+1) &
         & - uMEosBeta%eos(5,iden_2+2))/(12._pr * hh2**2) 
    !
    d3e1 = ( uMEosBeta%eos(5,iden_1-3) - 8._pr * uMEosBeta%eos(5,iden_1-2)             &
         & + 13._pr * uMEosBeta%eos(5,iden_1-1) - 13._pr * uMEosBeta%eos(5,iden_1+1)  &
         & + 8._pr * uMEosBeta%eos(5,iden_1+2) - uMEosBeta%eos(5,iden_1+3))/(8._pr * hh1**3) 
    d3e2 = ( uMEosBeta%eos(5,iden_1-3) - 8._pr * uMEosBeta%eos(5,iden_1-2)             &
         & + 13._pr * uMEosBeta%eos(5,iden_1-1) - 13._pr * uMEosBeta%eos(5,iden_1+1)  &
         & + 8._pr * uMEosBeta%eos(5,iden_1+2) - uMEosBeta%eos(5,iden_1+3))/(8._pr * hh1**3)    
    ! 
    !de1     = de_dn(iden_1)
    !d2e1    = (-10._pr*uMEosBeta%eos(5,iden_1-5) + 61._pr * uMEosBeta%eos(5,iden_1-4)   &
    ! 		&  - 156._pr * uMEosBeta%eos(5,iden_1-3) + 214._pr * uMEosBeta%eos(5,iden_1-2) &
    !		&  -154._pr * uMEosBeta%eos(5,iden_1-1)  &
    !		&  + 45._pr * uMEosBeta%eos(5,iden_1))/(12._pr * hh1**2) 
    !		
    !  d3e1    = (3._pr * uMEosBeta%eos(5,iden_1-4) - 14._pr * uMEosBeta%eos(5,iden_1-3)  &
    !		&  + 24._pr * uMEosBeta%eos(5,iden_1-2) - 18._pr * uMEosBeta%eos(5,iden_1-1)&
    !		&  + 5._pr * uMEosBeta%eos(5,iden_1))/(2._pr * hh1**3) 
    !
    !de2  = de_dn(iden_2)
    !
    !d2e2 = (-10._pr*uMEosBeta%eos(5,iden_2-5) + 61._pr * uMEosBeta%eos(5,iden_2-4)   &
    !		&  - 156._pr * uMEosBeta%eos(5,iden_2-3) + 214._pr * uMEosBeta%eos(5,iden_2-2) &
    !		&  -154._pr * uMEosBeta%eos(5,iden_2-1)  &
    !		&  + 45._pr * uMEosBeta%eos(5,iden_2))/(12._pr * hh2**2)
    !
    !d3e2 = (3._pr * uMEosBeta%eos(5,iden_2-4) - 14._pr * uMEosBeta%eos(5,iden_2-3)  &
    !		&  + 24._pr * uMEosBeta%eos(5,iden_2-2) - 18._pr * uMEosBeta%eos(5,iden_2-1)&
    !		&  + 5._pr * uMEosBeta%eos(5,iden_2))/(2._pr * hh2**3) 
    ! ******************************************************************
    !
    !write(*,*)' # Quantities to spline : '
    !write(*,*)' npoints = ',nPoint
    !write(*,*)' space between densities'
    !write(*,*)' n2 - 1', uMEosBeta%eos(1,iden_2) - uMEosBeta%eos(1,iden_2 - 1)
    !write(*,*)' (n2 - 1) - (n2 - 2)', uMEosBeta%eos(1,iden_2-1) - uMEosBeta%eos(1,iden_2 - 2)
    !write(*,*)' (n2 - 2) - (n2 - 3)', uMEosBeta%eos(1,iden_2-2) - uMEosBeta%eos(1,iden_2 - 3)
    !write(*,*)' (n2 - 3) - (n2 - 4)', uMEosBeta%eos(1,iden_2-3) - uMEosBeta%eos(1,iden_2 - 4)
    !write(*,*)' (n2 - 4) - (n2 - 5)', uMEosBeta%eos(1,iden_2-4) - uMEosBeta%eos(1,iden_2 - 5)
    ! 
    write(26,*)' # Quantities to Spline  : '
    write(26,*)' # number of points on spline =',nPoint
    write(26,*)' # '
    write(26,*)' # decontinuity (1) : iden_1 =',iden_1
    write(26,*)' # decontinuity (1) : nb (fm^-3) =',n1
    write(26,*)' # decontinuity (1) : ener (MeV) =',e1
    write(26,*)' # decontinuity (1) : rho (s.u.) =',n1*CST_GMsun2c2*1.d39 *CST_mNi64g/CST_Msol
    write(26,*)' #'
    write(26,*)' # decontinuity (2) : iden_2 =',iden_2
    write(26,*)' # decontinuity (2) : nb (fm^-3) =',n2  
    write(26,*)' # decontinuity (2) : ener (MeV) =',e2  
    write(26,*)' # decontinuity (2) : rho (s.u.) =',n2*CST_GMsun2c2*1.d39 *CST_mNi64g/CST_Msol
    write(26,*)' #'
    ! write in file new EoS
    write(26,*)" # i,  n_B [fm^{-3}],  rho [MeV/fm^3],   p [MeV/fm^3], Gamma, vcs, e2a, h"
    !
    ! write on screen
    write(*,*)" # i,  n_B [fm^{-3}],  e2a [MeV], dedn, p_analytic [MeV/fm^3], p_fromNumDeriv [MeV/fm^3],"
    !
    do iden = 1, nDen
       !
       if(iden.lt.iden_1)then  
          write(26,'(i6,7e15.5)')iden,uMEosBeta%eos(1,iden),uMEosBeta%eos(2,iden)/CONV_MeV_fm3_to_g_cm3,uMEosBeta%eos(3,iden)/CONV_MeV_fm3_to_dyn_cm2,&
               & uMEosBeta%eos2(3,iden),uMEosBeta%eos2(4,iden),uMEosBeta%eos(5,iden), &
               & (uMEosBeta%eos(2,iden)/CONV_MeV_fm3_to_g_cm3 + uMEosBeta%eos(3,iden)/CONV_MeV_fm3_to_dyn_cm2)/uMEosBeta%eos(1,iden)

          write(*,'(i6,8e15.5)')iden,uMEosBeta%eos(1,iden),uMEosBeta%eos(5,iden),de_dn(iden), &
               & uMEosBeta%eos2(3,iden), de_dn(iden)*uMEosBeta%eos(1,iden)**2

       elseif(iden.gt.iden_2)then
          write(26,'(i6,7e15.5)')iden,uMEosBeta%eos(1,iden),uMEosBeta%eos(2,iden)/CONV_MeV_fm3_to_g_cm3,uMEosBeta%eos(3,iden)/CONV_MeV_fm3_to_dyn_cm2,&
               & uMEosBeta%eos2(3,iden),uMEosBeta%eos2(4,iden),uMEosBeta%eos(5,iden), &
               & (uMEosBeta%eos(2,iden)/CONV_MeV_fm3_to_g_cm3 + uMEosBeta%eos(3,iden)/CONV_MeV_fm3_to_dyn_cm2)/uMEosBeta%eos(1,iden)

          write(*,'(i6,8e15.5)')iden,uMEosBeta%eos(1,iden),uMEosBeta%eos(5,iden),de_dn(iden), &
               & uMEosBeta%eos2(3,iden), de_dn(iden)*uMEosBeta%eos(1,iden)**2

       else	
          !	 
          ! **************************
          !  build spline
          ! **************************
          !
          n = uMEosBeta%eos(1,iden)
          !
          h  = (n - n1 )/( n2 - n1 )
          dh = 1._pr / ( n2 - n1 )
          !
          a0 = e1
          a1 = (n2 - n1) * de1
          a2 = (n2 - n1)**2 * d2e1
          a3 = (n2 - n1)**3 * d3e1
          a4 = 35._pr * (e2 - e1) - (n2 - n1) * (15._pr*de2 + 20._pr*de1) &
               & + (n2 - n1)**2 * (CST_p52 * d2e2 - 10._pr*d2e1) &
               & + (n2 - n1)**3 * (- d3e2/6._pr - 4._pr*d3e1)
          a5 = 84._pr * (e1 - e2) + (n2 - n1) * (39._pr*de2 + 45._pr*de1) &
               & + (n2 - n1)**2 * (-7._pr * d2e2 + 20._pr*d2e1) &
               & + (n2 - n1)**3 * ( d3e2/2._pr + 6._pr*d3e1)
          a6 = 70._pr * (e2 - e1) + (n2 - n1) * (- 34._pr*de2 - 36._pr*de1) &
               & + (n2 - n1)**2 * (13._pr * d2e2/2._pr - 15._pr*d2e1) &
               & + (n2 - n1)**3 * (- d3e2/2._pr - 4._pr*d3e1)
          a7 = 20._pr * (e1 - e2) + (n2 - n1) * (10._pr*de2 + 10._pr*de1) &
               & + (n2 - n1)**2 * (-2._pr * d2e2 + 4._pr*d2e1) &
               & + (n2 - n1)**3 * (d3e2/6._pr + d3e1)
          ! 
          ! define new energy and derivatives
          eSpl = a0 + a1 * h + a2 * h**2 + a3 * h**3 + a4 * h**4 + a5 * h**5 + a6 * h**6 + a7 * h**7
          !
          de_dnSpl = (a1 + 2._pr * a2 * h + 3._pr * a3 * h**2 + 4._pr * a4 * h**3 &
               & + 5._pr * a5 * h**4 + 6._pr * a6 * h**5 + 7._pr * a7 * h**6) * dh
          !
          d2e_dnSpl = (2._pr * a2 + 6._pr * a3 * h + 12._pr * a4 * h**2 &
               & + 20._pr * a5 * h**3 + 30._pr * a6 * h**4 + 41._pr * a7 * h**5 ) * dh**2
          !
          ! define new pressure and derivative
          PSpl = de_dnSpl * n**2
          !
          dP_dnSpl = 2._pr * n * de_dnSpl + d2e_dnSpl * n**2
          !
          ! **********************************************
          !   defines new enthalpy, gamma and sound speed
          ! **********************************************
          !
          gammaSpl = n * dP_dnSpl/PSpl
          !
          EnthSpl = eSpl + CST_mnuc2 + PSpl / n   	
          !    
          vcsSpl = dP_dnSpl / EnthSpl
          !
          write(*,*)'iden = ',iden
          write(*,*)'n =',n
          write(*,*)'h =',h
          write(*,*)'e =',eSpl
          write(*,*)'enth =',EnthSpl
          write(*,*)'press =',PSpl
          write(*,*)'gamma =',gammaSpl
          write(*,*)'vsc =',vcsSpl
          write(*,*)
          ! 
          write(26,'(i6,7e15.5)')iden,uMEosBeta%eos(1,iden),uMEosBeta%eos(2,iden)/CONV_MeV_fm3_to_g_cm3,PSpl,&
               & gammaSpl,sqrt(vcsSpl),eSpl,EnthSpl
          !      
          !write(*,'(i6,7e15.5,3a10)')iden,uMEosBeta%eos(1,iden),eSpl,de_dnSpl,PSpl,gammaSpl,dGamma_dn(iden),de_dnSpl*n**2,'<<< spl <<<'
          write(*,'(i6,5e15.5,3a10)')iden,uMEosBeta%eos(1,iden),eSpl,de_dnSpl,PSpl,de_dnSpl*n**2,'<<< spl <<<'
          !
          uMEosBeta%eos(3,iden) = PSpl*CONV_MeV_fm3_to_dyn_cm2
          uMEosBeta%eos(4,iden) = vcsSpl
          !
          ! write type object to Omni EoS
          !
          uMEosBeta%eos2(1,iden)  = uMEosBeta%eos(1,iden)   ! nb
          uMEosBeta%eos2(2,iden)  = (eSpl + CST_BENi64c2) !/CST_mNi64c2 !mattot%rho_b
          uMEosBeta%eos2(3,iden)  = PSpl
          uMEosBeta%eos2(4,iden)  = uMEosBeta%eos(1,iden)*CST_mNi64g*1.d39*CST_GMsun2c2/CST_Msol  ! rho in su
          !
       endif
       !
    enddo
    !  
    ! do id = 1, nDen

    !       uMEosBeta%eosSu(1,id)  = uMEosBeta%eos(1,id)*CST_GMsun2c2*1.d39 *CST_mNi64g/CST_Msol ! rho in solar units
    !       uMEosBeta%eosSu(2,id)  = (intEner(id) + CST_mnc2 - CST_mNi64c2) /CST_mNi64c2 !mattot%rho_b
    !       !o_uMEosUM%eos2(3,id)  = mattot%pre_b
    !        uMEosBeta%eosSu(3,id)  = 0._pr
    !        if (id.ne.1) uMEosBeta%eosSu(3,id) = (log(uMEosBeta%eos(3,id)/CONV_MeV_fm3_to_dyn_cm2) - log(uMEosBeta%eos(3,id-1)/CONV_MeV_fm3_to_dyn_cm2)) & 
    !            & / (log(uMEosBeta%eos(1,id)*CST_mNi64c2) - log(uMEosBeta%eos(1,id-1)*CST_mNi64c2))
    !        uMEosBeta%eosSu(4,id)  = 0._pr
    !        if (id.ne.1) uMEosBeta%eosSu(4,id) = sqrt((uMEosBeta%eos(3,id)/CONV_MeV_fm3_to_dyn_cm2 - uMEosBeta%eos(3,id-1)/CONV_MeV_fm3_to_dyn_cm2) & 
    !            & / (uMEosBeta%eos(3,id)/CONV_MeV_fm3_to_g_cm3 - uMEosBeta%eos(3,id-1)/CONV_MeV_fm3_to_g_cm3))  
    !       write(*,'(i6,5e15.5)')ID,uMEosBeta%eosSu(:,id)
    !      write(*,'(i6,5e15.5)')ID,uMEosBeta%eos(1,id),uMEosBeta%eos2(:,id)
    ! write(35,'(i6,5e15.5)')ID,uMEosBeta%eos2(:,id)
    ! enddo      
    STOP
    close(25)
    close(26)
    !
    ! ------------------------
    ! END spline 7th order routine
    ! ------------------------ 
    !
  end subroutine neutronStar_spline7order

  !-----------------------------------------------------------------------
  subroutine neutronStar_create_outputArray(nBvec, nDen, uMeos, nBvecOut, nDenOut, aOut,idripOut, iccOut)

    use spl;
    !
    ! ------------------------
    ! START CONVERT EOS TO NEW MESH IN DENSITITY
    ! ------------------------ 
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    !   INPUT VARIABLES
    ! ---------------------
    !
    integer,                                intent(in) :: nDen
    real (kind=pr), dimension(nDen),        intent(in) :: nBVec
    TYPE (neutronStar_UnifiedEoS) ,         intent(in) :: uMeos
    integer,                                intent(in) :: nDenOut
    real (kind=pr), dimension(nDenOut),     intent(in) :: nBvecOut
    !
    ! ---------------------
    !   OUTPUT VARIABLES
    ! ---------------------
    !
    real (kind=pr), dimension(nDenOut,neutronStar_nOutArray),     intent(out) :: aOut
    integer,                                                      intent(out) :: idripOut, iccOut

    ! 
    ! ---------------------
    !   LOCAL VARIABLES 
    ! --------------------- 
    ! 
    TYPE (neutronStar_eos_outputs)             :: nseos
    character (len=3) :: FSmodel
    !	
    integer        :: inEosSize, i_ns, inCrustSize
    integer        :: idMin, idCC, idMax, iMax, iCrustMax
    integer        :: id, NPOINTLOG, i 
    integer        :: nCrust
    real (kind=pr) :: Ye, Ymuon
    real (kind=pr) :: den, den_step_log, den_step_lin
    real (kind=pr) :: inputDen
    real (kind=pr), dimension(:), allocatable   :: help, au  
    real (kind=pr), dimension(:), allocatable   :: helpCrust, auCrust  
    real (kind=pr), dimension(:,:), allocatable :: eosArrayLog, crustArrayLog
    real (kind=pr), dimension(:,:), allocatable :: aOutLog, aOutLogCrust
    !
    ! ---------------------
    ! START ROUTINE 
    ! --------------------- 
    !
    if (lverb_ns) write(*,*) 
    if (lverb_ns) write(*,*) " Enter  neutronStar_create_outputArray routine"
    if (lverb_ns) write(*,*) 
    ! Build the mesh in density
    ! 
    ! change min and max density the one impose by the user in nBvecOut
    ! save id crust-core transition 
    do id = 1,uMEos%ndata
       !
       if (uMEos%eos(1,id).lt.nBvecOut(1) ) then
          idMin = id- 1
          !exit
       endif
       !
       if (uMEos%eos(1,id).lt.uMEos%nb_cc ) then
          idCC = id
          !exit
       endif
       !
       if (uMEos%eos(1,id).gt.nBvecOut(nDenOut) ) then
          idMax = id 
          exit
       endif
       !    
    enddo
    !      
    inCrustSize = idCC - idMin 
    inEosSize   = idMax - idMin    !   
    if (lverb_ns)  write(*,*)'id min       =',idMin
    if (lverb_ns)  write(*,*)'id cc        =',idCC
    if (lverb_ns)  write(*,*)'uMEos%nb_cc  =',uMEos%nb_cc
    if (lverb_ns)  write(*,*)'id max       =',idMax
    if (lverb_ns)  write(*,*)'inCrustSize  =',inCrustSize
    if (lverb_ns)  write(*,*)'inEosSize    =',inEosSize
    !
    ! update original mesh to new boundaries
    ! 
    allocate(crustArrayLog(inCrustSize,20))
    !
    ! array crust
    ! do i_ns = idMin, iCrustMax
    i = 0
    do i_ns = 1, idCC
       !
       if (i_ns.gt.idMin) then
          ! 
          i = i + 1 
          ! save crust
          ! quantities that can be negative don't let in log, neither A, Z 
          ! n_gas can't be in log since it is zero at the outercrust
          ! 
          crustArrayLog(i,1)  =  log10( uMEos%eos(1,i_ns) )
          crustArrayLog(i,2)  =   uMEos%crust(1,i_ns)   		 ! Acl
          crustArrayLog(i,3)  =  log10( uMEos%crust(2,i_ns) )    ! ncl (fm-3)
          crustArrayLog(i,4)  =  log10( uMEos%crust(3,i_ns) )    ! Ye
          crustArrayLog(i,5)  =  ( uMEos%crust(4,i_ns) )    ! n_gas (fm-3)
          crustArrayLog(i,6)  =   uMEos%crust(5,i_ns)    ! Zcl
          crustArrayLog(i,7)  =   uMEos%crust(6,i_ns)    ! Icl
          crustArrayLog(i,8)  =   uMEos%crust(7,i_ns)    ! e2a_crust (MeV)
          crustArrayLog(i,9)  =   uMEos%crust(8,i_ns)    ! e2a_cl (MeV)
          crustArrayLog(i,10) =   uMEos%crust(9,i_ns)    ! e2a_bulk_cl (MeV)
          crustArrayLog(i,11) =   uMEos%crust(10,i_ns)   ! e2a_coul (MeV)
          crustArrayLog(i,12) =   uMEos%crust(11,i_ns)   ! e2a_surf (MeV)
          crustArrayLog(i,13) =   uMEos%crust(12,i_ns)   ! e2a_curv (MeV)
          crustArrayLog(i,14) =   uMEos%crust(13,i_ns)   ! e2a_gas (MeV)
          crustArrayLog(i,15) = log10(  uMEos%crust(14,i_ns) )   ! V_WS   (fm^3)
          crustArrayLog(i,16) =   uMEos%crust(15,i_ns)   ! mu_n_cl (MeV)
          crustArrayLog(i,17) =   uMEos%crust(16,i_ns)   ! mu_p_cl (MeV)
          crustArrayLog(i,18) = log10(  uMEos%crust(17,i_ns) )   ! volume fraction: u=Vcl/Vcell
          crustArrayLog(i,19) =   uMEos%crust(18,i_ns)   !  mu_isol_n (MeV)
          crustArrayLog(i,20) =   uMEos%crust(19,i_ns)   !  mu_isol_p (MeV)
          !
       endif
       !    
    enddo
    !
    !
    allocate(eosArrayLog(inEosSize,5))
    !	
    ! FOR EOS, all NS
    i = 0
    do i_ns = 1, idMax
       !
       if (i_ns.gt.idMin) then
          ! save eos
          i = i + 1 
          eosArrayLog(i,1)  =  log10( uMEos%eos(1,i_ns) )   ! nb (fm-3)
          eosArrayLog(i,2)  =  log10( uMEos%eos(2,i_ns) )   ! rho(g/cm3)
          eosArrayLog(i,3)  =  log10( uMEos%eos(3,i_ns) )   ! p (dyn/cm2)
          eosArrayLog(i,4)  =  ( uMEos%eos(4,i_ns) )   ! sound speed: vsc^2 = dPress/dRho
          eosArrayLog(i,5)  =  ( uMEos%eos(5,i_ns) )   ! enthalpy (MeV)
          !
       endif
       !    
    enddo
    !
    !
    if (lverb_ns) write(*,*)
    if (lverb_ns) write(*,*)'den min  =',10**eosArrayLog(1,1) 
    if (lverb_ns) write(*,*)'den cc   =',10**eosArrayLog(inCrustSize,1) 
    if (lverb_ns) write(*,*)'den max  =',10**eosArrayLog(inEosSize,1) 
    if (lverb_ns) write(*,*)
    if (lverb_ns) write(*,*)'ncl  min  =',10**crustArrayLog(1,3)  
    if (lverb_ns) write(*,*)'ncl  max  =',10**crustArrayLog(inEosSize,3)  
    if (lverb_ns) write(*,*)
    if (lverb_ns) write(*,*)'Zcl  min  =',crustArrayLog(1,6) 
    if (lverb_ns) write(*,*)'Zcl  max  =',crustArrayLog(inEosSize,6) 
    !
    if (lverb_ns)  write(*,*)'Old den        : min, max, nDen =',uMEos%eos(1,1),uMEos%eos(1,uMEos%ndata),uMEos%ndata
    if (lverb_ns)  write(*,*)'Old den updated: min, max, nDen =',10**eosArrayLog(1,1),10**eosArrayLog(inEosSize,1),inEosSize
    if (lverb_ns)  write(*,*)'new den        : min, max, nDen =',nBvecOut(1),nBvecOut(nDenOut),nDenOut
    !
    
    ! define auxilary arrays for crust
    !

    allocate(helpCrust(inCrustSize)); allocate(auCrust(inCrustSize));
    allocate(help(inEosSize)); allocate(au(inEosSize));
    !
    allocate(aOutLog(nDenOut,5))
    !
    do i = 1, nDenOut
       !
       if (nBvecOut(i).le.uMEos%nb_drip) then
          idripOut = i     
          !exit
       endif
       !
       if(nBvecOut(i).le.uMEos%nb_cc) then
          nCrust = i
          iccOut = i
       endif
       !
    enddo
    !
    allocate(aOutLogCrust(nCrust,20))
    ! convert from old mesh to new mesh
    !
    ! write new mesh of density in log
    do i = 1, nDenOut
       !
       aOutLog(i,1) = log10( nBvecOut(i) )
       !
       if(nBvecOut(i).le.uMEos%nb_cc) then
          aOutLogCrust(i,1) = log10( nBvecOut(i) )
       endif
       !
    enddo
    !
    if (lverb_ns)  write(*,*) 'nDenOut =',nDenOut
    if (lverb_ns)  write(*,*) 'nCrustOut =',nCrust
    !
    ! eos
    !
    call spls3(eosArrayLog(:,1),eosArrayLog(:,2),inEosSize,aOutLog(:,1),aOutLog(:,2),nDenOut,help,au,1,0)
    call spls3(eosArrayLog(:,1),eosArrayLog(:,3),inEosSize,aOutLog(:,1),aOutLog(:,3),nDenOut,help,au,1,0)
    call spls3(eosArrayLog(:,1),eosArrayLog(:,4),inEosSize,aOutLog(:,1),aOutLog(:,4),nDenOut,help,au,1,0)
    call spls3(eosArrayLog(:,1),eosArrayLog(:,5),inEosSize,aOutLog(:,1),aOutLog(:,5),nDenOut,help,au,1,0)
    !
    ! crust
    !
    call spls3(crustArrayLog(:,1),crustArrayLog(:,2),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,2),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,3),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,3),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,4),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,4),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,5),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,5),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,6),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,6),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,7),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,7),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,8),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,8),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,9),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,9),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,10),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,10),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,11),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,11),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,12),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,12),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,13),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,13),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,14),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,14),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,15),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,15),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,16),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,16),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,17),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,17),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,18),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,18),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,19),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,19),nCrust,helpCrust,auCrust,1,0)
    call spls3(crustArrayLog(:,1),crustArrayLog(:,20),inCrustSize,aOutLogCrust(:,1),aOutLogCrust(:,20),nCrust,helpCrust,auCrust,1,0)
    !
    ! create final output
    !
    do i = 1, nDenOut
       !
       aOut(i,1) = 10**aOutLog(i,1)
       aOut(i,2) = 10**aOutLog(i,2)
       aOut(i,3) = 10**aOutLog(i,3)
       aOut(i,4) = aOutLog(i,4)
       aOut(i,5) = aOutLog(i,5)
       aOut(i,6) = aOutLogCrust(i,2)
       aOut(i,7) = 10**aOutLogCrust(i,3)
       aOut(i,8) = 10**aOutLogCrust(i,4)
       ! free neutrons just after the drip
       if(i.le.idripOut)then
          aOut(i,9) = 0._pr
       else
          aOut(i,9) = aOutLogCrust(i,5)
       endif
       aOut(i,10) = aOutLogCrust(i,6)
       aOut(i,11) = aOutLogCrust(i,7)
       aOut(i,12) = aOutLogCrust(i,8)
       aOut(i,13) = aOutLogCrust(i,9)
       aOut(i,14) = aOutLogCrust(i,10)
       aOut(i,15) = aOutLogCrust(i,11)
       aOut(i,16) = aOutLogCrust(i,12)
       aOut(i,17) = aOutLogCrust(i,13)
       aOut(i,18) = aOutLogCrust(i,14)
       aOut(i,19) = 10**aOutLogCrust(i,15)
       aOut(i,20) = aOutLogCrust(i,16)
       aOut(i,21) = aOutLogCrust(i,17)
       aOut(i,22) = 10**aOutLogCrust(i,18)
       aOut(i,23) = aOutLogCrust(i,19)
       aOut(i,24) = aOutLogCrust(i,20)
       ! 

       ! complete crust with 0
       if(i.gt.nCrust)then
          !
          do id = 6, 24
             aOut(i,id) = 0.0
          enddo
          !
       endif
       !

       if (lverb_ns)  write(*,*)'new den       =',aOut(i,1)
       if (lverb_ns)  write(*,*)
       if (lverb_ns)  write(*,*)'new rho       =',aOut(i,2)/CONV_MeV_fm3_to_g_cm3
       if (lverb_ns)  write(*,*)'new pre       =',aOut(i,3)/CONV_MeV_fm3_to_dyn_cm2
       if (lverb_ns)  write(*,*)'new vsc       =',aOut(i,4)
       if (lverb_ns)  write(*,*)
       if (lverb_ns) write(*,*)'new n_ng      =',aOut(i,9)
       if (lverb_ns)  write(*,*)'new ncl       =',aOut(i,7)
       if (lverb_ns)  write(*,*)'new Zcl       =',aOut(i,10)
       if (lverb_ns)  write(*,*)'new e2a_crust =',aOut(i,12)
       if (lverb_ns)  write(*,*)'   ------------------------------------'
       !
    enddo
    !
    ! save final output
    !
    !    deallocate(eosArray)
    deallocate(eosArrayLog)
    deallocate(crustArrayLog)
    deallocate(aOutLog)
    deallocate(aOutLogCrust)
    deallocate(help,au) 
    deallocate(helpCrust,auCrust) 
    !  
    if (lverb_ns)  write(*,*) 'drip =',idripOut,uMEos%nb_drip,nBvecOut(idripOut),nBvecOut(idripOut+1)
    if (lverb_ns)  write(*,*) 'cc =',iccOut,uMEos%nb_cc,nBvecOut(iccOut),nBvecOut(iccOut+1)
    !
    
    if (lverb_ns) write(*,*) 
    if (lverb_ns) write(*,*) " End  neutronStar_create_outputArray routine"
    if (lverb_ns) write(*,*) 
    ! ------------------------
    ! END CONVERT EOS TO OUTPUT MESH
    ! ------------------------ 
    !
  end subroutine neutronStar_create_outputArray

  !-----------------------------------------------------------------------
  subroutine neutronStar_write_EOS_tovSolver(aFsParam,fname,force,ns_massRef,uMEos)

    use spl;
    !
    ! ------------------------
    ! START CONVERT EOS TO TOV SOLVER
    ! ------------------------ 
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    real (kind=pr), dimension(3),      intent(in) :: ns_massRef
    integer, dimension(3),             intent(in) :: aFsParam
    type (common_outfname), 			 intent(in)	:: fname
    character (len=common_length_5), intent(in) :: force
    TYPE (neutronStar_UnifiedEoS) ,	 intent(in) :: uMeos
    !
    ! ---------------------
    ! LOCAL VARIABLES 
    ! --------------------- 
    TYPE (neutronStar_eos_outputs)             :: nseos
    character (len=3) :: FSmodel
    !	
    integer        :: id, NPOINTLOG, i  
    real (kind=pr) :: Ye, Ymuon
    real (kind=pr) :: den, den_step_log, den_step_lin
    !real (kind=pr), dimension(1) :: den, denLog
    !real (kind=pr), dimension(1) :: res_den, res_rho, res_pre, res_mu_n, res_cs2
    !real (kind=pr), dimension(1) :: res_denLog, res_rhoLog, res_preLog, res_mu_nLog
    real (kind=pr), dimension(:), allocatable :: help, au  
    !
    ! ---------------------
    ! START ROUTINE 
    ! --------------------- 
    !
    if(aFsParam(1).eq.1)then
       FSmodel = "FS1"
    elseif(aFsParam(1).eq.2)then
       FSmodel = "FS2"
    elseif(aFsParam(1).eq.3)then
       FSmodel = "FS3"
    elseif(aFsParam(1).eq.4)then
       FSmodel = "FS4"
    else
       write(*,*)'crust model not defined'		
       FSmodel = "FS0"
    endif
    !
    open(unit=70,file=adjustl(trim(fname%fullTOV)//"-EOS-"//trim(force)//"-"//trim(FSmodel)//"-ETOT.dat"),status="unknown")
    open(unit=72,file=adjustl(trim(fname%fullTOV)//"-EOS-"//trim(force)//"-"//trim(FSmodel)//".dat"),status="unknown")
    ! 
    ! Build the mesh in density
    !
    NPOINTLOG = 700
    den_step_log = ( log10(uMEos%nb_pasta) - log10(uMEos%eos(1,1)) ) /(NPOINTLOG-1)
    den_step_lin  = 0.01
    !
    nseos%ndata = NPOINTLOG + (uMEos%eos(1,uMEos%ndata)-uMEos%nb_pasta)/den_step_lin
    !
    ! store number of data points 
    !	
    do id = 1, NPOINTLOG
       nseos%EosLog(1,id) = log10(uMEos%eos(1,1)) + (id - 1)*den_step_log
       !     nseos%EosLog(1,id) = 10**( log10(uMEos%eos(1,1)) + (id - 1)*den_step_log)	
    enddo
    !
    do id = NPOINTLOG + 1, nseos%ndata
       den = uMEos%nb_pasta + den_step_lin*( id - NPOINTLOG )
       nseos%EosLog(1,id) = log10( den )
       !     write(*,*)id,nseos%ndata,10**nseos%EosLog(1,id)
    enddo
    !
    ! define auxilary arrays
    !allocate(help(nseos%ndata)); allocate(au(nseos%ndata));
    allocate(help(uMeos%ndata)); allocate(au(uMeos%ndata));
    !
    ! convert from old mesh to new mesh
    !
    call spls3(uMeos%eosLog(1,:),uMeos%eosLog(2,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(2,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosLog(1,:),uMeos%eosLog(3,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(3,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosLog(1,:),uMeos%eosLog(4,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(4,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosLog(1,:),uMeos%eosLog(5,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(5,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosLog(1,:),uMeos%eosComposeLog(9,:),uMeos%ndata,nseos%EosLog(1,:),nseos%eosComposeLog(9,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosLog(1,:),uMeos%eosComposeLog(10,:),uMeos%ndata,nseos%EosLog(1,:),nseos%eosComposeLog(10,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosLog(1,:),uMeos%eosComposeLog(15,:),uMeos%ndata,nseos%eosLog(1,:),nseos%eosComposeLog(15,:),nseos%ndata,help,au,1,0)
    !
    ! determine the new i_cc
    !
    do id = 2, nseos%ndata
       !
       if (10**nseos%EosLog(2,id).le.uMEos%rho_drip ) then
          nseos%i_drip = id 
       else

       end if
       !
       if (10**nseos%EosLog(1,id).le.uMEos%nb_cc) then
          nseos%i_cc = id
       else
          exit
       end if
    enddo
    !
    nseos%rho_drip = 10**nseos%EosLog(2,nseos%i_drip) 
    nseos%rho_cc   = 10**nseos%EosLog(2,nseos%i_cc)  
    nseos%rho_max  = 10**nseos%EosLog(2,nseos%ndata)
    nseos%denb_max = 10**nseos%EosLog(1,nseos%ndata)
    !
    ! output to TOV SOLVER
    write(70,*)"# calculated by: Guilherme Grams - 2022 "
    write(70,*)"# rho_min [g/cm^3], rho_drip [g/cm^3],  rho_cc [g/cm^3]"
    write(70,*)10**nseos%EosLog(2,1), nseos%rho_drip,nseos%rho_cc 
    write(70,*)"# model = "//trim(fname%name)//", force = "//trim(force)//", crust = "//trim(FSmodel)
    write(70,*)"# reference nuc (A,Z): ",int(ns_massRef(2)),int(ns_massRef(3))," mass ref (MeV)= ",CST_mnc2-ns_massRef(1)," BE (MeV)= ",ns_massRef(1)
    write(70,*)"# i,  n_B [fm^{-3}],  rho [g/cm^3],   p [dyn/cm^2],   vsc2,    Ye,    Ymuon"
    !
   ! output to Cesar Vasquez SOLVER
    write(72,*)"# calculated in October 2024 "
    write(72,*)"# model = "//trim(fname%name)//", force = "//trim(force)//", crust = "//trim(FSmodel)
    write(72,*)"# based on EOS GMSR. Ref paper: G.Grams et al EPJA (2022) 58:56. https://doi.org/10.1140/epja/s10050-022-00706-w "
!    write(72,*)"# no modification in Ksym. Ksym original H2 "
!    write(72,*)"# modification in Ksym. Ksym = -200.0 MeV "
    write(72,*)"# n_B = baryon density "
    write(72,*)"# rho = total (bar + lept in beta-eq) energy density,   p = total pressure"
    !write(72,*)"# vcs = speed of sound"
    !write(72,*)"# n_B [fm^{-3}],  rho [fm-4],   p [fm-4] , vsc "
    write(72,*)"# n_B [fm^{-3}],  energy [MeV/fm^3],   p [MeV/fm^3]  "
    !
    do i = 1, nseos%ndata
       !
       ! muons 
       if(10**nseos%eosComposeLog(10,i).gt.2.e-9)then
          Ymuon = 10**nseos%eosComposeLog(10,i)
       else
          Ymuon = 0._pr
       endif
       ! Yelectrons and Yprotons goes to zero and Yneutrons = 1 if esym < 0
       if(nseos%eosComposeLog(14,i).le.0.0_pr)then
          Ye = 0._pr
       else
          Ye = 10**nseos%eosComposeLog(9,i)
       endif
       !
       write(70,'(i6,7e15.5)')i,10**nseos%eosLog(1,i),10**nseos%eosLog(2,i),10**nseos%eosLog(3,i),nseos%eosLog(4,i), &
            & Ye, Ymuon
       !write(*,'(i6,7e15.5)')i,10**nseos%eosLog(1,i),10**nseos%eosLog(2,i),10**nseos%eosLog(3,i),nseos%eosLog(4,i), &
       !	& Ye, Ymuon
       !if(nseos%eosLog(4,i).lt.5.0)then
       if(10**nseos%eosLog(2,i).lt.nseos%rho_cc)then
			write(72,'(4d15.5)')10**nseos%eosLog(1,i),10**nseos%eosLog(2,i)/CONV_MeV_fm3_to_g_cm3,10**nseos%eosLog(3,i)/CONV_MeV_fm3_to_dyn_cm2
			!write(72,'(4d15.5)')10**nseos%eosLog(1,i),10**nseos%eosLog(2,i)*CONV_g_cm3_to_fm4,10**nseos%eosLog(3,i)*CONV_dyn_cm2_to_fm4,nseos%eosLog(4,i)
			!write(*,'(4d15.5)')10**nseos%eosLog(1,i),10**nseos%eosLog(2,i)*CONV_g_cm3_to_fm4,10**nseos%eosLog(3,i)*CONV_dyn_cm2_to_fm4,nseos%eosLog(4,i)
			write(*,'(4d15.5)')10**nseos%eosLog(1,i),10**nseos%eosLog(2,i)/CONV_MeV_fm3_to_g_cm3,10**nseos%eosLog(3,i)/CONV_MeV_fm3_to_dyn_cm2
		else
			write(*,*)'causality prob'
		endif       !
		       !
    enddo

    !
    if (lverb_ns) write(*,*)    
    if (lverb_ns) write(*,*)'# quantities to TOV SOLVER file:'    
    if (lverb_ns) write(*,*)'# ndata                    = ', nseos%ndata
    if (lverb_ns) write(*,*)'# rho_drip                 = ', nseos%rho_drip 
    if (lverb_ns) write(*,*)'# rho_cc    (crust-core)   = ', nseos%rho_cc  
    if (lverb_ns) write(*,*)'# n_cc      (crust-core)   = ', 10**nseos%EosLog(1,nseos%i_cc)   
    if (lverb_ns) write(*,*)'# i_cc                     = ', nseos%i_cc
    if (lverb_ns) write(*,*)'# denb_max                 = ', nseos%denb_max
    if (lverb_ns) write(*,*)'# rho_max                  = ', nseos%rho_max
    if (lverb_ns) write(*,*)'# vsc2_max                 = ', nseos%eosLog(4,nseos%ndata)
    !
    deallocate(help,au) 
    !  
    close(70)
    close(72)
    !
    ! ------------------------
    ! END CONVERT EOS TO TOV SOLVER FORMAT
    ! ------------------------ 
    !
  end subroutine neutronStar_write_EOS_tovSolver

  !-----------------------------------------------------------------------

  !-----------------------------------------------------------------------

  subroutine neutronStar_write_EOS_Lorene(aFsParam,fname,force,ns_massRef,uMEos)

    use spl;
    !
    ! ------------------------
    ! START CONVERT EOS LORENE FORMAT
    ! ------------------------ 
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    integer, dimension(3),             intent(in) :: aFsParam
    real (kind=pr), dimension(3),      intent(in) :: ns_massRef
    type (common_outfname),            intent(in) :: fname
    character (len=common_length_5),   intent(in) :: force
    TYPE (neutronStar_UnifiedEoS) ,    intent(in) :: uMeos
    !
    ! ---------------------
    ! LOCAL VARIABLES 
    ! --------------------- 
    TYPE (neutronStar_eos_outputs)    :: nseos
    character (len=3) :: FSmodel
    !	
    integer        :: id, NPOINTLOG, i  
    real (kind=pr) :: den, den_step_log, den_step_lin
    !real (kind=pr), dimension(1) :: den, denLog
    !real (kind=pr), dimension(1) :: res_den, res_rho, res_pre, res_mu_n, res_cs2
    !real (kind=pr), dimension(1) :: res_denLog, res_rhoLog, res_preLog, res_mu_nLog
    real (kind=pr), dimension(:), allocatable :: help, au  
    !
    ! ---------------------
    ! START ROUTINE 
    ! --------------------- 
    !
    if(aFsParam(1).eq.1)then
       FSmodel = "FS1"
    elseif(aFsParam(1).eq.2)then
       FSmodel = "FS2"
    elseif(aFsParam(1).eq.3)then
       FSmodel = "FS3"
    elseif(aFsParam(1).eq.4)then
       FSmodel = "FS4"
    else
       write(*,*)'crust model not defined'		
       FSmodel = "FS0"
    endif
    !
    !  open(unit=70,file= "../res-v0.10/neutronStar/EoS-Lorene-SLy4MM-cutPT_mNi64.dat",status="unknown")
    open(unit=70,file=adjustl(trim(fname%fullLORENE)//"-EOS-"//trim(force)//"-"//trim(FSmodel)//".dat"),status="unknown")
    ! 
    ! Build the mesh in density
    !
    NPOINTLOG = 100
    den_step_log = ( log10(uMEos%nb_pasta) - log10(uMEos%eos(1,1)) ) /(NPOINTLOG-1)
    den_step_lin  = 0.01
    !
    nseos%ndata = NPOINTLOG + (uMEos%eos(1,uMEos%ndata)-uMEos%nb_pasta)/den_step_lin
    !
    ! store number of data points 
    !	
    do id = 1, NPOINTLOG
       nseos%EosLog(1,id) = log10(uMEos%eos(1,1)) + (id - 1)*den_step_log
       !     nseos%EosLog(1,id) = 10**( log10(uMEos%eos(1,1)) + (id - 1)*den_step_log)	
    enddo
    do id = NPOINTLOG + 1, nseos%ndata
       den = uMEos%nb_pasta + den_step_lin*( id - NPOINTLOG )
       nseos%EosLog(1,id) = log10( den )
       !     write(*,*)id,nseos%ndata,10**nseos%EosLog(1,id)
    enddo
    !  stop
    !
    ! define auxilary arrays
    !allocate(help(nseos%ndata)); allocate(au(nseos%ndata));
    allocate(help(uMeos%ndata)); allocate(au(uMeos%ndata));
    !
    ! convert from old mesh to new mesh
    !
    call spls3(uMeos%eosLog(1,:),uMeos%eosLog(2,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(2,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosLog(1,:),uMeos%eosLog(3,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(3,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosLog(1,:),uMeos%eosLog(4,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(4,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosLog(1,:),uMeos%eosLog(5,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(5,:),nseos%ndata,help,au,1,0)
    !
    ! determine the new i_cc
    !
    do id = 2, nseos%ndata
       !
       if (10**nseos%EosLog(2,id).le.uMEos%rho_drip ) then
          nseos%i_drip = id 
       else

       end if
       !
       if (10**nseos%EosLog(1,id).le.uMEos%nb_cc) then
          nseos%i_cc = id
       else
          exit
       end if
    enddo
    !
    ! output to LORENE
    write(70,*)"# model = "//trim(fname%name)//", force ="//trim(force)//", crust ="//trim(FSmodel)
    write(70,*)"# reference nuc (A,Z): ",int(ns_massRef(2)),int(ns_massRef(3))," mass ref (MeV)= ",CST_mnc2-ns_massRef(1)," BE (MeV)= ",ns_massRef(1)
    do i=3,9
       if(i.ne.6.and.i.ne.8)write(70,*)"#"
       if(i.eq.6)write(70,*)nseos%ndata
       if(i.eq.8)write(70,*)"# i,  n_B [fm^{-3}],  rho [g/cm^3],   p [dyn/cm^2]"
    enddo
    !
    do i = 1, nseos%ndata
       !
       write(70,'(i6,5e15.5)')i,10**nseos%eosLog(1,i),10**nseos%eosLog(2,i),10**nseos%eosLog(3,i)
       !write(70,'(i6,4d15.5)')i,crust_eos%eosLog(1,iden),crust_eos%eosLog(2,iden),crust_eos%eosLog(3,iden)
       !
    enddo
    nseos%rho_cc   = uMeos%rho_cc
    nseos%rho_drip = uMeos%rho_drip 
    nseos%rho_max  = 10**nseos%EosLog(2,nseos%ndata)
    nseos%denb_max = 10**nseos%EosLog(1,nseos%ndata)
    !
    if (lverb_ns) write(*,*)'# quantities to Lorene EOS file:'    
    if (lverb_ns) write(*,*)'# ndata                    = ', nseos%ndata
    if (lverb_ns) write(*,*)'# rho_cc    (crust-core)   = ', nseos%rho_cc    
    if (lverb_ns) write(*,*)'# n_cc      (crust-core)   = ', 10**nseos%EosLog(1,nseos%i_cc)   
    if (lverb_ns) write(*,*)'# i_cc                     = ', nseos%i_cc
    if (lverb_ns) write(*,*)'# denb_max                 = ', nseos%denb_max
    if (lverb_ns) write(*,*)'# rho_max                  = ', nseos%rho_max
    !
    deallocate(help,au) 
    !  
    close(70)
    !
    ! ------------------------
    ! END CONVERT EOS LORENE FORMAT
    ! ------------------------ 
    !
  end subroutine neutronStar_write_EOS_Lorene

  !------------------------------------------
  !-----------------------------------------------------------------------

  subroutine neutronStar_write_EOS_Compose(aFsParam,fname,force,uMEos)

    use spl;

    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    integer, dimension(3),            intent(in) :: aFsParam
    type (common_outfname),           intent(in) :: fname
    character (len=common_length_6),  intent(in) :: force
    TYPE (neutronStar_UnifiedEoS) ,   intent(in) :: uMeos
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! --------------------- 
    !
    !TYPE (nsUnif_eos_outputs), intent(out) :: nseos
    !
    ! ---------------------
    ! LOCAL VARIABLES 
    ! --------------------- 
    TYPE (neutronStar_eos_outputs)             :: nseos
    !	
    integer        :: id, NPOINTLOG, i, iden  
    integer        :: i_drip, i_cc,  flagDrip, flagCC, flagMuon
    integer        :: i_muon1, i_muon2, flagMuon1, flagMuon2
    real (kind=pr) :: den, den_step_log, den_step_lin
    real (kind=pr), dimension(:), allocatable :: help, au  
    character (len=3) :: FSmodel
    !
    ! to compose tables
    !
    !
    real (kind=pr), dimension(1) :: denLog, res_ymuon
    integer :: iT, iNb, iYq, Nadd
    integer :: Iphase, IphaseCrust, IphaseCore, Npairs, Nquad  
    integer ::   IdxElec, IdxMuon, IdxNeut, IdxProt, IdxCl  
    real (kind=pr) :: nb , den_muon, nbLogMax 
    real (kind=pr) :: Acl, Zcl 
    real (kind=pr) :: YeMin, YeMax 
    real (kind=pr), dimension(5)  :: Yi
    real (kind=pr), dimension(7)  :: Q
    real (kind=pr), dimension(3)  :: Qadd
    !
    ! ---------------------
    ! START ROUTINE 
    ! --------------------- 
    !
    if (lverb) write(*,*)
    if (lverb) write(*,*)'Write Compose EoS with force : ',force
    !
    ! initialise flags
    flagDrip   = 0
    flagCC     = 0
    flagMuon1  = 0
    flagMuon2  = 0
    !
    YeMin =  11.1 
    YeMax = -11.1
    !
    if(aFsParam(1).eq.1)then
       FSmodel = "FS1"
    elseif(aFsParam(1).eq.2)then
       FSmodel = "FS2"
    elseif(aFsParam(1).eq.3)then
       FSmodel = "FS3"
    elseif(aFsParam(1).eq.4)then
       FSmodel = "FS4"
    else
       write(*,*)'crust model not defined'		
       FSmodel = "FS0"
    endif
    !
    ! drip and crust-core points from calculation
    if (lverb_ns) write(*,*)'bare- neutron drip =',uMeos%i_drip,'nb = ',10**uMeos%eosComposeLog(1,uMeos%i_drip+2),'Xn = ',  10**uMEos%eosComposeLog(7,uMeos%i_drip+2)
    if (lverb_ns) write(*,*)'bare- crust core =',uMeos%i_cc,'nb = ',10**uMeos%eosComposeLog(1,uMeos%i_cc+1), 'Xp = ', 10**uMeos%eosComposeLog(8,uMeos%i_cc+1)	
    !
    ! mark where muons appear
    do i=1, uMEos%ndata
       !
       if(uMEos%eosCompose(10,i).gt.2.1e-9.and.flagMuon1.eq.0)then
          i_muon1   = i
          den_muon  = 10**uMEos%eosComposeLog(1,i)
          if (lverb_ns) write(*,*)'bare- muons =',i_muon1,'nb = ',10**uMEos%eosComposeLog(1,i),'Ymuon = ', uMEos%eosCompose(10,i)			
          flagMuon1 = 1
       endif
       !write(*,*)'entry eos Compose :',uMEos%eosCompose(:,i)
    enddo
    !
    ! max dens log scale
    !  nbLogMax = 10**uMEos%eosComposeLog(1,i_muon1)
    nbLogMax = 0.15! 10**uMEos%eosComposeLog(1,uMEos%i_cc)
    !
    open(unit=40,file=adjustl(trim(fname%fullCOMPOSE)//"eos.init"),status="unknown")
    open(unit=50,file=adjustl(trim(fname%fullCOMPOSE)//"eos.t"),status="unknown")
    open(unit=60,file=adjustl(trim(fname%fullCOMPOSE)//"eos.yq"),status="unknown")
    open(unit=70,file=adjustl(trim(fname%fullCOMPOSE)//"eos.nb"),status="unknown")
    open(unit=80,file=adjustl(trim(fname%fullCOMPOSE)//"eos.thermo"),status="unknown")
    open(unit=90,file=adjustl(trim(fname%fullCOMPOSE)//"eos.compo"),status="unknown")
    open(unit=100,file=adjustl(trim(fname%fullCOMPOSE)//"YeMaxMin.dat"),status="unknown")
    open(unit=111,file=adjustl(trim(fname%fullCOMPOSE)//"vsc_FR.dat"),status="unknown")
    ! Build the mesh in density
    !
    NPOINTLOG     = 300
    !  den_step_log  = ( log10(uMEos%nb_pasta) - log10(uMEos%eosCompose(1,1)) ) /(NPOINTLOG-1)
    den_step_log  = ( log10(nbLogMax) - log10(uMEos%eosCompose(1,1)) ) /(NPOINTLOG-1)
    den_step_lin  = 0.01
    !
    !  nseos%ndata = NPOINTLOG + (uMEos%eosCompose(1,uMEos%ndata)-uMEos%nb_pasta)/den_step_lin
    nseos%ndata = NPOINTLOG + (uMEos%eosCompose(1,uMEos%ndata) - nbLogMax)/den_step_lin
    !
    ! store number of data points 
    !	
    do id = 1, NPOINTLOG
       nseos%eosComposeLog(1,id) = log10(uMEos%eosCompose(1,1)) + (id - 1)*den_step_log
    enddo
    !
    do id = NPOINTLOG + 1, nseos%ndata
       !     den = uMEos%nb_pasta + den_step_lin*( id - NPOINTLOG )
       den = nbLogMax + den_step_lin*( id - NPOINTLOG )
       nseos%eosComposeLog(1,id) = log10( den )
       !
    enddo
    !
    ! define auxilary arrays
    !
    allocate(help(uMeos%ndata)); allocate(au(uMeos%ndata));
    !
    ! convert from old mesh to new mesh
    ! 
    ! for eos.thermo
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(2,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(2,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(3,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(3,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(4,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(4,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(5,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(5,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(6,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(6,:),nseos%ndata,help,au,1,0)
    ! extra information in eos.thermo
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(14,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(14,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(15,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(15,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(16,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(16,:),nseos%ndata,help,au,1,0)  	
    ! for eos.compo
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(7,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(7,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(8,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(8,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(9,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(9,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(10,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(10,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(11,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(11,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(12,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(12,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eosComposeLog(1,:),uMeos%eosComposeLog(13,:),uMeos%ndata,nseos%eosComposeLog(1,:),nseos%eosComposeLog(13,:),nseos%ndata,help,au,1,0)
    !
    ! mark new index of neutron drip, muons and crust-core transition
    do i = 1, nseos%ndata
       !
       if(10**nseos%eosComposeLog(1,i).gt.uMeos%nb_drip.and.flagDrip.eq.0)then
          i_drip = i
          if (lverb_ns) write(*,*)'spl-neutron drip=',i_drip,10**nseos%eosComposeLog(1,i_drip), 10**nseos%eosComposeLog(7,i_drip)
          flagDrip = 1
       endif
       !
       if (10**nseos%eosComposeLog(1,i).gt.uMeos%nb_pasta.and.flagCC.eq.0) then 
          i_cc = i - 1
          if (lverb_ns) write(*,*)'spl-crust core =',i_cc,10**nseos%eosComposeLog(1,i), 10**nseos%eosComposeLog(8,i)	
          flagCC = 1
       endif
       !
       if(10**nseos%eosComposeLog(1,i).gt.den_muon.and.flagMuon2.eq.0)then
          i_muon2   = i 
          if (lverb_ns) write(*,*)'spl-muons =',i_muon2,10**nseos%eosComposeLog(1,i_muon2), 10**nseos%eosComposeLog(10,i_muon2)			
          flagMuon2 = 1
       endif
       !	 
    enddo
    ! 
    ! define index to eos.thermo and eos.init
    iT     = 0
    iYq    = 1
    Nadd   = 3 
    IphaseCrust = 4 
    IphaseCore  = 3
    Npairs  = 4
    Nquad   = 1
    IdxElec = 0
    IdxMuon = 1
    IdxNeut = 10
    IdxProt = 11
    IdxCl   = 1
    !
    ! ******************************
    ! eos.init - p. 59 of compose manual
    ! ******************************
    write(40,*)iT,1,0,0,0
    write(40,'(5e15.5)')0._pr,0._pr
    write(40,'(5e15.5)')10**nseos%eosComposeLog(1,1),10**nseos%eosComposeLog(1,nseos%ndata)
    write(40,'(5e15.5)')0._pr,0._pr
    write(40,'(5e15.5)')0._pr,0._pr
    write(40,*)1,Nadd,7+Nadd,1
    write(40,*)Npairs,Nquad
    write(40,*)IdxNeut,IdxProt,IdxElec,IdxMuon
    write(40,*)0
    write(40,*)0
    !
    ! ******************************
    ! eos.t
    ! ******************************
    ! T = 0 for cold neutron star
    write(50,*)0
    write(50,*)0
    write(50,'(5e15.5)')0._pr
    !
    ! ******************************
    ! eos.yq
    ! ******************************
    ! beta-equilibrium matter
    write(60,*)1
    write(60,*)1
    write(60,'(5e15.5)')0._pr
    !
    ! ******************************
    ! eos.nb 
    ! ******************************
    write(70,*)1
    write(70,*)nseos%ndata
    !
    ! ******************************
    ! eos.thermo 
    ! ******************************
    write(80,'(2f14.5,i4)')CST_mnc2,CST_mpc2,1
    !
    ! ******************************
    !    nbvsc_toplots
    ! ******************************
    write(111,*)"# nb (fm-3) ", ", vsc_FR"
    !
    do i = 1, nseos%ndata
       !
       nb = 10**nseos%eosComposeLog(1,i)
       ! write density in eos.nb
       write(70,'(1e15.6)')nb
       !
       ! compute quantities to eos.thermo
       !
       iNb  = i
       Q(1) = 10**nseos%eosComposeLog(2,i)/nb
       Q(2) = 0.0_pr ! entropy = zero 
       Q(3) = nseos%eosComposeLog(3,i)/CST_mnc2
       Q(4) = (nseos%eosComposeLog(4,i))/CST_mnc2
       Q(5) = nseos%eosComposeLog(5,i)/CST_mnc2
       Q(6) = nseos%eosComposeLog(6,i)/(CST_mnc2)
       Q(7) = Q(6)
       !Qadd(1) = 10**nseos%eosComposeLog(14,i)
       Qadd(1) = nseos%eosComposeLog(14,i)
       Qadd(2) = nseos%eosComposeLog(15,i)
       Qadd(3) = nseos%eosComposeLog(16,i)
       !
       ! write in eos.thermo
       write(80,'(3i4,7e15.6,i4,3e15.6)')iT, iNb, iYq, Q(:),Nadd,Qadd(:)
       write(111,'(3e15.6)')nb, Qadd(1)
       !write(*,*)'nb,vcs =',nb, Qadd(1)
       !write(*,*)'nb,Q(5),vcs =',nb, Q(5),Qadd(1)
       !
       ! compute quantities to eos.compo
       !
       ! free neutrons just after the drip
       if(i.le.i_drip)then
          Yi(1) = 0._pr
       else
          Yi(1) = 10**nseos%eosComposeLog(7,i)
       endif
       ! Acl, Zcl, Ycl just in the crust 
       ! free protons just in the core 
       if(i.le.i_cc)then
          Yi(2)  = 0._pr
          Acl    = nseos%eosComposeLog(11,i)
          Zcl    = nseos%eosComposeLog(12,i)		
          Yi(5)  = nseos%eosComposeLog(13,i)
          Iphase = IphaseCrust
       else
          Yi(2)  = 10**nseos%eosComposeLog(8,i)
          Acl    = 0._pr
          Zcl    = 0._pr
          Yi(5)  = 0._pr
          Iphase = IphaseCore
       endif
       ! electrons
       Yi(3) = 10**nseos%eosComposeLog(9,i)
       ! muons 
       if(i.ge.i_muon2.and.10**nseos%eosComposeLog(10,i).gt.2.e-9)then
          Yi(4) = 10**nseos%eosComposeLog(10,i)
       else
          Yi(4) = 0._pr
       endif
       ! Yelectrons and Yprotons goes to zero and Yneutrons = 1 if esym < 0
       if(Qadd(2).le.0.0_pr)then
          Yi(1) = 1._pr
          Yi(2) = 0._pr
          Yi(3) = 0._pr
       endif
       ! check maxand min of Ye
       if(Yi(3).gt.YeMax) YeMax = Yi(3) 
       if(Yi(3).lt.YeMin) YeMin = Yi(3) 
       !
       ! write in eos.compo
       write(90,'(6i4,1e15.6,i4,1e15.6,i4,1e15.6,i4,1e15.6,2i4,3e15.6)')iT, iNb, iYq, Iphase, &
            & Npairs,IdxNeut,Yi(1),IdxProt,Yi(2),IdxElec,Yi(3),IdxMuon,Yi(4),Nquad,IdxCl,Acl,Zcl,Yi(5) 
       !
    enddo
    !
    ! save YeMax and Min
    write(100,*)"# YeMin, YeMax"
    write(100,'(2e15.3)')YeMin, YeMax
    !
    deallocate(help,au) 
    !
    if (lverb_ns) write(*,*)  
    if (lverb_ns) write(*,*)'End write CompOSE files.'  
    if (lverb_ns) write(*,*)'nb min = ',10**nseos%eosComposeLog(1,1),'nb max = ',10**nseos%eosComposeLog(1,nseos%ndata)  
    if (lverb_ns) write(*,*)'number of dens points =', nseos%ndata
    !
    close(40);close(50)
    close(60);close(70); close(80); close(90); close(100); close(111)
    ! ------------------------
    ! END CONVERT TOV ROUTINE 
    ! ------------------------ 
    !
  end subroutine neutronStar_write_EOS_Compose

  !-----------------------------------------------------------------------

  subroutine neutronStar_write_EOS_Omni_stellarColapse(uMEos)

    use spl;
    !
    ! ------------------------
    ! START CONVERT EOS Omni_stellarColapse FORMAT
    ! ------------------------ 
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    TYPE (neutronStar_UnifiedEoS) , intent(in)  :: uMeos
    !
    ! ---------------------
    ! LOCAL VARIABLES 
    ! --------------------- 
    TYPE (neutronStar_eos_outputs)             :: nseos
    !	
    integer        :: id, NPOINTLOG, i, ndata2 
    real (kind=pr) :: NSgamma, rhoMin,rhoMax
    real (kind=pr) :: den, den_step_log, den_step_lin
    real (kind=pr), dimension(601) :: dens
    real (kind=pr), dimension(:), allocatable :: help, au  
    !
    ! ---------------------
    ! START ROUTINE 
    ! --------------------- 
    !
    open(unit=70,file= "../res-v0.10/neutronStar/EoS-SLy4MM-Ni64_splNotConsistent.dat",status="unknown")
    !
    ! Build first mesh in density
    !
    NPOINTLOG = 800
    den_step_log = ( log10(uMEos%nb_pasta) - log10(uMEos%eos(1,1)) ) /(NPOINTLOG-1)
    den_step_lin  = 0.01
    !
    ndata2 = NPOINTLOG + (uMEos%eos(1,uMEos%ndata)-uMEos%nb_pasta)/den_step_lin
    !
    ! store number of data points 
    !	
    do id = 1, NPOINTLOG
       nseos%Eos2Log(1,id) = log10(uMEos%eos(1,1)) + (id - 1)*den_step_log
    enddo
    !
    do id = NPOINTLOG + 1, ndata2
       den = uMEos%nb_pasta + den_step_lin*( id - NPOINTLOG )
       nseos%Eos2Log(1,id) = log10( den )
    enddo
    !
    ! define auxilary arrays
    allocate(help(uMeos%ndata)); allocate(au(uMeos%ndata));
    !
    ! convert from old mesh to new mesh
    !
    call spls3(uMeos%eos2Log(1,:),uMeos%eos2Log(2,:),uMeos%ndata,nseos%Eos2Log(1,:),nseos%Eos2Log(2,:),ndata2,help,au,1,0)
    call spls3(uMeos%eos2Log(1,:),uMeos%eos2Log(3,:),uMeos%ndata,nseos%Eos2Log(1,:),nseos%Eos2Log(3,:),ndata2,help,au,1,0)
    call spls3(uMeos%eos2Log(1,:),uMeos%eos2Log(4,:),uMeos%ndata,nseos%Eos2Log(1,:),nseos%Eos2Log(4,:),ndata2,help,au,1,0)
    !
    write(77,*)'# i, rho_su, eps_su, Gamma, vsc'
    !
    do i = 1, ndata2
       !write(*,*)'after spline:',i,10**nseos%Eos2Log(:,i)
       !
       ! WRITE IN SOLAR UNITS
       !
       nseos%eosSu(1,i) = 10**nseos%Eos2Log(4,i) ! rho_su
       nseos%eosSu(2,i) = 10**nseos%Eos2Log(2,i)/CST_mNi64c2 ! eps_su
       nseos%eosSu(3,i) = 0.0_pr
       if(i.ge.2)nseos%eosSu(3,i) =  (log(10**nseos%Eos2Log(3,i)) - log(10**nseos%Eos2Log(3,i-1))) / & 
            & ( log(nseos%eosSu(1,i)) - log(nseos%eosSu(1,i-1) ) )! gamma_su
       nseos%eosSu(4,i) = 0.0_pr
       if(i.ge.2)nseos%eosSu(4,i) =  sqrt(( 10**nseos%Eos2Log(3,i) - 10**nseos%Eos2Log(3,i-1) ) / & 
            & ((10**nseos%Eos2Log(2,i)+CST_mNi64c2)-(10**nseos%Eos2Log(2,i-1)+CST_mNi64c2)  ) )! gamma_su
       if (lverb_ns) write(*,*)'eos in SU:',i,nseos%eosSu(:,i)
       write(77,'(i6,6e15.5)')i,nseos%eosSu(:,i)
       if (lverb_ns) write(*,*)
    enddo
    !
    !
    deallocate(help,au) 
    !
    stop
    !
    !
    !
    ! Build the mesh in density
    !
    NPOINTLOG = 600
    den_step_log = ( (uMeos%eos2Log(1,uMEos%ndata)) - (uMeos%eos2Log(1,1)))  /(NPOINTLOG-1)
    nseos%ndata = NPOINTLOG
    !	
    do id = 1, NPOINTLOG
       nseos%EosLog(1,id) = uMEos%eos2Log(1,1) + (id - 1)*den_step_log
    enddo
    !
    ! define auxilary arrays
    allocate(help(uMeos%ndata)); allocate(au(uMeos%ndata));
    !
    ! convert from old mesh to new mesh 
    !
    call spls3(uMeos%eos2Log(1,:),uMeos%eos2Log(1,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(1,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eos2Log(1,:),uMeos%eos2Log(2,:),uMeos%ndata,nseos%EosLog(1,:),nseos%EosLog(2,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eos2Log(1,:),uMeos%eos2(3,:),uMeos%ndata,nseos%EosLog(1,:),nseos%eos(3,:),nseos%ndata,help,au,1,0)
    call spls3(uMeos%eos2Log(1,:),uMeos%eos2(4,:),uMeos%ndata,nseos%EosLog(1,:),nseos%eos(4,:),nseos%ndata,help,au,1,0)
    !
    !
    do i = 1,2
       nseos%eos(i,:) = 10**nseos%EosLog(i,:)
    enddo
    !
    rhoMin = nseos%eos(1,1)           !(nseos%eos(1,1))*CST_GMsun2c2*1.d39 * CST_mnuc_g/CST_Msol 
    rhoMax = nseos%eos(1,nseos%ndata) !(nseos%eos(1,nseos%ndata))*CST_GMsun2c2*1.d39 * CST_mnuc_g/CST_Msol 
    !
    ! output to stellarCollapse
    write(70,*)"# EoSType = Tabulated"
    write(70,*)"# Nrho = ",nseos%ndata,"  NYe = 1     NT = 1"
    write(70,*)"# RhoMin = ",rhoMin,"  RhoMax =",rhoMax
    write(70,*)"# HeatCapacityE = 1"
    write(70,*)"# GammaTh = 1"
    write(70,*)"# Kappa = 1"
    write(70,*)"# RhoSpacing = Log"
    !
    NPOINTLOG = 600
    den_step_log = (log10(0.01) - log10(0.000000001)  )/(NPOINTLOG-1)
    nseos%ndata = NPOINTLOG 
    do id = 1, NPOINTLOG
       dens(id) = 10**(log10(0.000000001 )+ (id - 1)*den_step_log)
    enddo
    !stop
    do i = 1, nseos%ndata
       !              
       if(nseos%eos(3,i).gt.0.0) write(70,'(6e15.5)')nseos%eos(2,i),nseos%eos(3,i),nseos%eos(4,i)!,nseos%eos(1,i)
       !write(70,'(6e15.5)')dens(i),(nseos%eos(1,i))*CST_GMsun2c2*1.d39 * CST_mnuc_g/CST_Msol ,nseos%eosLog(5,i)*CST_MeV2g/CST_mfe,NSgamma,nseos%eosLog(4,i)
       !write(*,'(6e15.5)')dens(i),(nseos%eos(1,i))*CST_GMsun2c2*1.d39 * CST_mnuc_g/CST_Msol ,nseos%eosLog(5,i)*CST_MeV2g/CST_mfe,NSgamma,nseos%eosLog(4,i)
       !
    enddo
    !
    nseos%rho_cc   = uMeos%rho_cc
    nseos%rho_drip = uMeos%rho_drip 
    nseos%rho_max  = 10**nseos%EosLog(2,nseos%ndata)
    nseos%denb_max = 10**nseos%EosLog(1,nseos%ndata)
    !
    !  stop  
    !
    deallocate(help,au) 
    ! deallocate(eosSolUnit) 
    !  
    close(70)
    !
    ! ------------------------
    ! END CONVERT EOS LORENE FORMAT
    ! ------------------------ 
    !
  end subroutine neutronStar_write_EOS_Omni_stellarColapse


  subroutine neutronStar_compute_eos_umeos_beta(fmuon, fneutrino, coef_meta,coef_fs,flagOuterCrust,var,crust,ifail)

    use spl;  USE NLE;
    !  USE metaEosT0;  USE metaEosT0Type;
    !  use nsUnifType;

    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    !TYPE (neutronStar_inputs),         intent(in)    :: neutronStar_inp
    !TYPE (neutronStar_parameters),     intent(in)    :: neutronStar_param 
    TYPE (nucleusCLDM_coef),      intent(in)    :: coef_fs
    character(len=common_length_1), intent(in)   :: fmuon
    character(len=common_length_1), intent(in)   :: fneutrino
    TYPE (matterBarT0All_coef),   intent(in)    :: coef_meta
    integer,                      intent(in)    :: flagOutercrust
    real (kind=pr), dimension(4), intent(inout) :: var
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    TYPE (neutronStar_crust), intent(out)    :: crust
    integer,                   intent(out)   :: ifail
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    TYPE (neutronStar_variables)   :: inpvar
    !
    integer                                    :: n, iter
    integer                                    :: iJacNum
    real (kind=pr), dimension(:), allocatable  :: x, stp
    real (kind=pr)                             :: eps
    LOGICAL                                    :: check
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    ! define global quantities 
    !
    !GLOBAL_neutronStar_inp   = neutronStar_inp
    GLOBAL_coef_fs   = coef_fs
    GLOBAL_coef_meta = coef_meta
    GLOBAL_fmuon = fmuon
    GLOBAL_fneutrino = fneutrino
    !  
    ! iJacNum = 0 ! use analytical derivatives
    iJacNum = 1 ! performs numerical derivatives  
    ! ifail = 2
    ! set the accuracy:
    eps = 1.e-9
    !
    !********************************************************************
    !         STARTS ASSUMING NO GAS
    !********************************************************************
    !
    if (flagOutercrust.eq.1) then  !1 = do outer crust, 0 = do inner crust
       !
       ! set the dimension:
       n = 3
       ! allocate the vectors:
       allocate(x(n)); allocate(stp(n));
       !  
       x(1) = var(1) ! Acl
       x(2) = var(2) ! ncl
       x(3) = var(3) ! Ye
       !
       call nle_NewtonRhapson(fcn_outer_crust_sna_beta,x,eps,n,iJacNum,ifail,iter)
       !
       var(1) = x(1)
       var(2) = x(2)
       var(3) = x(3)
       var(4) = 0._pr
       deallocate(x,stp)
       !
    endif
    !********************************************************************
    !     GO TO INNER CRUST: CLUSTER + GAS
    !********************************************************************
    if (flagOutercrust.eq.0) then  ! 1 = do outer crust, 0 = do inner crust
       !
       ! set the dimension:
       n = 4
       ! allocate the vectors:
       allocate(x(n)); allocate(stp(n));
       !  
       x(1) = var(1) ! Acl
       x(2) = var(2) ! ncl
       x(3) = var(3) ! Ye
       x(4) = var(4) ! ng

       call nle_NewtonRhapson(fcn_inner_crust_sna_beta,x,eps,n,iJacNum,ifail,iter)     

       var(1) = x(1)
       var(2) = x(2)
       var(3) = x(3)
       var(4) = x(4)
       !
       !     deallocate vectors
       deallocate(x,stp)   
       !
    endif !do_outercrust
    !
    if (ifail.eq.0) then
       !
       inpvar%Acl = var(1) ! Acl
       inpvar%ncl = var(2) ! ncl
       inpvar%Ye  = var(3) ! Ye
       inpvar%ng  = var(4) ! ng 
       inpvar%Zcl = inpvar%Ye * inpvar%Acl * ( 1._pr - inpvar%ng / inpvar%ncl ) / ( 1._pr - inpvar%ng / GLOBAL_nBar )
       !
       call neutronStar_thermo(fmuon, fneutrino, coef_meta, coef_fs, inpvar,crust)
       !
    else
       ! give an unrealistic large energy that will avoid it being the GS solution
       crust%e2a_tot = 1.d10
    endif
    !
    !  if (nsUnif_lverb) write(*,'(/40("-"))')
    !  if (nsUnif_lverb) write(*,*)'Acl',var(1)
    !  if (nsUnif_lverb) write(*,*)" Crust:"
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
  end subroutine neutronStar_compute_eos_umeos_beta



  subroutine neutronStar_compute_eos_umeos_GS(fmuon, fneutrino, coef_meta,coef_fs,flagdoGS,flagOuterCrust,Zcl,var,crust,ifail)

    use spl;  USE NLE;
    !USE metaEosT0;  USE metaEosT0Type;
    !use nsUnifType;

    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    character(len=common_length_1), intent(in)   :: fmuon
    character(len=common_length_1), intent(in)   :: fneutrino
    TYPE (nucleusCLDM_coef),      intent(in)    :: coef_fs
    TYPE (matterBarT0All_coef),   intent(in)    :: coef_meta
    integer,                      intent(in)    :: flagOutercrust
    integer,                      intent(in)    :: flagdoGS
    real (kind=pr),               intent(in)    :: Zcl
    real (kind=pr), dimension(4), intent(inout) :: var
    integer,                      intent(out)   :: ifail
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    TYPE (neutronStar_crust), intent(out)    :: crust
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    TYPE (neutronStar_variables)   :: inpvar
    !
    integer                                    :: n, iter
    integer                                    :: iJacNum
    real (kind=pr), dimension(:), allocatable  :: x, stp
    real (kind=pr)                             :: eps
    LOGICAL                                    :: check
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    ! define global quantities 
    !
    GLOBAL_coef_fs = coef_fs
    GLOBAL_coef_meta = coef_meta
    GLOBAL_fmuon = fmuon
    GLOBAL_fneutrino = fneutrino
    !
    ! iJacNum = 0 ! use analytical derivatives
    iJacNum = 1 ! performs numerical derivatives  
    ! ifail = 2
    ! set the accuracy:
    eps = 1.e-9
    !
    !********************************************************************
    !         STARTS ASSUMING NO GAS
    !********************************************************************
    !
    if (flagOutercrust.eq.1) then  !1 = do outer crust, 0 = do inner crust
       !
       if(flagdoGS.eq.1)then    !include shell effect as fixed Zcl
          !
          !set the dimension:
          n =  2
          allocate(x(n)); allocate(stp(n));
          x(1) = var(1) ! Acl
          x(2) = var(2) ! ncl
          GLOBAL_Zcl = Zcl
          !
          var(1) = x(1)
          var(2) = x(2)
          !
          deallocate(x,stp)
          !
       elseif(flagdoGS.eq.2)then ! fixed Ye
          !
          ! set the dimension:
          n = 2
          allocate(x(n)); allocate(stp(n));
          x(1)   = var(1) ! Acl
          x(2)   = var(2) ! ncl
          GLOBAL_Ye = Zcl ! fake Ye
          ! 
          var(1) = x(1)
          var(2) = x(2)
          !
          deallocate(x,stp)
          !
       endif
       !
    endif
    !
    !********************************************************************
    !     GO TO INNER CRUST: CLUSTER + GAS
    !********************************************************************
    !
    if (flagOutercrust.eq.0) then  ! 1 = do outer crust, 0 = do inner crust
       !
       if (flagdoGS.eq.1) then    !include shell effect
          !
          ! set the dimension:
          n =  3
          ! allocate the vectors:
          allocate(x(n)); allocate(stp(n));
          !
          x(1) = var(1) ! Acl
          x(2) = var(2) ! ncl
          x(3) = var(4) ! ng
          GLOBAL_Zcl = Zcl
          !
          call nle_NewtonRhapson(fcn_inner_crust_sna_GS,x,eps,n,iJacNum,ifail,iter)
          !
          var(1) = x(1)
          var(2) = x(2)
          var(4) = x(3)
          var(3) = Zcl / var(1) * ( 1._pr - var(4) / GLOBAL_nBar ) / ( 1._pr - var(4) / var(2) )
          !
          ! deallocate vectors
          deallocate(x,stp)
          !
       elseif (flagdoGS.eq.2) then ! fixed Ye
          !
          ! set the dimension:
          n =  3
          ! allocate the vectors:
          allocate(x(n)); allocate(stp(n));
          x(1) = var(1) ! Acl
          x(2) = var(2) ! ncl
          x(3) = var(4) ! ng
          GLOBAL_Ye = Zcl ! fake Ye
          var(3)    = GLOBAL_Ye
          ! 
          var(1) = x(1)
          var(2) = x(2)
          var(4) = x(3)
          !
          deallocate(x,stp)
          !
       endif
       !
    endif !do_outercrust
    !
    if (ifail.eq.0) then
       !
       inpvar%Acl = var(1) ! Acl
       inpvar%ncl = var(2) ! ncl
       inpvar%ng  = var(4)
       if (flagdoGS.eq.1) then    !include shell effect
          inpvar%Ye  = var(3) ! Ye
          inpvar%Zcl = Zcl
       elseif (flagdoGS.eq.2) then ! fixed Ye
          inpvar%Ye  = Zcl
          inpvar%Zcl = inpvar%Ye * inpvar%Acl * ( 1._pr - inpvar%ng / inpvar%ncl ) / ( 1._pr - inpvar%ng / GLOBAL_nBar )
       endif
       !
       call neutronStar_thermo(fmuon, fneutrino, coef_meta, coef_fs, inpvar,crust)
    else
       ! give an unrealistic large energy that will avoid it being the GS solution
       crust%e2a_tot = 1.d10
    endif
    !  
    ! =====================
    ! END ROUTINE
    ! =====================
    !
  end subroutine neutronStar_compute_eos_umeos_GS

  ! =============================================================
  ! 	             SUBROUTINE outer_crust_sna
  !
  !    to be linked with nle.f90
  !
  !    solve system of 2 non linear eqs if beta equilibrium
  ! =============================================================
  ! --------------------------NOTES------------------------------
  !  The soubroutine 'crust_sna' takes nb from nsUnif_compute_eos_sna suroutine 
  !  the fixed value is nb  and the initial guess to ncl, ng and Ye.  
  ! I_cl is build from these variables using baryon conservation eq. 
  !
  !
  !  Construct   mass number     xa = xa (ncl,ne,xi) 
  !
  !  Defines functions to be minimized in terms of the
  !  chemical potentials and pressures
  !
  !  Find the root of the functions using nle.f90 solver and
  !  gives as output the variables (A,xi,ne,n_cl,ng)
  !
  !********************************************************************
  !
  subroutine fcn_outer_crust_sna_beta(x,y,dydx,n,ifail)


    implicit none
    !
    ! ---------------------
    ! GLOBAL VARIABLES
    ! ---------------------
    !
    ! GLOBAL_coef_fs, GLOBAL_nBar
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    real (kind=pr), dimension(n),  intent(inout)  :: x
    real (kind=pr), dimension(n),  intent(out)    :: y
    real (kind=pr), dimension(n,n),intent(out)    :: dydx
    integer, intent(in)                           :: n
    integer, intent(inout)                        :: ifail
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    TYPE (neutronStar_variables)   :: inpvar
    TYPE (matterBarT0All_coef)     :: coef_meta2
    TYPE (nucleusCLDM_coef)        :: coef_fs2
    TYPE (neutronStar_crust)       :: crust
    character(len=common_length_max)  :: beta_muon2
    character(len=common_length_max)  :: beta_neutrino2
    !
    integer                     :: i, j
    !
    ifail = 0
    !
    coef_fs2      = GLOBAL_coef_fs  
    coef_meta2    = GLOBAL_coef_meta
    beta_muon2    = GLOBAL_fmuon
    beta_neutrino2    = GLOBAL_fneutrino
    !
    !********************************************************************
    !     check cluster density: ncl < 0? 
    !********************************************************************
    if(x(2).le.0._pr)then
       x(2) = 0.15
    endif
    !********************************************************************
    !     check electron fraction: Ye < 0? 
    !********************************************************************
    if(x(3).le.0._pr)then
       x(3) = 0.2
    endif
    !
    inpvar%Acl = x(1) 
    inpvar%ncl = x(2) 
    inpvar%Ye  = x(3) 
    inpvar%Zcl = inpvar%Ye * inpvar%Acl ! true just on outer crust
    inpvar%ng  = 0.d0 
    !
    call neutronStar_thermo(beta_muon2, beta_neutrino2, coef_meta2, coef_fs2, inpvar,crust)
    !
    y(1) = crust%P_cl
    y(2) = crust%mu_el + crust%mu_cl_p - crust%mu_cl_n + (CST_mpc2 - CST_mnc2)
    y(3) = crust%Virial
    !
    !write(*,*)'var =',x(:) 
    !write(*,*)'y  =',y(:) 
    !
    do i=1,3
       do j=1,3
          dydx(j,i) = 1._pr
       enddo
    enddo
    !
  end subroutine fcn_outer_crust_sna_beta


  subroutine fcn_inner_crust_sna_beta(x,y,dydx,n,ifail)

    !  use acc; USE CST; 
    !USE nsUnifType; 
    !USE metaEosT0;  USE metaEosT0Type;

    implicit none
    !
    ! ---------------------
    ! GLOBAL VARIABLES
    ! ---------------------
    !
    ! GLOBAL_coef_fs, GLOBAL_nBar
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    real (kind=pr), dimension(n),  intent(inout)  :: x
    real (kind=pr), dimension(n),  intent(out)    :: y
    real (kind=pr), dimension(n,n),intent(out)    :: dydx
    integer, intent(in)                           :: n
    integer, intent(inout)                        :: ifail
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    TYPE (neutronStar_variables)   :: inpvar
    TYPE (matterBarT0All_coef)     :: coef_meta2
    TYPE (nucleusCLDM_coef)        :: coef_fs2
    TYPE (neutronStar_crust)       :: crust
    character(len=common_length_1)  :: beta_muon2
    character(len=common_length_1)  :: beta_neutrino2
    !
    integer                     :: i, j

    ifail = 0
    !
    coef_fs2      = GLOBAL_coef_fs  
    coef_meta2    = GLOBAL_coef_meta
    beta_muon2    = GLOBAL_fmuon
    beta_neutrino2    = GLOBAL_fneutrino
    ! 
    !********************************************************************
    !     check cluster density: ncl < 0? 
    !********************************************************************
    if(x(2).le.0._pr)then
       x(2) = 0.15
    endif
    !********************************************************************
    !     check electron fraction: Ye < 0? 
    !********************************************************************
    if(x(3).le.0._pr)then
       x(3) = 0.2
    endif
    !
    inpvar%Acl = x(1) 
    inpvar%ncl = x(2) 
    inpvar%Ye  = x(3)
    inpvar%ng  = x(4) 
    inpvar%Zcl = inpvar%Ye * inpvar%Acl * ( 1._pr - inpvar%ng / inpvar%ncl ) / ( 1._pr - inpvar%ng / GLOBAL_nBar )
    !
    call neutronStar_thermo(beta_muon2, beta_neutrino2, coef_meta2, coef_fs2, inpvar,crust)
    !
    y(1) = crust%P_cl - crust%P_g
    y(2) = crust%mu_el + crust%mu_cl_p - crust%mu_cl_n + (CST_mpc2 - CST_mnc2)
    y(3) = crust%Virial
    y(4) = crust%mu_cl_n - crust%mu_g_n
    !
    do i=1,4
       do j=1,4
          dydx(j,i) = 1._pr
       enddo
    enddo
    !
    ! check if the solution is still physical
    !
    if (crust%u.gt.1._pr) then
       ifail = 1
    endif
    !
    if (ifail.eq.1) then
       if (lverb_ns) write(*,*)'no solution'
       if (lverb_ns) write(*,*)"x(:)",x(:)
       if (lverb_ns) write(*,*)"y(:)",y(:)
       if (lverb_ns) write(*,*)"u",crust%u
       crust%e2a_tot = 1.d10
    endif
    !
  end subroutine fcn_inner_crust_sna_beta


  subroutine fcn_inner_crust_sna_GS(x,y,dydx,n,ifail)

    !  use acc; USE CST; 
    !USE nsUnifType; 
    !USE metaEosT0;  USE metaEosT0Type;

    implicit none
    !
    ! ---------------------
    ! GLOBAL VARIABLES
    ! ---------------------
    !
    ! GLOBAL_nsUnif_param, GLOBAL_nBar, GLOBAL_Zcl
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    real (kind=pr), dimension(n),  intent(inout)  :: x
    real (kind=pr), dimension(n),  intent(out)    :: y
    real (kind=pr), dimension(n,n),intent(out)    :: dydx
    integer, intent(in)                           :: n
    integer, intent(inout)                        :: ifail
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    TYPE (neutronStar_variables)   :: inpvar
    TYPE (matterBarT0All_coef)     :: coef_meta2
    TYPE (nucleusCLDM_coef)        :: coef_fs2
    TYPE (neutronStar_crust)       :: crust
    character(len=common_length_1)  :: beta_muon2
    character(len=common_length_1)  :: beta_neutrino2
    !
    integer                     :: i, j

    ifail = 0
    !
    coef_fs2      = GLOBAL_coef_fs  
    coef_meta2    = GLOBAL_coef_meta
    beta_muon2    = GLOBAL_fmuon
    beta_neutrino2  = GLOBAL_fneutrino
    ! 
    !********************************************************************
    !     check cluster density: ncl < 0? 
    !********************************************************************
    if(x(2).le.0._pr)then
       x(2) = 0.15
    endif
    !********************************************************************
    !     check electron fraction: Ye < 0? 
    !********************************************************************
    if(x(3).le.0._pr)then
       x(3) = GLOBAL_nBar * 1.d-3
    endif
    !
    inpvar%Acl = x(1) ! Acl
    inpvar%ncl = x(2) ! ncl
    inpvar%ng  = x(3) ! ng
    inpvar%Zcl = GLOBAL_Zcl
    inpvar%Ye  = inpvar%Zcl / inpvar%Acl * ( 1._pr - inpvar%ng / GLOBAL_nBar ) / ( 1._pr - inpvar%ng / inpvar%ncl )
    !
    call neutronStar_thermo(beta_muon2, beta_neutrino2, coef_meta2, coef_fs2, inpvar, crust)
    !
    y(1) = crust%P_cl - crust%P_g
    y(2) = crust%mu_cl_n - crust%mu_g_n
    y(3) = crust%Virial  
    !
    do i=1,3
       do j=1,3
          dydx(j,i) = 1._pr
       enddo
    enddo
    !
    ! check if the solution is still physical
    if (crust%u.gt.1._pr) then
       ifail = 1
    endif
    !
    if (ifail.eq.1) then
       write(*,*)'no solution'
       write(*,*)"x(:)",x(:)
       write(*,*)"y(:)",y(:)
       write(*,*)"u",crust%u
       crust%e2a_tot = 1.d10
    endif
    !  
  end subroutine fcn_inner_crust_sna_GS



  subroutine neutronStar_thermo(fmuon, fneutrino, coef_meta,param,inpvar,crust)

    !  use acc; USE CST; USE nsUnifType; 
    !  USE metaEosT0;  USE metaEosT0Type;

    implicit none
    !
    ! ---------------------
    ! GLOBAL VARIABLES
    ! ---------------------
    !
    ! GLOBAL_nBar
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    !  inpvar%Acl, %Zcl, %ncl, %Ye, %ng
    character(len=common_length_1),   intent(in)  :: fmuon
    character(len=common_length_1),   intent(in)  :: fneutrino
    TYPE (matterBarT0All_coef),   intent(in)    :: coef_meta
    TYPE (nucleusCLDM_coef),       intent(in)   :: param
    TYPE (neutronStar_variables),  intent(in)   :: inpvar
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    TYPE (neutronStar_crust)   , intent(out) :: crust
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    ! variables:
    real (kind=pr) :: Acl, Zcl, ncl, Ye, ng
    !
    type (matterLepT0_coef)      :: coeflep
    TYPE (matterLepT0_den)       :: denLep
    TYPE (matterLepT0_thermo)    :: mattlep
    TYPE (matterBarT0All_den)     :: den_cl, den_gas
    TYPE (matterBarT0All_thermo)  :: mattmf_cl, mattmf_gas
    TYPE (matterBarT0All_thermo)  :: mattpair_cl, mattpair_gas
    TYPE (matterBarT0All_thermo)  :: mattall_cl, mattall_gas   !
    !
    real (kind=pr) :: n_muon, n_nue, n_numuon
    integer        :: i
    real (kind=pr) :: xg, xd, zero
    real (kind=pr) :: bSurf  
    real (kind=pr) :: d_sigma_d_I  
    real (kind=pr) :: d_E_cl_bulk_d_I, d_E_cl_d_I, d_E_surf_d_I, d_E_coul_d_I, d_E_pair_d_I
    real (kind=pr) :: d_E_c_dir_d_I, d_E_c_exc_d_I, d_E_curv_d_I 
    real (kind=pr) :: dE_coul_dne
    ! pairing
    real (kind=pr) :: e_delt, Delta_nLow, N0_g, d_logDelta_nLow_d_ng, d_logDelta_g_d_ng, d_logN0_d_ng
	! derivatives of pressure
	real (kind=pr) :: K_UM_cl, K_UM_gas, K_FS, K_e
	real (kind=pr) :: h_crust_b
	real (kind=pr) :: dncl_dnb, dPFS_dnb, dPcoul_dnb, dPsurf_dnb, dPcurv_dnb
	real (kind=pr) :: dpg_dng, dplep_dne
    !     parameter 
    zero = 1.e-10
    !
    !write(*,*)'param =',param%Ccoul, param%Csurf, param%CsigI, param%Ccurv
    !stop

    !  if electron density is fixed 
    crust%ne = GLOBAL_nBar * inpvar%Ye
    !********************************************************************
    !     defines cluster asymmetry: xi -> (Ncl-Zcl)/Acl
    !     and Itot = (Ntot-Ztot)/Atot
    !********************************************************************
    ! outer crust
    !  crust%xi = 1._pr - 2._pr * inpvar%Ye
    ! inner crust, outercrust recovered when ng=0
    !
    crust%xi = 1._pr - (1._pr - inpvar%ng / inpvar%ncl) * 2._pr * crust%ne / (GLOBAL_nBar - inpvar%ng) 
    !
    if (crust%xi.lt.-1._pr)then 
       crust%xi = -1._pr
    elseif (crust%xi.gt.1._pr)then 
       crust%xi = 1._pr
    endif
    !
    crust%Itot = 1._pr - 2._pr * inpvar%Ye
    !
    !********************************************************************
    !     defines proton fraction in the cluster: Yp -> Zcl/Acl
    !     Zcl
    !********************************************************************
    !
    crust%Yp  = (1._pr - crust%xi)/2._pr ! proton fraction 
    !
    !********************************************************************
    !     defines cluster volume
    !********************************************************************
    !
    crust%Vcl = inpvar%Acl / inpvar%ncl
    !
    !********************************************************************
    !     defines density of neutrons in the cluster and in the cell
    !********************************************************************
    !
    crust%nnCl = (inpvar%Acl - inpvar%Zcl) / crust%Vcl
    crust%nnWS = (inpvar%Acl - inpvar%Zcl) / crust%VWS 
    !
    !********************************************************************
    !     defines cluster radius parameter: r0cl  -> radius r0cl*A**1/3
    !     two definitions depending whether ncl is fixed or varied
    !********************************************************************
    !
    if (param%doModel0.eq.1)then    !with nsat in Esurf and a_coul
       crust%r0cl = ( 3._pr / (4._pr * CST_pi * coef_meta%mm_nsat) )**CST_p13	
    elseif(param%doModel1.eq.1)then !with ncl in Esurf and a_coul
       crust%r0cl = ( 3._pr / (4._pr * CST_pi * inpvar%ncl) )**CST_p13
    endif
    !
    crust%rcl = crust%r0cl * inpvar%Acl**CST_p13
    !
    !********************************************************************
    !     defines volume fraction occupied by the nuclei
    !********************************************************************
    !
    crust%u  = 2._pr * crust%ne / ( inpvar%ncl * (1._pr - crust%xi) )  
    crust%fu = (1._pr + 0.5_pr * crust%u**CST_p13) * ( 1._pr - crust%u**CST_p13 )**2._pr
    crust%hu = (1._pr + crust%u**CST_p13)
    !
    !********************************************************************
    !     defines WS-cell volume and radius
    !********************************************************************
    !
    !crust%VWS = inpvar%Acl / GLOBAL_nBar ! <-- in the outer crust
    crust%VWS = crust%Vcl / crust%u
    crust%rWS = ( (3._pr * crust%VWS ) / (4._pr * CST_pi) )**CST_p13
    !
    ! defines number of neutrons in the gas: Ngas
    !
    crust%N_g = inpvar%ng * (crust%VWS - crust%Vcl)
    !
    ! defines the fraction of neutrons in the gas
    !
    crust%X_g =  crust%N_g /(GLOBAL_nBar * crust%VWS)
    !  
    !********************************************************************
    !     defines the surface and curvature parameters: sigma, aSurf, aCurv
    !********************************************************************
    !
    ! new version, with bsurf(sig_I)
    !
    bSurf =  (2._pr)**param%pSurf * &
         & ( ( param%Csurf * param%sigSurf) / (param%CsigI * param%sigI) * &
         & param%pSurf * ( param%pSurf + 1._pr) - 2._pr )
    !
    !  write(*,*)'csurf = ',param%CsigI,param%Ccurv 
    !  stop
    !
    crust%sigma = param%Csurf * param%sigSurf * &
         & ( 2._pr**(param%pSurf + 1._pr) + bSurf ) &
         & / ( crust%Yp**( - param%pSurf) + bSurf + &
         & (1._pr - crust%Yp)**(- param%pSurf))     
    !
    !crust%sigma = GLOBAL_nsUnif_inp%sigSurf * &
    !     & ( 2._pr**(GLOBAL_nsUnif_inp%pSurf+1._pr) + GLOBAL_nsUnif_inp%bSurf ) &
    !     & / ( crust%Yp**( -GLOBAL_nsUnif_inp%pSurf) + GLOBAL_nsUnif_inp%bSurf + &
    !     & (1._pr - crust%Yp)**(- GLOBAL_nsUnif_inp%pSurf))  
    !
    crust%alpSurf = 4._pr * CST_pi * crust%sigma * crust%r0cl**2
    !
    crust%alpCurv = param%Ccurv * 8._pr * CST_pi * crust%r0cl * crust%sigma * (param%sigCurv/param%sigSurf)  &
         &  * param%alphaCurv * (param%Cbeta * param%betaCurv -(1._pr - crust%xi)/2._pr)
    !
    if(param%doModel4.eq.0) crust%alpCurv = 0._pr
    !
    !********************************************************************
    !     defines Coulomb parameters
    !********************************************************************
    !
    crust%ac    = param%Ccoul * (3._pr/5._pr) * CST_alphahbc/crust%r0cl 
    !
    crust%alpc_dir = crust%ac * crust%fu *(( 1._pr - crust%xi)/2._pr)**2
    !
    crust%alpc_exc = crust%ac * crust%hu * 1.25_pr * (1.5_pr/CST_pi)**CST_p23 * ((1._pr - crust%xi)/2._pr)**CST_p43
    !
    !
    if(param%doModel3.eq.0)  crust%alpc_exc = 0._pr
    !
    !********************************************************************
    !     defines pairing parameter
    !********************************************************************
    !
    crust%alpPair = 0._pr
    !
    if(param%doModel5.eq.1) crust%alpPair =  param%Cpair * param%aPair_scalar + param%aPair_vector * crust%xi**2  
    !
    !********************************************************************
    !     defines energies for the liquid-drop model
    !********************************************************************
    !
    !  defines surface energy (total)
    !
    crust%E_surf = crust%alpSurf * inpvar%Acl**CST_p23  
    !
    !  defines total coulomb energy (Direct and exchange terms)
    crust%E_coul_dir  = crust%alpc_dir * inpvar%Acl**CST_p53
    crust%E_coul_exc  = crust%alpc_exc * inpvar%Acl  
    !  
    crust%E_coul = crust%E_coul_dir - crust%E_coul_exc
    !
    !  defines curvature energy (total) 
    !
    crust%E_curv = crust%alpCurv * inpvar%Acl**CST_p13 
    !
    !     defines pairing energy (total) 
    !
    crust%E_pair = crust%alpPair * inpvar%Acl**(-1._pr/param%aPair_p) 
    ! 
    !  defines center of mass energy (total) 
    !
    crust%E_CoM = 0._pr
    if(param%doModel7.eq.1) crust%E_CoM  = param%aCoM * inpvar%Acl**(-CST_p13) 
    !
    !     defines Wigner energy  (total) 
    !
    crust%E_wig = 0._pr
    if(param%doModel6.eq.1)then  !with wigner 
       !
       crust%E_wig = param%Cwig * param%Vwig * &
            &  dexp(-param%lambdaWig * crust%xi**2) +  & 
            &  param%Vwig2 * dabs(crust%xi) *  &
            &  inpvar%Acl * dexp(- (inpvar%Acl/param%A0wig)**2 )
       !  
    endif
    !  
    !********************************************************************
    !     defines Acl0 from the usual virial theorem
    !********************************************************************
    !
    !  Define Acl_0 : Acl for the case with just surface and coulomb.
    crust%Acl0    = 0.5_pr * crust%alpSurf / crust%alpc_dir 
    crust%A_delta = inpvar%Acl - crust%Acl0
    !
    !********************************************************************
    !  defines bulk cluster properties from the metaModel
    !  set densities : i_denb = ncl and xi = i_xd
    !********************************************************************
    !
    !call metaeos_T0_set_densities(inpvar%ncl,crust%xi,0._pr,GLOBAL_coef_meta,.false.,eosDen_cl)
    !call metaeos_T0_baryons(GLOBAL_coef_meta,eosDen_cl,.false.,.false.,eos_cl_bulk,eosq0)
    call matterBarT0All_setup_matter(inpvar%ncl,crust%xi, .false., coef_meta, den_cl, mattmf_cl, mattpair_cl, mattall_cl)  
    !
    crust%Pcl_bulk   = mattall_cl%pre_b    
    crust%e2acl_bulk = mattall_cl%e2a_b  
    crust%muncl_bulk = mattall_cl%nu_n 
    crust%mupcl_bulk = mattall_cl%nu_p 
    d_E_cl_bulk_d_I  = mattall_cl%nu_np / 2._pr
    !d_E_cl_bulk_d_I  = mattall_cl%mu_np / 2._pr
    !    write(*,*)"thermo (bulk nu) =",mattall_cl%nu_p,mattall_cl%nu_n,mattall_cl%nu_np 
    !
    !********************************************************************   
    !  defines cluster energy:  
    !******************************************************************** 
    ! Ecl0 = just bulk, Coul and Surf
    crust%E_cl_0 = crust%e2acl_bulk * inpvar%Acl + crust%E_coul + crust%E_surf 
    !
    ! Ecl  = just bulk, Coul and Surf + pair + curv + CoM + Wig
    crust%E_cl  = crust%E_cl_0 + crust%E_pair + crust%E_curv + crust%E_CoM + crust%E_wig   
    !
    !write(*,*)"ecl at nb =", GLOBAL_nBar
    !write(*,*)"Eclbulk =", crust%e2acl_bulk * inpvar%Acl
    !write(*,*)"E_coul =", crust%E_coul 
    !write(*,*)"E_surf =", crust%E_surf 
    !write(*,*)
    !write(*,*)"Vcl, u =", crust%Vcl ,crust%u
    !write(*,*)"ne, ncl, Icl =",  crust%ne , inpvar%ncl ,crust%xi
    !********************************************************************
    !     defines function = Virial, to be called and make Virial = 0 
    !********************************************************************
    !
    crust%Virial = 2._pr * crust%E_coul_dir - crust%E_surf - 2._pr * crust%E_curv  &
         & - 3._pr * (1._pr + param%aPair_p)/ param%aPair_p *  crust%E_pair
    !
    !crust%Virial = (2._pr * crust%E_coul_dir - crust%E_surf - 2._pr * crust%E_curv)/inpvar%Acl  &
    ! & - 3._pr * inpvar%Acl * d_ac_d_A  &
    ! & * (crust%fu * inpvar%Acl**CST_p23  * ((1._pr - crust%xi)*2._pr)**CST_p53   &
    ! & + crust%alpc_exc/crust%ac) &
    ! & + 3._pr * inpvar%Acl * d_e2Abulk_d_A
    !     
    !******************************************************************** 
    !  defines cluster pressures
    !********************************************************************
    !
    crust%P_coul =  inpvar%ncl * ( crust%E_coul / (3._pr * inpvar%Acl)  +   & 
         & 0.5_pr * (crust%u**CST_p13 - crust%u) * crust%alpc_dir * inpvar%Acl**CST_p23 / crust%fu + &
         & CST_p13 * crust%alpc_exc * crust%u**CST_p13 / crust%hu ) 
    !
    crust%P_surf = - 2._pr * crust%E_surf * inpvar%ncl / (3._pr * inpvar%Acl)
    !
    crust%P_curv = - crust%E_curv * inpvar%ncl / (3._pr * inpvar%Acl)
    !
    if (param%doModel1.eq.1) then     !with ncl in Esurf
       !
       crust%P_cl = crust%Pcl_bulk + crust%P_coul + crust%P_surf + crust%P_curv
       !    
    elseif (param%doModel1.eq.0) then !with nsat in Esurf
       !
       crust%P_coul =  inpvar%ncl * ( 0.5_pr * (crust%u**CST_p13 - crust%u) * crust%alpc_dir *  &
            & inpvar%Acl**CST_p23 / crust%fu - CST_p13 * crust%alpc_exc * crust%u**CST_p13 / crust%hu ) 
       !
       crust%P_cl  = crust%Pcl_bulk + crust%P_coul
       !
    endif
    !
    !********************************************************************
    !  defines the cluster chemical potentials from the metaModel + CLDM
    !********************************************************************
    !
    !  the derivative of e_unif with respect to xi is related to the mu_np 
    !
    !
    !  derivative of sigma with respect to xi  
    !
    d_sigma_d_I = 0.5_pr * param%pSurf * crust%sigma * ( &
         & (1._pr - crust%Yp)**( -param%pSurf - 1._pr) - crust%Yp**( -param%pSurf - 1._pr) )&
         & / ( crust%Yp**( -param%pSurf) + bSurf + &
         & (1._pr - crust%Yp)**( -param%pSurf) )
    !     
    !  derivative of E_surf with respect to xi
    !
    d_E_surf_d_I = 4._pr * CST_pi * d_sigma_d_I * crust%rcl**2
    !
    !  derivative of E_coul with respect to xi
    !
    d_E_c_dir_d_I = - 2._pr * crust%E_coul_dir / (1._pr - crust%xi) +  &
         & 0.125_pr * crust%ac * (1._pr - crust%xi) * (crust%u - crust%u**CST_p13) * inpvar%Acl**CST_p53
    d_E_c_exc_d_I = crust%E_coul_exc * ( -CST_p43 / (1._pr - crust%xi) + crust%u**CST_p13 /(3._pr * (1._pr - crust%xi) * crust%hu) )
    !
    d_E_coul_d_I = d_E_c_dir_d_I - d_E_c_exc_d_I
    !
    !  derivative of E_curv with respect to xi
    !
    d_E_curv_d_I =  8._pr * CST_pi * crust%r0cl * (param%sigCurv / param%sigSurf) *   &
         &   param%alphaCurv * inpvar%Acl**CST_p13 * ( 0.5_pr * crust%sigma +  &
         &   d_sigma_d_I * (param%betaCurv - (1._pr - crust%xi)/2._pr) ) 
    !
    !  derivative of E_pair with respect to xi
    !
    d_E_pair_d_I = 2._pr * param%aPair_vector * crust%xi * inpvar%Acl**(-1._pr/param%aPair_p)
    !
    !  derivative of total E_cl with respect to xi
    !
    d_E_cl_d_I   = d_E_cl_bulk_d_I * inpvar%Acl + d_E_coul_d_I + d_E_surf_d_I + d_E_curv_d_I
    !
    !  defines chemical potential of isolated nuclei (if no gas, mu_cl=-8MeV at symmetric matter)
    !
    crust%mu_cl_isol_n = crust%E_cl / inpvar%Acl + (1._pr - crust%xi) * d_E_cl_d_I / inpvar%Acl 
    crust%mu_cl_isol_p = crust%E_cl / inpvar%Acl - (1._pr + crust%xi) * d_E_cl_d_I / inpvar%Acl
    !
    ! Define the in-medium n and p chemical potential (that will be corrected if ng != 0, see hereafter)
    crust%mu_cl_n = crust%mu_cl_isol_n
    crust%mu_cl_p = crust%mu_cl_isol_p
    !
    !	write(*,*)"thermo (mu_cl_n):",crust%mu_cl_n,crust%E_cl,d_E_cl_d_I,inpvar%Acl,crust%xi
    !	write(*,*)"thermo (d_E_cl_d_I):",d_E_cl_bulk_d_I, inpvar%Acl, d_E_coul_d_I, d_E_surf_d_I, d_E_curv_d_I
    !
    !********************************************************************
    !  defines gas properties from the metaModel
    !********************************************************************
    !
    crust%e2v_g       = 0._pr
    crust%e2v_g_pair  = 0._pr
    crust%P_g        = 0._pr
    crust%P_g_pair   = 0._pr
    crust%E_Fn        = 0._pr
    crust%mu_g_n      = 0._pr
    crust%mu_g_n_pair = 0._pr
    !
    if (inpvar%ng.gt.0.d0) then
       !
       !  defines neutron gas pressure and chemical potential from the meta model code
       !  set i_denb = ng and xi = 1
       !
       !call metaeos_T0_set_densities(inpvar%ng,1._pr,0._pr,coef_meta,.false.,eosDen_gas)
       !call metaeos_T0_baryons(coef_meta,eosDen_gas,.false.,.false.,eos_gas,eosq0)
       call matterBarT0All_setup_matter(inpvar%ng,1._pr, .false., coef_meta, den_gas, mattmf_gas, mattpair_gas, mattall_gas)  
       !
       crust%e2v_g  = mattall_gas%e2v_b
       crust%P_g    = mattall_gas%pre_b 
       crust%mu_g_n = mattall_gas%nu_n
       dpg_dng = mattall_gas%k_b / 9._pr

       ! neutron Fermi energy in the gas 
       !crust%E_Fn = 0.5_pr * (CST_hbc * den_gas%kf_n)**2._pr /CST_mnc2
       !
       ! include pairing
       !
       if (param%doModel5.eq.1) then
          !
          ! call bulk properties with pairing
          ! 
          !
       endif
       !
       !===============================================================================
       !   define 'dressed' chemical potential of neutrons in the cluster
       crust%mu_cl_n =  crust%mu_cl_isol_n  + crust%P_g / inpvar%ncl 
       crust%mu_cl_p =  crust%mu_cl_isol_p  + crust%P_g / inpvar%ncl 
       !================================================================================'
       !
    endif
    !
    !********************************************************************
    !  defines lepton properties
    !********************************************************************
    !
    ! call meta model to take electron chemical potential in uniform matter 
    !call metaeos_T0_set_densities(GLOBAL_nBar,crust%Itot,0._pr,GLOBAL_coef_meta,.false.,eosDen_l)
    !call metaeos_T0_leptons(GLOBAL_coef_meta,eosDen_l,.false.,eos_l)
    !
    ! no muons, no neutrinos
    n_muon   = 0._pr
    n_nue    = 0._pr
    n_numuon = 0._pr  
    call matterLepT0_setup_coef(coeflep)
    call matterLepT0_setup_matter(fmuon, fneutrino, crust%ne, n_muon, n_nue, n_numuon, coeflep, denLep, mattlep)
    !
    crust%e2a_el     = mattlep%e2n_e*(crust%ne/GLOBAL_nBar)
    crust%p_el       = mattlep%pre_e!*(crust%ne/GLOBAL_nBar)
    crust%mu_el_unif = mattlep%mu_e
    dplep_dne        = mattlep%k_lep / 9._pr
    !
    !  defines chemical potential of the electrons
    !
    dE_coul_dne = crust%E_coul_dir * (1._pr - crust%u**(-CST_p23))/((1._pr - crust%xi) * crust%fu * inpvar%ncl) - &
         &  2._pr * crust%E_coul_exc * crust%u**(-CST_p23) /(3._pr * crust%hu * (1._pr - crust%xi) * inpvar%ncl)     
    crust%mu_el_coul  = 2._pr * crust%ne * dE_coul_dne / ( inpvar%Acl * (1._pr - crust%xi) )
    !
    crust%mu_el = crust%mu_el_unif + crust%mu_el_coul
    !
    !********************************************************************
    !  defines total quantities
    !********************************************************************
    !
    !   total energy per particle and pressure in the crust (cluster + gas + electros) 
    crust%e2a_tot = ( crust%E_cl / crust%VWS + ( 1._pr - inpvar%Acl / (inpvar%ncl * crust%VWS) ) * crust%e2v_g ) &
         & / GLOBAL_nBar + crust%e2a_el 
    ! total pressure
    crust%p_tot  = crust%P_cl + crust%p_el
    ! total energy density
    crust%rho = GLOBAL_nBar * ( crust%e2a_tot + CST_mnc2*(1.0_pr - crust%Yp ) + CST_mpc2*crust%Yp )
    ! total enthalpy
    crust%enthalpy = ( crust%rho + crust%p_tot ) / GLOBAL_nBar
    !

    !********************************************************************
    ! -------- adiabatic index -------------------------
    !********************************************************************
	! define derivative of cluster density w.r.t baryon density
	!
!	if (inpvar%ng.gt.0.0) then 
		! inner crust
!		dncl_dnb = ( 2._pr * GLOBAL_Ye * (1._pr - crust%xi) * inpvar%ng**2.0  ) / &
!			& (2._pr * GLOBAL_nBar *GLOBAL_Ye - (GLOBAL_nBar - inpvar%ng)*(1 - crust%xi))**2.0
	!elseif(npvar%ng.eq.0.0) then
!	else
		! outer crust
!		dncl_dnb = 1._pr / crust%u 
!	endif
	! 
	! define vsc crust
	if (inpvar%ng.gt.0.d0) then 
		! inner crust
		crust%cs2_crust_fr = (dpg_dng + dplep_dne*(crust%ne/GLOBAL_nBar))/crust%enthalpy
		! gamma crust frozen
		crust%gamma_crust_fr = ((1._pr-crust%u)*dpg_dng + dplep_dne*(crust%ne/GLOBAL_nBar))
		! gamma crust frozen, approximat formula, as used in ApJ, 918:79 (32pp), 2021.
		!crust%gamma_crust_fr_approx = (dpg_dng + dplep_dne*(crust%ne/GLOBAL_nBar))
		!
	else
		! outer crust
		crust%cs2_crust_fr = (dplep_dne*(crust%ne/GLOBAL_nBar))/crust%enthalpy
		! gamma frozen
		crust%gamma_crust_fr = (dplep_dne*(crust%ne/GLOBAL_nBar))
		!crust%gamma_crust_fr_approx = crust%gamma_crust_fr
		!
	endif
	!
	! define K UM bulk 
	!
	!K_UM_cl  = mattall_cl%K_b 
	!
	! define derivative of Coulomb pressure
	! 
	!dPcoul_dnb = 4._pr * crust%P_coul * dncl_dnb /(inpvar%ncl * 3._pr) 
	!dPcoul_dnb = 4._pr * crust%P_coul  /(inpvar%ncl * 3._pr) 
	!
	! define derivative of Surface pressure
	! 
	!dPsurf_dnb = - crust%P_surf * dncl_dnb /(inpvar%ncl * 3._pr) 	
	!dPsurf_dnb = - crust%P_surf /(inpvar%ncl * 3._pr) 	
	! 
	! define derivative of Curvature pressure
	! 
	!dPcurv_dnb = 2._pr * crust%P_curv * dncl_dnb /(inpvar%ncl * 3._pr) 	
	!dPcurv_dnb = 2._pr * crust%P_curv  /(inpvar%ncl * 3._pr) 	
	! 
	! define Finite Size pressure K_UM, K_FS, K_e
	! 
	!dPFS_dnb = dPcoul_dnb + dPsurf_dnb + dPcurv_dnb 	
    !
	! define Finite Size incompressibility
	! 
	!K_FS = 9._pr * dPFS_dnb 	
	!
	! define crust incompressibility  	
	! take K_UM from meta-model baryons(bulk), and K_e from electrons
	!crust%K_crust = K_UM_cl + K_FS +K_UM_gas	
	!crust%K_crust = crust%u*(K_UM_cl + K_FS) + (1._pr - crust%u)*K_UM_gas  !+ GLOBAL_Ye * K_e 	
	!	
	! define crust adiabatic index
	! 
	!crust%gamma_crust_fr = (K_UM_gas*(1._pr-crust%u) + (crust%ne/GLOBAL_nBar) * mattlep%k_lep )*GLOBAL_nBar / (9._pr*crust%p_tot)  	
	!crust%gamma_crust_fr = (GLOBAL_nBar/crust%p_tot )*(crust%ne/GLOBAL_nBar) * mattlep%k_lep )*GLOBAL_nBar / (9._pr*crust%p_tot)  	
	!
	! define crust sound speed index
	! 
	!crust%cs2_crust = crust%K_crust / ( 9.0_pr * crust%enthalpy )
    !h_crust_b = crust%u * crust%E_cl/inpvar%Acl + mattall_gas%e2a_b * (1._pr - crust%u ) & 
    !   & + (inpvar%ng*CST_mnc2 + inpvar%ncl*(CST_mnc2*(1.0_pr - crust%Yp ) + CST_mpc2*crust%Yp) + crust%P_cl)/GLOBAL_nBar
    !   
	!crust%cs2_crust = crust%K_crust / ( 9.0_pr * h_crust_b ) + mattlep%cs2_lep * crust%ne/GLOBAL_nBar
    !
    !write(*,*)"---- sound speed crust in thermo ----"
    !write(*,*)"  nBar = ",GLOBAL_nBar,"     ng = ",inpvar%ng,"     ne = ",crust%ne
    !write(*,*)"  u = ",crust%u,"     1-u = ",1._pr-crust%u
    !write(*,*)"K_UM_gas*(1-u) =",K_UM_gas*(1._pr-crust%u),"; K_UM_gas =",K_UM_gas   
    !write(*,*)"k_lep*YE =",GLOBAL_Ye * mattlep%k_lep,  (crust%ne/GLOBAL_nBar) * mattlep%k_lep
    !write(*,*)"k_lep =",mattlep%k_lep ,"; Ye =",GLOBAL_Ye,crust%ne/GLOBAL_nBar,crust%Yp
    !write(*,*)"gamma_crust_fr = ",crust%gamma_crust_fr
    !write(*,*)"dncl_dnb num =",  ( 2._pr * GLOBAL_Ye * (1._pr - crust%xi) * inpvar%ng**2.0  ) 
    !write(*,*)"dPcoul_dnb, dPsurf_dnb, dPcurv_dnb =", dPcoul_dnb,dPsurf_dnb, dPcurv_dnb
    !write(*,*)"e2v_g =",  crust%e2v_g 
    !write(*,*)"e2a_el =",  crust%e2a_el
    !write(*,*)"eos:",crust%p_tot,crust%e2a_tot,crust%rho
    !write(*,*)"pre:",crust%P_cl ,crust%p_el
    !if(abs(crust%P_cl).lt.1.e-7)stop 
  end subroutine neutronStar_thermo


  !---------------------
  subroutine neutronStar_pasta(pastaIn,pastaOut)

    use spl;
    !
    ! =====================
    ! Routine to calculate the pasta phase.
    ! intermediate region between the end of the inner crust and beginning of core
    ! =====================
    !
    implicit none
    !   input variables
    TYPE (neutronStar_pastaInputs), intent(in)    :: pastaIn
    !   output variables
    TYPE (neutronStar_pastaOutputs), intent(out)  :: pastaOut
    !   local variables
    real (kind=pr), dimension(:), allocatable :: help,au
    real (kind=pr)                            :: p_i,p_f,delta_mu 
    real (kind=pr),dimension(1)               :: pCross,res_Nb_cl,res_Nb_unif
    real (kind=pr),dimension(10000)           :: res_cl, res_unif,x_p
    integer                                   :: i, iCross

    allocate(help(10000)); allocate(au(10000));

    p_i = max(pastaIn%xunif(1),pastaIn%xcl(1))
    p_f = min(pastaIn%xunif(pastaIn%ipmax),pastaIn%xcl(pastaIn%ipmax))
    write(*,*)'p_i,p_f',p_i,p_f
    ! write(*,*)'pasta',i,x_p(i),res_cl(i),res_unif(i),delta_mu

    do i=1,10000 
       x_p(i) = p_i + (i-1)*(p_f-p_i)/9999 
       !   	write(*,*)i,xunif(i),yunif(i),xcl(i),ycl(i)
    enddo

    call spls3(pastaIn%xunif,pastaIn%yunif,pastaIn%ipmax,x_p,res_unif,10000,help,au,1,0)
    call spls3(pastaIn%xcl,pastaIn%ycl,pastaIn%ipmax,x_p,res_cl,10000,help,au,1,0)

    do i = 1,10000
       delta_mu = res_cl(i) - res_unif(i)
       if (delta_mu.gt.0.0) exit
       !write(18,*)i,res_cl(i),res_unif(i)
    enddo
    iCross = i - 1
    pCross(1) = x_p(iCross)

    call spls3(pastaIn%xcl,pastaIn%xNb,pastaIn%ipmax,pCross,res_Nb_cl,1,help,au,1,0)
    call spls3(pastaIn%xunif,pastaIn%xNb,pastaIn%ipmax,pCross,res_Nb_unif,1,help,au,1,0)
    pastaOut%Nb_cl = res_Nb_cl(1)
    pastaOut%Nb_unif = res_Nb_unif(1)

    do i = 1, 10000
       if (pastaIn%xcl(i) - x_p(iCross).gt.0.0) exit	
    enddo
    pastaOut%ip_cl = i - 1 

    do i = pastaOut%ip_cl, 10000
       if (pastaIn%xunif(i) - x_p(iCross).gt.0.0) exit	
    enddo
    pastaOut%ip_unif = i - 1 
    deallocate(help,au)
    write(*,*)'Pasta: Nb_cl,Nb_unif,delta n =',pastaOut%Nb_cl,pastaOut%Nb_unif,(pastaOut%Nb_unif-pastaOut%Nb_cl)
    !  write(15,*)'Transition Surf, Coul + Curv:'
    ! write(16,*)'Transition Surf, Coul + Curv:'
    !  write(15,*)'Nb_cl,Nb_unif,delta n =',pastaOut%Nb_cl,pastaOut%Nb_unif,(pastaOut%Nb_unif-pastaOut%Nb_cl)

    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
  endsubroutine neutronStar_pasta


  !---------------------

  !-----------------------------------------------------------------------


end MODULE neutronStarCore
