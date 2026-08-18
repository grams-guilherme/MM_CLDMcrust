! =============================================================
!
!                        MODULE  modeViCore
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
! Code by Guilherme Grams, Jerome Margueron and Diane Joly
! Date: 28-05-2021
! Latest revision - 28-05-2021
! -------------------------------------------------------------

MODULE modeViCore

  use acc; use cst; use commType;
  use modeViIo;
          
  !
  contains

subroutine modeVi_compute_mode(i_coef_meta, i_beta_muon, i_coeflep, i_coef_fs, i_aInit, i_flags_ns, i_nBVec, i_nDen, o_nsEos_beta, o_nsEos_UM)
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
  TYPE (matterBarT0All_coef),      intent(in)            :: i_coef_meta
  character(len=common_length_max), intent(in)   :: i_beta_muon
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
  !TYPE (nsUnif_eos_outputs), intent(out) :: o_nsEos
  TYPE (neutronStar_eos_outputs), intent(out) :: o_nsEos_beta, o_nsEos_UM
  !
  ! ---------------------
  ! LOCAL VARIABLES 
  ! ---------------------  
  !
  ! Object variables
  TYPE (neutronStar_crust)        :: crustGS, crustBeta, crust28, crust40, crust50
  TYPE (neutronStar_crust)        :: crustGS0, crustBeta0
  TYPE (matterBetaT0_den)      :: denbeta
  TYPE (matterBarT0All_den)    :: eosDen_unif
  TYPE (matterBarT0All_thermo) :: mattall
  TYPE (matterLepT0_thermo)    :: mattlep
  TYPE (matterBetaT0_thermo)   :: mattbeta, mattbeta0
  TYPE (neutronStar_UnifiedEoS)   :: uMEosUM, uMEosBeta, uMEosGS
  TYPE (neutronStar_pastaInputs)  :: pastaIn
  TYPE (neutronStar_pastaOutputs) :: pastaOut
  !
  real (kind=pr) ,dimension(4)      :: varBeta, var28, var40, var50, varGS, varGS0
  !real (kind=pr),dimension(:),allocatable    :: nBVec
  real (kind=pr),dimension(:,:),allocatable  :: unifVec
  !
  real (kind=pr)            :: previous_xdunif
  !
  ! density to start GS calculation
  !
  real (kind=pr), parameter :: den_GS =  1.0d-2
  !
  integer        :: ifirst
  integer        :: iGSsol, flagdoGS
  integer        :: ifailBeta, ifail28, ifail40, ifail50
  integer        :: ip, iz, id, idMax
!  integer        :: iden, iz, ip, ipmax, ip_cl,ip_unif, ii
  integer        :: flagOuterCrustBeta, flagOuterCrustGS
  integer        :: flagCrust
  real (kind=pr) :: AclBeta, nclBeta, YeBeta, ngBeta, ZclBeta
  real (kind=pr) :: ZclBeta0
  real (kind=pr) :: Zcl, Acl, ncl, Ye, ng
  real (kind=pr) :: e2a_min
  integer        :: ZclGS
  integer        :: ibeta
  ! loop variables 
  integer        :: NPOINT
  real (kind=pr) :: den_step_log, den_step_lin, den_step_core, nBar, nBar0
  ! Maxwell construction
  real (kind=pr) :: xh
  real (kind=pr) :: rho_Mw, pres_Mw, mu_n_Mw, cs_Mw, enth_Mw
  integer        :: i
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
  if (neutronStar_lverb) write(*,*)" Crust EOS:"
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
  ! Open output files
  !
  ! Results:
  !open(unit=22,file="../res/nsUnif-v1.1/CrustBeta-"//trim(nsUnif_inp%nucEP)//"-FS"//cFS1//"-Fit-"//trim(cFit)//".out",status="unknown")
  ! EOS:
  !open(unit=60,file= "../res/nsUnif-v1.1/EoS-Unif-"//trim(nsUnif_inp%nucEP)//".out",status="unknown")
  !open(unit=71,file= "../res/nsUnif-v1.1/thermo-Beta-"//trim(nsUnif_inp%nucEP)//"-FS"//cFS1//"-Fit"//trim(cFit)//".out",status="unknown")!save  beta here
  ! Phase transition properties:
  !open(unit=91,file="../res/nsUnif-v1.1/phase_transitions-"//trim(nsUnif_inp%nucEP)//"-FS"//cFS1//"-Fit"//trim(cFit)//".out",status="unknown")
  !
  !write(60,*)"#   nB(fm-3),  p_tot_Unif (MeV/fm^3), mu_n_unif (MeV), E/A_unif (MeV), rhoUnif (MeV), cs, E/A_lep (MeV)"                
  !write(71,*)"#   nB(fm-3),  E/A_tot (MeV/fm^3), press_tot (MeV/fm^3), mu_n_beta (MeV), cs. E/A_el (MeV), E/A_gas (MeV)"                
  !write(22,*)"#   nB(fm-3), Acl, Zcl, Icl, Itot, Ye, u, E/A_cl (MeV), E/A_bulk (MeV), E/A_coul (MeV), E/A_surf (MeV), E/A_curv (MeV)"                    
  !
  ! ============================
  ! loop on baryon density 
  ! ============================
  !
  ifirst = 0
  !
  loopDen: do id = 1, i_nDen
        !
        !write(*,*)'========init loop calc================='
        !GLOBAL_nBar = nBVec(id) i_nBVec(i_nDen)
        GLOBAL_nBar = i_nBVec(id)
        if (neutronStar_lverb) write(*,'(a15,5e10.4)')"nBar = ",GLOBAL_nBar
        !
        ! uniform matter quantities
        !
        if (neutronStar_lverb) write(*,*)"**** Uniform matter properties **** "
        !call metaeos_T0_beta_npe(GLOBAL_nBar,previous_xdunif,coef_meta,.false.,eosDen_unif,ibeta)
        !previous_xdunif = eosDen_unif%xd
        !call metaeos_T0_baryons(coef_meta,eosDen_unif,.false.,.false.,eos_unif_b,eosq0)
        !call metaeos_T0_leptons(coef_meta,eosDen_unif,.false.,eos_unif_lep)
        !call metaeos_T0_Photons(eosDen_unif,.false.,eosp0)
        !call metaeos_T0_all(coef_meta,eosDen_unif,.false.,eos_unif_b,eosq0,eos_unif_lep,eosp0,eos_unif)
        call matterBetaT0_setup_matter(GLOBAL_nBar, previous_xdunif, i_beta_muon, i_coef_meta, &
            & i_coeflep, denbeta, mattall, mattlep, mattbeta)        !
        previous_xdunif = denbeta%d_nuc
        !
        !write(*,*)'unif matt =',i_beta_muon,i_coeflep%e_type
        write(*,*)'unif (in NS) = e2a, pre, rho '
        write(*,*)'mattbeta_nuc =',mattbeta%e2a_nuc,mattbeta%pre_nuc,mattbeta%rho_nuc
        write(*,*)'mattbeta_b =',  mattbeta%e2a_b,  mattbeta%pre_b,  mattbeta%rho_b
        !write(*,*)'mattall nuc =', mattall%e2a_nuc, mattall%pre_nuc, mattall%rho_nuc
        !write(*,*)'mattall_b =',   mattall%e2a_b,   mattall%pre_b,   mattall%rho_b
        uMEosUM%eos(1,id)  = GLOBAL_nBar
        uMEosUM%eos(2,id)  = mattbeta%rho_b * CONV_MeV_fm3_to_g_cm3      ! total energy density in g.cm-3
        uMEosUM%eos(3,id)  = mattbeta%pre_b * CONV_MeV_fm3_to_dyn_cm2    ! pressure in dyn.cm 2
        uMEosUM%eos(4,id)  = mattbeta%cs2_b
        uMEosUM%eos(5,id)  = mattbeta%h_b
        !
        uMEosUM%eos2(1,id)  = mattbeta%nu_n
        uMEosUM%eos2(2,id)  = mattbeta%rho_b
        uMEosUM%eos2(3,id)  = mattbeta%pre_b
        uMEosUM%eos2(4,id)  = 0._pr
        if (id.ne.1) uMEosUM%eos2(4,id) = (mattbeta%pre_b - mattbeta0%pre_b) / (mattbeta%rho_b - mattbeta0%rho_b)
        !
        ! For our analysis:
        write(60,*)GLOBAL_nBar,mattbeta%pre_b,mattbeta%nu_n,mattbeta%e2a_b,mattbeta%rho_b,mattbeta%cs2_b,mattlep%e2n_e
        !write(60,*)GLOBAL_nBar,eos_unif%p,eos_unif_b%mu_n,eos_unif%e2a,eos_unif%rho,eos_unif%cs,eos_unif_lep%e2a_e
        !
        ! non-uniform matter: beta and fixed Z (shell)
        !     
        if (flagCrust.eq.1) then ! calculate clusterized matter while eClBeta < eUnif
           !
           ! beta equilibrium
           !
           if (neutronStar_lverb) write(*,*)"**** Beta equilibrium matter properties"
           call neutronStar_compute_eos_umeos_beta(i_coef_meta,i_coef_fs,flagOuterCrustBeta,varBeta,crustBeta,ifailBeta)
           !call neutronStar_compute_eos_umeos_beta(neutronStar_inp,neutronStar_param,flagOuterCrustBeta,varBeta,crustBeta,ifailBeta)
           !
           crustGS = crustBeta ! if nb < 0.01 Ground State is Beta-eq
           AclBeta = varBeta(1)
           nclBeta = varBeta(2)
           YeBeta  = varBeta(3)
           ngBeta  = varBeta(4)
           ZclBeta = YeBeta * AclBeta * ( 1._pr - ngBeta / nclBeta ) / ( 1._pr - ngBeta / GLOBAL_nBar )
           if (neutronStar_lverb) write(*,*)' *********** crust properties ***********'
           if (neutronStar_lverb) write(*,'(a15,5f14.2)')'Acl, Zcl, Ye =',AclBeta,ZclBeta,YeBeta
           if (neutronStar_lverb) write(*,'(a15,5e10.3)')'  ncl, ng    =',nclBeta,ngBeta
           if (neutronStar_lverb) write(*,'(a19,10f14.5)')"e_totCrust, e_totUM =",crustBeta%e2a_tot,mattbeta%e2a_b
           if (neutronStar_lverb) write(*,'(a19,10f14.5)')"e_cl, e_bulk =",crustBeta%E_cl/AclBeta,crustBeta%e2acl_bulk
           if (neutronStar_lverb) write(*,'(a19,10f14.5)')"e_coul, e_surf =",crustBeta%E_coul/AclBeta,crustBeta%E_surf/AclBeta
           if (neutronStar_lverb) write(*,'(a19,10f14.5)')"mu_n, mu_p =",crustBeta%mu_cl_n,crustBeta%mu_cl_p
           if (neutronStar_lverb) write(*,'(a19,5e10.3)')"e2a_e, p_e =",mattlep%e2n_e,mattlep%pre_e
           if (neutronStar_lverb) write(*,*)
           !
           ! Store unified EOS properties at beta equilibrium:
           !
           if (ifailBeta.eq.0) then
              !
              uMEosBeta%eos(1,id)  = GLOBAL_nBar
              uMEosBeta%eos(2,id)  = crustBeta%rho * CONV_MeV_fm3_to_g_cm3         ! total energy density in g.cm-3
              uMEosBeta%eos(3,id)  = crustBeta%p_tot * CONV_MeV_fm3_to_dyn_cm2     ! pressure in dyn.cm 2
              uMEosBeta%eos(4,id) = 0._pr
              if (id.ne.1) uMEosBeta%eos(4,id) = (crustBeta%p_tot - crustBeta0%p_tot) / (crustBeta%rho - crustBeta0%rho)
              uMEosBeta%eos(5,id) = crustBeta%enthalpy
              !
              uMEosBeta%eos2(1,id)  = crustBeta%mu_cl_n
              uMEosBeta%eos2(2,id)  = crustBeta%rho
              uMEosBeta%eos2(3,id)  = crustBeta%p_tot
              uMEosBeta%eos2(4,id)  = uMEosBeta%eos(4,id)
              !
              ! For our analysis:
              write(71,*)GLOBAL_nBar, crustBeta%e2a_tot, crustBeta%p_tot, crustBeta%mu_cl_n, uMEosBeta%eos(4,id), &
				   & crustBeta%e2a_el, crustBeta%e2v_g / GLOBAL_nBar
              write(22,*)GLOBAL_nBar, AclBeta, ZclBeta, crustBeta%xi, (1._pr - 2._pr *  YeBeta), &
                   &  YeBeta, crustBeta%u, crustBeta%E_cl/AclBeta, crustBeta%e2acl_bulk, crustBeta%E_coul/AclBeta,&
                   &  crustBeta%E_surf/AclBeta, crustBeta%E_curv/AclBeta
              !
              uMEosGS = uMEosBeta
              !
           endif
           !
           ! outer/inner crust transition: check the sign of the chemical potential
           !
           if (crustBeta%mu_cl_n.ge.0._pr.and.flagOuterCrustBeta.eq.1) then
              !
              if (neutronStar_lverb) write(*,*)
              if (neutronStar_lverb) write(*,*)'END OF OUTER CRUST BETA'
              if (neutronStar_lverb) write(*,*)'mu_cl_n > 0: GO TO INNER CRUST: CLUSTER + GAS'
              if (neutronStar_lverb) write(*,*)'GLOBAL_nBar:',nBar0,'Ye:',YeBeta,'mu_cl_n:',crustBeta0%mu_cl_n
              if (neutronStar_lverb) write(*,*)
              write(91,*)"# Outer-Inner Crust Transition (beta):"
              write(91,*)"# nB_inner =", nBar0,"fm-3,"," rho =",crustBeta0%rho,&
                   & "MeV fm3,"," p =",crustBeta0%p_tot,"MeV fm3" ," mu_cl_n =",crustBeta0%mu_cl_n,"MeV"
              write(91,*)
              write(71,*)"# Inner-outer Crust Transition:"
              !
              ! store TOV outputs, nb and rho drip
              !
              uMEosUM%nb_drip  = nBar0
              uMEosUM%rho_drip = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3 
              uMEosBeta%nb_drip  = nBar0
              uMEosBeta%rho_drip = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3 
              uMEosGS%nb_drip    = nBar0
              uMEosGS%rho_drip   = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3
              !
              ! exit outercrust
              flagOuterCrustBeta = 0 ! 1 = do outer crust, 0 = do inner crust
              ! initilize the gas density
              varBeta(4) = 1.d-3 * GLOBAL_nBar
              !stop
              !
           endif
           !
           ! crust-core transition (in beta equilibrium): in terms of E/A 
           !
           if (crustBeta%e2a_tot.gt.mattbeta%e2a_b) then
              !
              if (neutronStar_lverb) write(*,*)'end of inner crust' 
              if (neutronStar_lverb) write(*,*)'enter core at nb0=',nbar0,'exit crust'
              if (neutronStar_lverb) write(*,*)'  b- e_unif_tot0 =',mattbeta0%e2a_b,'e_unif_tot =',mattbeta%e2a_b
              if (neutronStar_lverb) write(*,*)'nuc- e_unif_tot0 =',mattbeta0%e2a_nuc,'e_unif_tot =',mattbeta%e2a_nuc
              if (neutronStar_lverb) write(*,*)'eBeta0 =',crustBeta0%e2a_tot,'eBeta =',crustBeta%e2a_tot
              write(91,*)"# Crust-Core Transition beta:	"
              write(91,*)"# nBbeta =", nBar0,"fm-3."," rho =",crustBeta0%rho, " Zbeta =",ZclBeta0, &
                   & "MeV fm3,"," p =",crustBeta0%p_tot,"MeV fm3"," mu_cl_n =",crustBeta0%mu_cl_n,"MeV"
              write(71,*)"# Crust-Core Transition:"
              !
              !stop
              ! store outputs to TOV
              uMEosUM%i_cc   = id
              uMEosUM%nb_cc  = nBar0
              uMEosUM%rho_cc = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3  
              uMEosUM%nb_pasta  = nBar0
              uMEosUM%nb_core   = nBar0
              uMEosUM%rho_pasta = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3
              uMEosUM%rho_core  = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3
              !
              uMEosBeta%i_cc   = id
              uMEosBeta%nb_cc  = nBar0
              uMEosBeta%rho_cc = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3  
              uMEosBeta%nb_pasta  = nBar0
              uMEosBeta%nb_core   = nBar0
              uMEosBeta%rho_pasta = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3
              uMEosBeta%rho_core  = crustBeta0%rho * CONV_MeV_fm3_to_g_cm3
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
                    call neutronStar_compute_eos_umeos_GS(i_coef_meta,i_coef_fs,flagdoGS,flagOuterCrustGS,Zcl,var28,crust28,ifail28)
                    !call neutronStar_compute_eos_umeos_GS(neutronStar_inp,neutronStar_param,flagOuterCrustGS,Zcl,var28,crust28,ifail28)
                    if (neutronStar_lverb) write(*,*)'Z28: E/A=',crust28%e2a_tot 
                    Acl = var28(1)
                    ncl = var28(2)
                    Ye = var28(3)
                    ng = var28(4)
                    if (ifail28.eq.0) write(28,*)GLOBAL_nBar,Acl,Zcl,crust28%xi,(1._pr-2._pr*Ye),Ye,crust28%u, &
                         &  crust28%E_cl/Acl,crust28%e2acl_bulk,crust28%E_coul/Acl,&
                         &  crust28%E_surf/Acl,crust28%E_curv/Acl, &
                         &  crust28%p_tot,crust28%mu_cl_n, crust28%e2a_tot
                    !
                 elseif (iz.eq.2) then
                    !
                    Zcl = 40._pr
                    if (ifirst.eq.1.or.ifail40.eq.1) var40 = varBeta
                    call neutronStar_compute_eos_umeos_GS(i_coef_meta,i_coef_fs,flagdoGS,flagOuterCrustGS,Zcl,var40,crust40,ifail40)
                    !call neutronStar_compute_eos_umeos_GS(neutronStar_inp,neutronStar_param,flagOuterCrustGS,Zcl,var40,crust40,ifail40)
                    if (neutronStar_lverb) write(*,*)'Z40: E/A=',crust40%e2a_tot 
                    Acl = var40(1)
                    ncl = var40(2)
                    Ye = var40(3)
                    ng = var40(4)
                    if (ifail40.eq.0) write(40,*)GLOBAL_nBar,Acl,Zcl,crust40%xi,(1._pr-2._pr*Ye),Ye,crust40%u, &
                         &  crust40%E_cl/Acl,crust40%e2acl_bulk,crust40%E_coul/Acl,&
                         &  crust40%E_surf/Acl,crust40%E_curv/Acl, &
                         &  crust40%p_tot,crust40%mu_cl_n, crust40%e2a_tot
                    !
                 elseif (iz.eq.3) then
                    !
                    Zcl = 50._pr
                    if (ifirst.eq.1.or.ifail50.eq.1) var50 = varBeta
                    call neutronStar_compute_eos_umeos_GS(i_coef_meta,i_coef_fs,flagdoGS,flagOuterCrustGS,Zcl,var50,crust50,ifail50)
                    !call neutronStar_compute_eos_umeos_GS(neutronStar_inp,neutronStar_param,flagOuterCrustGS,Zcl,var50,crust50,ifail50)
                    if (neutronStar_lverb) write(*,*)'Z50: E/A=',crust50%e2a_tot 
                    Acl = var50(1)
                    ncl = var50(2)
                    Ye = var50(3)
                    ng = var50(4)
                    if (ifail50.eq.0) write(50,*)GLOBAL_nBar,Acl,Zcl,crust50%xi,(1._pr-2._pr*Ye),Ye,crust50%u, &
                         &  crust50%E_cl/Acl,crust50%e2acl_bulk,crust50%E_coul/Acl,&
                         &  crust50%E_surf/Acl,crust50%E_curv/Acl, &
                         &  crust50%p_tot,crust50%mu_cl_n, crust50%e2a_tot
                    !
                 endif
                 !
              enddo
              !
              !	check the lower energy among different shells
              !
              if (neutronStar_lverb) write(*,*)"**** GS for fixed Z matter properties"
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
              if (neutronStar_lverb) write(*,*)'Z(GS), Z(Beta), E/A(GS and unif) =',ZclGS, ZclBeta, crustGS%e2a_tot, mattbeta%e2a_b 
              if (neutronStar_lverb) write(*,*)'energies, 28, 40, 50, Beta =',crust28%e2a_tot,crust40%e2a_tot,crust50%e2a_tot,crustBeta%e2a_tot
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
                 write(90,*)GLOBAL_nBar,crustGS%e2a_tot, ZclGS, varGS(1), crustGS%p_tot, crustGS%mu_cl_n
                 !
              endif
              !
              ! check the sign of the chemical potential for the outer / inner crust transition
              !
              if (crustGS%mu_cl_n.ge.0._pr.and.flagOuterCrustGS.eq.1) then
                 if (neutronStar_lverb) write(*,*)
                 if (neutronStar_lverb) write(*,*)'END OF OUTER CRUST SHELL'
                 if (neutronStar_lverb) write(*,*)'mu_cl_n > 0: GO TO INNER CRUST: CLUSTER + GAS'
                 if (neutronStar_lverb) write(*,*)'GLOBAL_nBar:',nBar0,'Ye:',varGS0(3),'mu_cl_n:',crustGS0%mu_cl_n
                 if (neutronStar_lverb) write(*,*)
                 write(91,*)"# Outer-Inner Crust Transition (shell):"
                 write(91,*)"# nB_inner =", nBar0,"fm-3,"," rho =",crustGS0%rho,&
                      & "MeV fm3,"," p =",crustGS0%p_tot,"MeV fm3" ," mu_cl_n =",crustGS0%mu_cl_n,"MeV"	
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
              write(73,*)uMEosGS%eos(:,id)
              ! for our own analysis:
              write(72,*)GLOBAL_nBar, crustGS%rho, crustGS%p_tot, crustGS%mu_cl_n, uMEosGS%eos(4,id)
           endif
           !
           if (iGSsol.eq.0.and.GLOBAL_nBar.gt.0.012) then !Save quantities to pasta phase
              pastaIn%yunif(ip)   = uMEosUM%eos2(1,id) !eos_unif%mu_n
              pastaIn%rhounif(ip) = uMEosUM%eos2(2,id) !eos_unif%rho
              pastaIn%xunif(ip)   = uMEosUM%eos2(3,id) !eos_unif%p
              pastaIn%csunif(ip)  = uMEosUM%eos2(4,id) !eos_unif%cs
              pastaIn%enthunif(ip)= uMEosUM%eos(5,id) !enthalpy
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
              write(22,*)GLOBAL_nBar,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.
              ! complete with uniform matter:
              write(71,*)GLOBAL_nBar, mattbeta%e2a_b, mattbeta%pre_b, mattbeta%mu_n, mattbeta%cs2_b, mattlep%e2n_e, 0.
              !
              uMEosBeta%eos(:,id)  = uMEosUM%eos(:,id)
              uMEosBeta%eos2(:,id) = uMEosUM%eos2(:,id)
			  !
        endif
        !
        ! Store the previous iteration quantities
        !
        nBar0      = GLOBAL_nBar
        crustBeta0 = crustBeta
        crustGS0   = crustGS
        mattbeta0  = mattbeta
        varGS0     = varGS
        ZclBeta0   = ZclBeta
        !
        !write(*,*)		
        !
  enddo loopDen
  !
  ! store maximum density and rho
  uMEosBeta%nb_max  = uMEosBeta%eos(1,i_nDen)
  uMEosBeta%rho_max = uMEosBeta%eos(2,i_nDen)  
  uMEosUM%nb_max    = uMEosUM%eos(1,i_nDen)
  uMEosUM%rho_max   = uMEosUM%eos(2,i_nDen)  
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
  ! Calculate the crust-core phase transition properties
  !
  pastaIn%ipmax = ip - 1
  !     do ip=1, pastaIn%ipmax
  !        write(*,*)ip, pastaIn%xNb(ip), pastaIn%xunif(ip), pastaIn%yunif(ip), pastaIn%xcl(ip), pastaIn%ycl(ip) 
  !     enddo
  !calculate pasta if shells (fixed Z)
  if (flagdoGS.eq.1) then
     call neutronStar_pasta(pastaIn,pastaOut)
  endif
  !
  ! save densities and energies of pasta
  uMEosGS%nb_pasta  = pastaOut%Nb_cl
  uMEosGS%nb_core   = pastaOut%Nb_unif
  uMEosGS%rho_pasta = pastaIn%rhocl(pastaOut%ip_cl)*CONV_MeV_fm3_to_g_cm3
  uMEosGS%rho_core  = pastaIn%rhounif(pastaOut%ip_unif)*CONV_MeV_fm3_to_g_cm3
  uMEosGS%rho_cc    = pastaIn%rhounif(pastaOut%ip_unif)*CONV_MeV_fm3_to_g_cm3
  !
  ! Maxwell construction
  !
  do ip = 1, pastaIn%ipmax
     id = pastaIn%idshift + ip
     if (pastaIn%xNb(ip).le.pastaOut%Nb_cl) then
        !write(73,*)pastaIn%xNb(ip), pastaIn%rhocl(ip)*CONV_MeV_fm3_to_g_cm3, pastaIn%xcl(ip)*CONV_MeV_fm3_to_dyn_cm2, pastaIn%cscl(ip), pastaIn%enthcl(ip)
        !write(72,*)pastaIn%xNb(ip), pastaIn%rhocl(ip), pastaIn%xcl(ip), pastaIn%ycl(ip), pastaIn%cscl(ip)
        !
        uMEosGS%eos(1,id)  = pastaIn%xNb(ip)
        uMEosGS%eos(2,id)  = pastaIn%rhocl(ip)   *  CONV_MeV_fm3_to_g_cm3   ! total energy density in g.cm-3
        uMEosGS%eos(3,id)  = pastaIn%xcl(ip) * CONV_MeV_fm3_to_dyn_cm2  ! pressure in dyn.cm 2
        uMEosGS%eos(4,id)  = pastaIn%cscl(ip)
        uMEosGS%eos(5,id)  = pastaIn%enthcl(ip)
        uMEosGS%eos2(1,id) = pastaIn%ycl(ip)
        uMEosGS%eos2(2,id) = pastaIn%rhocl(ip)
        uMEosGS%eos2(3,id) = pastaIn%xcl(ip)
        uMEosGS%eos2(4,id) = pastaIn%cscl(ip)
        !
     elseif (pastaIn%xNb(ip).ge.pastaOut%Nb_unif) then
        !write(73,*)pastaIn%xNb(ip), pastaIn%rhounif(ip)*CONV_MeV_fm3_to_g_cm3, pastaIn%xunif(ip)*CONV_MeV_fm3_to_dyn_cm2, pastaIn%csunif(ip), pastaIn%enthunif(ip)
        !write(72,*)pastaIn%xNb(ip), pastaIn%rhounif(ip), pastaIn%xunif(ip), pastaIn%yunif(ip), pastaIn%csunif(ip)
        !
        uMEosGS%eos(1,id)  = pastaIn%xNb(ip)
        uMEosGS%eos(2,id)  = pastaIn%rhounif(ip)   *  CONV_MeV_fm3_to_g_cm3   ! total energy density in g.cm-3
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
        !write(73,*)pastaIn%xNb(ip), rho_Mw*CONV_MeV_fm3_to_g_cm3, pres_Mw*CONV_MeV_fm3_to_dyn_cm2, cs_Mw, enth_Mw
        !write(72,*)pastaIn%xNb(ip), rho_Mw, pres_Mw, mu_n_Mw, cs_Mw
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
     !
     ! For the TOV input file:
     !write(73,*)uMEosUM%eos(:,id)
     ! for our own analysis:
     !write(72,*)uMEosUM%eos(1,id),uMEosUM%eos2(2,id),uMEosUM%eos2(3,id),uMEosUM%eos2(1,id),uMEosUM%eos2(4,id) 
     !write(72,*)GLOBAL_nBar, crustGS%rho, crustGS%p_tot, crustGS%mu_cl_n, uMEosGS%eos(4,id)
     !
     uMEosGS%eos(:,id)  = uMEosUM%eos(:,id)
     uMEosGS%eos2(:,id) = uMEosUM%eos2(:,id)
     !
     if(uMEosUM%eos(1,id).gt.i_nBVec(i_nDen))exit
     !
  enddo
  !
  uMEosGS%nb_max  = uMEosGS%eos(1,id)
  uMEosGS%rho_max = uMEosGS%eos(2,id)
  !
  !
  if (flagdoGS.eq.1) then
     write(91,*)"# Crust-Core Transition with shells :"
     write(91,*)"# nB_pasta =", pastaOut%Nb_cl,"fm-3 ,"," nB_core =",pastaOut%Nb_unif,"fm-3,", " p_cross =",&
          & pastaIn%xcl(pastaOut%ip_cl),"MeV fm3,"," mu_n_cross =",pastaIn%ycl(pastaOut%ip_cl),"MeV fm3" 
  endif
  !
  close(22); close(28); close(40); close(50)
  close(60)
  close(70); close(71); close(72); close(73)
  close(90); close(91)
  !close(110); close(120)
 ! deallocate(nBVec)
  !
  ! Defined EosLog output
  !
  do i = 1, 5
     uMEosUM%eosLog(i,:)   = log10( uMEosUM%eos(i,:) )
     uMEosBeta%eosLog(i,:) = log10( uMEosBeta%eos(i,:) )
     uMEosGS%eosLog(i,:)   = log10( uMEosGS%eos(i,:) )
  enddo
  ! redefine cs in linear scale
  !uMEosUM%eosLog(4,:)   = uMEosUM%eos(4,:)
  !uMEosBeta%eosLog(4,:) = uMEosBeta%eos(4,:)
  !uMEosGS%eosLog(4,:)   = uMEosGS%eos(4,:)
  !
  ! call subroutine to convert object to interface with TOV solver
  ! 
  ! Define situation for the convertion: beta, GS or UM
  write(*,*)"Convert UM"
  call neutronStar_convert_tov(uMEosUM,o_nsEos_UM)
  write(*,*)"Convert Beta"  
  call neutronStar_convert_tov(uMEosBeta,o_nsEos_beta)
  !write(*,*)"Convert GS"
  !call neutronStar_convert_tov(uMEosGS,nseosGS)
  !
  ! =====================
  ! END ROUTINE
  ! =====================
  !
end subroutine modeVi_compute_mode



subroutine modeVi_compute_mode_omega(uMEos,nseos)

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
  !
  ! Build the mesh in density
  !
  NPOINTLOG = 100
  den_step_log = ( log10(uMEos%nb_pasta) - log10(uMEos%eos(1,1)) ) /(NPOINTLOG-1)
  den_step_lin  = 0.01
  !
  nseos%ndata = NPOINTLOG + (uMEos%eos(1,uMEos%ndata)-uMEos%nb_pasta)/den_step_lin
  write(*,*)NPOINTLOG,uMEos%eos(1,uMEos%ndata),uMEos%nb_pasta,den_step_lin
  !
  ! store number of data points 
  !	
  do id = 1, NPOINTLOG
     nseos%EosLog(1,id) = log10(uMEos%eos(1,1)) + (id - 1)*den_step_log
  enddo
  !
  do id = NPOINTLOG + 1, nseos%ndata
     den = uMEos%nb_pasta + den_step_lin*( id - NPOINTLOG )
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
  do id = NPOINTLOG-5, nseos%ndata
     !
     if (nseos%EosLog(2,id).le.uMEos%rho_cc) then
        nseos%i_cc = id
!        nseos%rho_cc = nseos%EosLog(1,id)
     else
        exit
     end if
  enddo
  !
  nseos%rho_cc   = uMeos%rho_cc
  nseos%rho_drip = uMeos%rho_drip 
  nseos%rho_max  = 10**nseos%EosLog(2,nseos%ndata)
  nseos%denb_max = 10**nseos%EosLog(1,nseos%ndata)
  !
  write(*,*)'# quantities to tov:'    
  write(*,*)'# ndata                    = ', nseos%ndata
  write(*,*)'# rho_drip                 = ', nseos%rho_drip
  write(*,*)'# rho_cc    (crust-core)   = ', nseos%rho_cc    
  write(*,*)'# i_cc                     = ', nseos%i_cc
  write(*,*)'# denb_max                 = ', nseos%denb_max
  write(*,*)'# rho_max                  = ', nseos%rho_max
  !
  deallocate(help,au) 
  !  
  ! calculate the sound velocity using spline routine: vs2 = dP / drho
  ! 
  allocate(help(nseos%ndata)); allocate(au(nseos%ndata)); allocate(res_data(nseos%ndata))
  call spls3(nseos%eosLog(2,:),nseos%eosLog(3,:),nseos%ndata,nseos%eosLog(2,:),res_data(:),nseos%ndata,help,au,2,0)
  nseos%EosLog(4,:) = res_data(:) * 10.**nseos%eosLog(3,:) / ( 10.**nseos%eosLog(2,:) * CST_clight**2 )
  nseos%EosLog(4,:) = log10(nseos%EosLog(4,:))
  deallocate(help,au,res_data)
  !  
  !do id = 1,nseos%ndata
	!write(*,'(a15,6e13.3)')'EOSunified = ', 10**nseos%EosLog(:,id)
	!write(*,*)'# EOSunif = ',nseos%EosLog(1,id), 10.**nseos%EosLog(:,id)
  !enddo
  !
  !STOP
  ! ------------------------
  ! END CONVERT TOV ROUTINE 
  ! ------------------------ 
  !
end subroutine modeVi_compute_mode_omega


subroutine modeVi_spline_crust(uMEos,nseos)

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
  !
  ! Build the mesh in density
  !
  NPOINTLOG = 100
  den_step_log = ( log10(uMEos%nb_pasta) - log10(uMEos%eos(1,1)) ) /(NPOINTLOG-1)
  den_step_lin  = 0.01
  !
  nseos%ndata = NPOINTLOG + (uMEos%eos(1,uMEos%ndata)-uMEos%nb_pasta)/den_step_lin
  write(*,*)NPOINTLOG,uMEos%eos(1,uMEos%ndata),uMEos%nb_pasta,den_step_lin
  !
  ! store number of data points 
  !	
  do id = 1, NPOINTLOG
     nseos%EosLog(1,id) = log10(uMEos%eos(1,1)) + (id - 1)*den_step_log
  enddo
  !
  do id = NPOINTLOG + 1, nseos%ndata
     den = uMEos%nb_pasta + den_step_lin*( id - NPOINTLOG )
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
  do id = NPOINTLOG-5, nseos%ndata
     !
     if (nseos%EosLog(2,id).le.uMEos%rho_cc) then
        nseos%i_cc = id
!        nseos%rho_cc = nseos%EosLog(1,id)
     else
        exit
     end if
  enddo
  !
  nseos%rho_cc   = uMeos%rho_cc
  nseos%rho_drip = uMeos%rho_drip 
  nseos%rho_max  = 10**nseos%EosLog(2,nseos%ndata)
  nseos%denb_max = 10**nseos%EosLog(1,nseos%ndata)
  !
  write(*,*)'# quantities to tov:'    
  write(*,*)'# ndata                    = ', nseos%ndata
  write(*,*)'# rho_drip                 = ', nseos%rho_drip
  write(*,*)'# rho_cc    (crust-core)   = ', nseos%rho_cc    
  write(*,*)'# i_cc                     = ', nseos%i_cc
  write(*,*)'# denb_max                 = ', nseos%denb_max
  write(*,*)'# rho_max                  = ', nseos%rho_max
  !
  deallocate(help,au) 
  !  
  ! calculate the sound velocity using spline routine: vs2 = dP / drho
  ! 
  allocate(help(nseos%ndata)); allocate(au(nseos%ndata)); allocate(res_data(nseos%ndata))
  call spls3(nseos%eosLog(2,:),nseos%eosLog(3,:),nseos%ndata,nseos%eosLog(2,:),res_data(:),nseos%ndata,help,au,2,0)
  nseos%EosLog(4,:) = res_data(:) * 10.**nseos%eosLog(3,:) / ( 10.**nseos%eosLog(2,:) * CST_clight**2 )
  nseos%EosLog(4,:) = log10(nseos%EosLog(4,:))
  deallocate(help,au,res_data)
  !  
  !do id = 1,nseos%ndata
	!write(*,'(a15,6e13.3)')'EOSunified = ', 10**nseos%EosLog(:,id)
	!write(*,*)'# EOSunif = ',nseos%EosLog(1,id), 10.**nseos%EosLog(:,id)
  !enddo
  !
  !STOP
  ! ------------------------
  ! END CONVERT TOV ROUTINE 
  ! ------------------------ 
  !
end subroutine modeVi_compute_mode_omega


subroutine modeVi_spline_thermo(eos,spline)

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
  TYPE (TY_TOV_eos),    intent(in) :: eos
  !
  ! ---------------------
  ! OUTPUT VARIABLES
  ! ---------------------
  !
  TYPE (TY_TOV_spline), intent(out) :: spline
  !
  ! ---------------------
  ! LOCAL VARIABLES
  ! ---------------------
  !
  integer                       :: ISPL = 0
  real (kind=pr), dimension(1)  :: xin,yout
  !
  ! Init des splines. On met aussi l'IGO a zero, on ne veut que calculer les splines.
!  ISPL = 0
  !
  call spls3(eos%EosLogPre,eos%EosLogRho,eos%nmax,xin,yout,1,spline%helpPRho,spline%auPRho,0,ISPL)
  call spls3(eos%EosLogPre,eos%EosLogNba,eos%nmax,xin,yout,1,spline%helpPNba,spline%auPNba,0,ISPL)
  call spls3(eos%EosLogPre,eos%EosLogCs2,eos%nmax,xin,yout,1,spline%helpPCs2,spline%auPCs2,0,ISPL)
  !
  call spls3(eos%EosLogNba,eos%EosLogRho,eos%nmax,xin,yout,1,spline%helpNRho,spline%auNRho,0,ISPL)
  call spls3(eos%EosLogNba,eos%EosLogPre,eos%nmax,xin,yout,1,spline%helpNPre,spline%auNPre,0,ISPL)
  call spls3(eos%EosLogNba,eos%EosLogCs2,eos%nmax,xin,yout,1,spline%helpNCs2,spline%auNCs2,0,ISPL)
  !
  ! =====================
  ! END ROUTINE
  ! =====================
  !
end subroutine modeVi_spline_thermo


end MODULE modeViCore
