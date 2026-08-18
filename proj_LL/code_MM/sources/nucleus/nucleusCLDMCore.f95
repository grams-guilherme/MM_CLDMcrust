! =============================================================
!
!                        MODULE  nucleusCLDMCore
!
! =============================================================
!
!
! -------------------------------------------------------------
! Code by Guilherme Grams and Jerome Margueron
! Date: 29-04-2021
! Latest revision - 29-04-2021
! -------------------------------------------------------------
!
MODULE nucleusCLDMCore
  !
  use acc; use cst;
  use commType;
  use nucleusType;
  use matterBarT0AllType;
  !
  implicit none
  !
  ! GLOBAL VARIABLES
  !
  TYPE (matterBarT0All_coef),  private :: GLOBAL_coef_meta
  TYPE (nucleusCLDM_coef),     private :: GLOBAL_coef_fs
  real (kind=pr),              private :: GLOBAL_Zcl, GLOBAL_Acl
  ! 
  public &
       & nucleusCLDM_setup_nucleus
  !
  private &
       & nucleusCLDM_solvePcl, &
       & fcn_nucleusCLDM, &
       & nucleusCLDM_nucleus
  !
contains
  !
  !
  ! *************************************************************
  ! *************************************************************
  !                     PUBLIC SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  !
  subroutine nucleusCLDM_setup_nucleus(coef_meta, coef_fs, xA, xZ, xncl, nucleus, ifail)
    !
    implicit none
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    TYPE (matterBarT0All_coef),    intent(in)  :: coef_meta
    TYPE (nucleusCLDM_coef),       intent(in)  :: coef_fs
    real (kind=pr),                intent(in)  :: xA, xZ, xncl
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! --------------------- 
    !
    TYPE (nucleus_output),         intent(out) :: nucleus
    integer           ,intent(out)            :: ifail
    !
    ! ---------------------
    ! LOCAL VARIABLES 
    ! ---------------------
    !
    real (kind=pr) ,dimension(3)  :: var, varOut
    !real (kind=pr)                :: delta

    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    !if (lverb_nuc) write(*,*)" - enter nucleusCLDM_setup_nucleus"
    !
    ifail = 0
    !
    ! initialize guess.
    var(1)         = xncl
    ! input 
    var(2)         = xA
    var(3)         = xZ
    !write(*,*)'test1:',var(:)
    !
    if (coef_fs%par_solve.eq.0) then
       !
       call nucleusCLDM_solvePcl(coef_meta, coef_fs, var, varOut, ifail)
       !
!       if (ifail.eq.1) then

 !           write(*,*)'ifail = ',ifail
  !          write(*,*)'solve Pcl = 0 not converged.'
   !         write(*,*)'do ncl = nsat. Exit.'
    !        var(1)=coef_meta%mm_nep(0,1)
     !       write(*,*)'ncl=', var(1)
            !exit

      ! elseif(ifail.eq.0)then

            var(:) = varOut(:)

       !endif
       !
       !if (lverb_nuc) write(*,*)" ncl =",var(1)
       !
    endif
    !
    !write(*,*)'setup var',var(:)
    !
    call nucleusCLDM_nucleus(coef_meta, coef_fs, var, nucleus)
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
  end subroutine nucleusCLDM_setup_nucleus
  !
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  !
  subroutine nucleusCLDM_solvePcl(coef_meta, coef_fs, var, varOut, ifail)
    !
    USE NLE;
    !
    implicit none
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    TYPE (matterBarT0All_coef),    intent(in) :: coef_meta
    TYPE (nucleusCLDM_coef),       intent(in) :: coef_fs
    real (kind=pr), dimension(3),  intent(in) :: var
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    real (kind=pr), dimension(3), intent(out) :: varOut
    integer,                      intent(out) :: ifail
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    integer                                    :: n, iter
    integer                                    :: iJacNum
    real (kind=pr), dimension(:), allocatable  :: x
    real (kind=pr)                             :: eps
    !LOGICAL                                    :: check
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    !if (lverb_nuc) write(*,*)" - enter nucleusCLDM_solvePcl"
    !
    ! iJacNum = 0 ! use analytical derivatives
    iJacNum = 1 ! performs numerical derivatives  
    ! 
    ! set the accuracy:
    eps = 1.d-10
    !
    ! set the dimension:
    n = 1
    !
    ! allocate the vectors:
    allocate(x(n))
    ! 
    ! only one variable = ncl
    x(1) =  var(1) ! ncl
    !
    ! write in global to pass to IsolNucleus_properties from here 
    !
    GLOBAL_Acl = var(2)
    GLOBAL_Zcl = var(3)
    GLOBAL_coef_meta = coef_meta
    GLOBAL_coef_fs   = coef_fs
    !
    call nle_NewtonRhapson(fcn_nucleusCLDM, x, eps, n, iJacNum, ifail, iter)
    !
    if (ifail.eq.0) then
       !
       varOut(1) = x(1)
       varOut(2) = var(2)
       varOut(3) = var(3)
       !
    elseif (ifail.eq.1) then
       !
       varOut(1) = coef_meta%mm_nep(0,1)
       varOut(2) = var(2)
       varOut(3) = var(3)
       !
       if (lverb_newraph) then
          write(*,*)'ifail = ',ifail
          write(*,*)'solve Pcl = 0 not converged.'
          write(*,*)'do ncl = nsat. Exit.'
          write(*,*)'ncl = ', varOut(1)
       endif
       !exit
    endif
    !
    deallocate(x)
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
  end subroutine nucleusCLDM_solvePcl
  !
  !
  subroutine fcn_nucleusCLDM(x, y, dydx, n, ifail)
    !
    implicit none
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
    real (kind=pr), dimension(3)   :: var
    TYPE (matterBarT0All_coef)     :: coef_meta2
    TYPE (nucleusCLDM_coef)        :: coef_fs2
    TYPE (nucleus_output)          :: nucleus
    !
    integer                       :: i, j
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    !if (lverb) write(*,*)" - enter fcn_nucleusCLDM"
    !
    ifail = 0
    !
    ! TESTING ZONE  
    !********************************************************************
    !     check cluster density: ncl < 0? 
    !********************************************************************
    if (x(1).le.0._pr) then
       x(1) = 0.05_pr
    else if (x(1).ge.0.3_pr) then
       x(1) = 0.3_pr
    endif
    !
    var(1) = x(1)
    var(2) = GLOBAL_Acl
    var(3) = GLOBAL_Zcl
    !
    coef_meta2    = GLOBAL_coef_meta
    coef_fs2      = GLOBAL_coef_fs
    !
    !if (lverb) write(*,*)"var :", var(:)
    !if (lverb) write(*,*)"y() :", y(1)
    !if (lverb) write(*,*)"param :",coef_fs2%Ccoul, coef_fs2%Csurf, coef_fs2%CsigI
    !
    call nucleusCLDM_nucleus(coef_meta2, coef_fs2, var, nucleus)
    !
    y(1) = nucleus%pre_cl
    !
    do i=1,1
       do j=1,1
          dydx(j,i) = 1._pr
       enddo
    enddo
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
  end subroutine fcn_nucleusCLDM
  !
  !
  subroutine nucleusCLDM_nucleus(coef_meta, coef_fs, var, nucleus)
    !
    use matterBarT0AllCore;
    use matterBarT0AllType;  
    !
    implicit none
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    TYPE (matterBarT0All_coef),   intent(in)  :: coef_meta
    TYPE (nucleusCLDM_coef),      intent(in)  :: coef_fs
    real (kind=pr), dimension(3), intent(in)  :: var
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    TYPE (nucleus_output),        intent(out) :: nucleus
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !***************************************************
    real (kind=pr)            :: fA, dSigma_dNcl, d2Sigma_dNcl, Ksurfd2Sigma
    real (kind=pr), parameter    :: A0 = 70.0
    real (kind=pr), parameter    :: Aw = 10.0
    integer                   :: iZ, iN
    real (kind=pr)            :: Esym, Lsym, Ksym, Qsym, Q 
    real (kind=pr)            :: nsat, Ksat, Qsat
    real (kind=pr)            :: nsat2_d3eps_dn3
    !real (kind=pr) :: bSurf, sigmaI
    !    
    real (kind=pr)                :: n_nuc, d_nuc
    real (kind=pr)                :: x_den
    TYPE (matterBarT0All_den)     :: den
    TYPE (matterBarT0All_thermo)  :: mattmf
    TYPE (matterBarT0All_thermo)  :: mattpair
    TYPE (matterBarT0All_thermo)  :: mattall  
    !
    !real (kind=pr) :: deltaPair
    !real (kind=pr) :: xg, xd, zero
    !real (kind=pr) :: d_sigma_d_I  
    !real (kind=pr) :: d_E_cl_bulk_d_I, d_E_cl_d_I, d_E_surf_d_I, d_E_coul_d_I, d_E_pair_d_I
    !real (kind=pr) :: d_E_c_dir_d_I, d_E_c_exc_d_I, d_E_curv_d_I 
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    !if (lverb) write(*,*)" - enter nucleusCLDM_nucleus",var(:)
    !
    nucleus%n_cl = var(1)
    !write(*,*)'ncl',nucleus%n_cl
    nucleus%A_cl = var(2)
    !write(*,*)'Acl',nucleus%A_cl
    nucleus%Z_cl = var(3)
    !write(*,*)'Zcl',nucleus%Z_cl
    nucleus%NN_cl = nucleus%A_cl - nucleus%Z_cl
    !
    !write(*,*)'A,Z', nucleus%A_cl, nucleus%Z_cl, nucleus%delta_cl
    !
    ! define Z and N integers
    !
    iZ = nint(nucleus%Z_cl)
    !write(*,*)'iZ',iZ
    iN = nint(nucleus%NN_cl)
    !write(*,*)'iN',iN
    !
    ! Define empirical parameters
    !
    nsat = coef_meta%mm_nep(0,1)
    Ksat = coef_meta%mm_nep(0,2)
    Qsat = coef_meta%mm_nep(0,3)
    Esym = coef_meta%mm_nep(1,0)
    Lsym = coef_meta%mm_nep(1,1)
    Ksym = coef_meta%mm_nep(1,2)
    Qsym = coef_meta%mm_nep(1,3)
    !
    Q = 144.5_pr * Esym / (Lsym + 55._pr)
    !
    x_den = (nucleus%n_cl - nsat) / nsat / 3._pr
    !
!    write(*,*)'Emp:',Ksat,Qsat,Lsym
    !********************************************************************
    !     defines cluster asymmetry: xi -> (Ncl-Zcl)/Acl
    !     and Itot = (Ntot-Ztot)/Atot
    !     defines proton fraction in the cluster: Yp -> Zcl/Acl
    !********************************************************************
    !
    !nucleus%Yp   = inpvar%Zcl/inpvar%Acl
    !nucleus%xi = 1._pr - 2._pr * nucleus%Yp 
    ! try diferente isospin
    nucleus%xi = 1._pr - 2._pr * nucleus%Z_cl / nucleus%A_cl
    nucleus%Yp = (1._pr - nucleus%xi) / 2._pr
    !nucleus%Itot = 1._pr - 2._pr * nucleus%Yp 
    !nucleus%xi   = nucleus%Itot
    !write(*,*)'Xi,Yp:',nucleus%xi,nucleus%Yp
    !
    !********************************************************************
    !     defines cluster radius parameter: r0cl  -> radius r0cl*A**1/3
    !     two definitions depending whether ncl is fixed or varied
    !********************************************************************
    !
    !
    if (coef_fs%doModel0.eq.1) then    !with nsat in Esurf and a_coul
       !
       nucleus%r0cl = ( 3._pr / (4._pr * CST_pi * nsat) )**CST_p13
       !
    else if (coef_fs%doModel1.eq.1) then !with  ncl in Esurf and a_coul
       !
       nucleus%r0cl = ( 3._pr / (4._pr * CST_pi * nucleus%n_cl ) )**CST_p13
       !
    endif
    !write(*,*)'r0cl',nucleus%r0cl
    !
    nucleus%rcl = nucleus%r0cl * nucleus%A_cl**CST_p13
    !write(*,*)'rcl',nucleus%rcl
    !
    !write(*,*)'models 0 and 1 =',param%doModel0,param%doModel1
    !********************************************************************
    !   Defines: delta-cl 
    !********************************************************************  
    !
    !  
    ! approximative expression to delta-cl 
    !
    !nucleus%deltaCl = nucleus%xi * (1._pr - 9._pr * Esym / &
    !   & (4._pr * Q * inpvar%Acl**CST_p13) )  
    !
    ! complete expression to delta-cl
    !----------------------
    ! We don't have ac in this moment, so in the 1st iteration: delta = I.
    ! For the same reason, when we compute the last time, after we converge 
    ! iteration process, we recover the last value of delta. 
    ! In the rest we calculate delta_cl using the last saved value of ac.
    !----------------------
    !if(GLOBAL_counter.eq.0)then
    !	 nucleus%deltaCl = nucleus%xi
    !elseif(GLOBAL_counter.eq.999)then
    ! 	 nucleus%deltaCl = GLOBAL_deltaCl	
    !else	
    ! 	 nucleus%deltaCl = (nucleus%xi +  &
    !		&	(3._pr * nucleus%ac * inpvar%Zcl**2._pr)/(8._pr * Q * inpvar%Acl**CST_p53) ) & 
    !		&	/ (1._pr + 9._pr * Esym /  (4_pr * Q * inpvar%Acl**CST_p13) )    
    !endif
    !--------------------------------------------------------------------
    !
    ! or we define acDelta = acDelta(nsat) = constant
    !
    nucleus%r0sat   = ( 3._pr / ( 4._pr * CST_pi * nsat) )**CST_p13
    nucleus%acDelta = ( 3._pr / 5._pr ) * CST_alphahbc / nucleus%r0sat
    !write(*,*)'r0sat',nucleus%r0sat
    !
    nucleus%delta_cl = ( nucleus%xi +  &
         & ( 3._pr * nucleus%acDelta * nucleus%Z_cl**2._pr ) / ( 8._pr * Q * nucleus%A_cl**CST_p53 ) ) & 
         & / ( 1._pr + 9._pr * Esym /  ( 4_pr * Q * nucleus%A_cl**CST_p13 ) )      
    !
    if (coef_fs%doModel2.eq.0)  nucleus%delta_cl = nucleus%xi
    !write(*,*)'delta_cl',nucleus%delta_cl
    !
    !********************************************************************
    !     defines density of neutrons and protons in the cluster 
    !********************************************************************
    !
    nucleus%n_n_cl = nucleus%n_cl * (1._pr + nucleus%delta_cl) / 2._pr
    nucleus%n_p_cl = nucleus%n_cl * (1._pr - nucleus%delta_cl) / 2._pr 
    !write(*,*)'nn_cl,np_cl',nucleus%n_n_cl,nucleus%n_p_cl
    !
    !********************************************************************
    !     defines neutron and proton radius 
    !********************************************************************
    !
    nucleus%r0_n = ( 3._pr  / ( 4._pr * CST_pi * nucleus%n_n_cl ) )**CST_p13
    nucleus%r_n  = ( 3._pr * nucleus%NN_cl / ( 4._pr * CST_pi * nucleus%n_n_cl ) )**CST_p13
    !
    nucleus%r0_p = ( 3._pr / ( 4._pr * CST_pi * nucleus%n_p_cl ) )**CST_p13 
    nucleus%r_p  = ( 3._pr * nucleus%Z_cl / ( 4._pr * CST_pi * nucleus%n_p_cl ) )**CST_p13 
    !write(*,*)'r_n,r_p',nucleus%r_n,nucleus%r_p
    !
    ! DEFINES NEUTRON SKIN
    ! 
    nucleus%r_np = dsqrt(3._pr/5._pr)*( nucleus%r_n - nucleus%r_p) 
    !write(*,*)'r_np',nucleus%r_np
    !
    !write(*,*)"deltacl and Icl =",nucleus%deltaCl,nucleus%xi   
    !write(*,*)"------------------------------------------------"   
    !********************************************************************
    !     defines cluster volume
    !********************************************************************
    !
    nucleus%V_cl = nucleus%A_cl / nucleus%n_cl
    !write(*,*)'V_cl',nucleus%V_cl
    !
    !write(*,*)'rcl0 =',nucleus%r0cl,'rP0 =',nucleus%r0P,'rN0 =',nucleus%r0N
    !write(*,*)'rcl =', nucleus%rcl,'rP =', nucleus%rP,'rN =',nucleus%rN
    !write(*,*)'neutron Skin =', nucleus%rN - nucleus%rP
    !********************************************************************
    !     defines WS-cell volume and radius
    !********************************************************************
    !
    !nucleus%VWS = infinity here
    !  
    !********************************************************************
    !     defines the surface and curvature parameters: sigma, aSurf, aCurv
    !********************************************************************
    !
    ! new version, with bsurf(sig_I)
    !
    nucleus%bSurf =  (2._pr)**coef_fs%pSurf * &
         & ( ( coef_fs%Csurf * coef_fs%sigSurf ) / ( coef_fs%CsigI * coef_fs%sigI ) * &
         & coef_fs%pSurf * ( coef_fs%pSurf + 1._pr) - 2._pr )
    !write(*,*)'bSurf',nucleus%bSurf
    !
    ! defines sigma (Icl)
    nucleus%sigma_Icl =  coef_fs%Csurf * coef_fs%sigSurf * &
         & ( 2._pr**(coef_fs%pSurf + 1._pr) + nucleus%bSurf ) &
         & / ( nucleus%Yp**( - coef_fs%pSurf) + nucleus%bSurf + &
         & (1._pr - nucleus%Yp)**(- coef_fs%pSurf))
    !
    !********************************************************************   
    !                         if sigma = sigma(ncl)
    !                         Defines a_surf
    !********************************************************************
	!	define function to suppress effect of this tem on light nuclei
	fA = 1._pr / (1._pr + dexp(-(nucleus%A_cl - A0)/Aw) )
    !
!    if(nucleus%a_surf.ne.0.0_pr)then
		!
		nucleus%a_surf = coef_fs%aSurf !- 19.0
		!
		nucleus%sigma = nucleus%sigma_Icl * (1.0 + fA * nucleus%a_surf * x_den**2)
		!
		! derivatives
		dSigma_dNcl  = CST_p23 * fA * nucleus%a_surf * x_den *  nucleus%sigma_Icl / nsat
		d2Sigma_dNcl = CST_p23 * fA * nucleus%a_surf * nucleus%sigma_Icl / 3.0 / nsat**2				
		!   	      
!	else
		!
!		nucleus%a_surf = 0._pr
!		nucleus%sigma = nucleus%sigma_Icl 
!		dSigma_dNcl   = 0._pr
!		d2Sigma_dNcl  = 0._pr		
		! 
!	endif	
	!
	! compute c_sat
	nucleus%cSat = coef_fs%Csurf * coef_fs%sigSurf *  8.0 * CST_pi * nucleus%r0sat**2 * &
		& (nucleus%a_surf + 11._pr + Qsat/Ksat ) / Ksat
	!
!    write(*,*)'dSigma_dNcl',dSigma_dNcl,d2Sigma_dNcl
!    write(*,*)'nucleus%KsurfCLDMnsat n',- (c * Ksat - 8.0 * CST_pi * nucleus%r0sat**2 * coef_fs%Csurf * coef_fs%sigSurf *(11._pr + Qsat /Ksat))
!    write(*,*)'nucleus%KsurfCLDMnsat x',c * Ksat - 8.0 * CST_pi * nucleus%r0sat**2 * coef_fs%Csurf * coef_fs%sigSurf *(11._pr + Qsat /Ksat)
!    write(*,*)'nucleus%sigma',nucleus%sigma
!    write(*,*)'asurf',nucleus%a_surf
!    write(*,*)'c_sat = ',nucleus%cSat
!    write(*,*)coef_fs%Ccoul, coef_fs%Csurf,coef_fs%CsigI, coef_fs%Ccurv,coef_fs%Cbeta
!    stop
!    write(*,*)'ncl',nucleus%n_cl

    !
    nucleus%alpSurf = 4._pr * CST_pi * nucleus%sigma * nucleus%r0cl**2
    !write(*,*)'alpSurf',nucleus%alpSurf
    !
    !write(*,*)'Csurf. Csig =',param%Csurf,param%CsigI
    !nucleus%alpCurv = 8._pr * CST_pi * nucleus%r0cl * nucleus%sigma * (param%sigCurv/param%sigSurf )  &
    !       &  * param%alphaCurv * (param%betaCurv -(1._pr - nucleus%xi)/2._pr)  
    ! 
    ! old version bellow
    !nucleus%sigma = param%sigSurf * &
    !     & ( 2._pr**(param%pSurf+1._pr) + param%bSurf ) &
    !     & / ( nucleus%Yp**( -param%pSurf) + param%bSurf + &
    !     & (1._pr - nucleus%Yp)**(- param%pSurf))  
    !
    !nucleus%alpSurf = 4._pr * CST_pi * nucleus%sigma * nucleus%r0cl**2
    !
    nucleus%alpCurv = 8._pr * CST_pi * nucleus%r0cl * coef_fs%sigCurv * &
         & ( nucleus%sigma / coef_fs%sigSurf ) * coef_fs%alphaCurv * &
         & (coef_fs%Cbeta * coef_fs%betaCurv - (1._pr - nucleus%xi)/2._pr)
    !write(*,*)'alpCurv',nucleus%alpCurv
    !
    !nucleus%sigmaI =  coef_fs%sigSurf * &
    !     & ( 2._pr**coef_fs%pSurf * coef_fs%pSurf *( coef_fs%pSurf + 1._pr) ) &
    !     & / ( 2._pr**(coef_fs%pSurf+ 1._pr) + nucleus%bSurf )
    !write(*,*)'sigmaI',nucleus%sigmaI
    !
    !write(*,*)'sigmaI(bsurf),param%bSurf= ',param%sigI,param%bSurf
    !write(*,*)'bSurf(sigI), param%sigI, sigI*CsigI =',bSurf,param%sigI,param%sigI*param%CsigI
    !stop    
    !********************************************************************
    !     defines Coulomb parameter
    !********************************************************************
    !
    ! without neutron skin ac(ncl)
    !
    !   defines a_coul_
    nucleus%ac       = (3._pr/5._pr) * CST_alphahbc / nucleus%r0cl
    !nucleus%ac       = (3._pr/5._pr) * CST_alphahbc/nucleus%r0sat
    nucleus%alpc_dir = nucleus%ac * ( ( 1._pr - nucleus%xi ) / 2._pr )**2
    nucleus%alpc_exc = nucleus%ac * 1.25_pr * (1.5_pr/CST_pi)**CST_p23 * ((1._pr - nucleus%xi)/2._pr)**CST_p43
    !
    !write(*,*)'Icl =',nucleus%xi
    !write(*,*)'var =',inpvar%Acl,inpvar%ncl,inpvar%Zcl
    !stop
    !write(*,*)'ac. Csig =',nucleus%ac
    !write(*,*)'acdir. aexc =',nucleus%alpc_dir,nucleus%alpc_exc 
    ! with neutron skin (model2), ac(np)
    if (coef_fs%doModel2.eq.1) then 
       !   defines a_coul_    
       nucleus%ac = (3._pr/5._pr) * CST_alphahbc / nucleus%r0_p
       !
       nucleus%alpc_dir = nucleus%ac * ( (1._pr - nucleus%xi) /2._pr )**CST_p53
       nucleus%alpc_exc = nucleus%ac * 1.25_pr * (1.5_pr/CST_pi)**CST_p23 * ((1._pr - nucleus%xi)/2._pr)
    endif
    !write(*,*)'ac',nucleus%ac,nucleus%alpc_dir,nucleus%alpc_exc
    !  
    !********************************************************************
    !     defines energies for the liquid-drop model
    !********************************************************************
    !
    !  defines surface energy (total)
    !
    nucleus%E_surf =  nucleus%alpSurf * nucleus%A_cl**CST_p23
    !write(*,*)'E_surf',nucleus%E_surf
    !
    !  defines total coulomb energy (Direct and exchange terms)
    nucleus%E_coul_dir  = nucleus%alpc_dir * nucleus%A_cl**CST_p53
    !
    nucleus%E_coul_exc  = 0._pr
    !
    if (coef_fs%doModel3.eq.1) then 
       nucleus%E_coul_exc  = -nucleus%alpc_exc * nucleus%A_cl  
    endif
    !
    nucleus%E_coul = coef_fs%Ccoul * ( nucleus%E_coul_dir + nucleus%E_coul_exc )
    !write(*,*)'E_coul',nucleus%E_coul
    !write(*,*)'c, surfsat,bsurf,',coef_fs%Ccoul,coef_fs%Csurf * coef_fs%sigSurf,nucleus%bSurf
    !stop
    !
    !  defines curvature energy (total) 
    !
    nucleus%E_curv = 0._pr 
    !
    if (coef_fs%doModel4.eq.1)then 
       nucleus%E_curv = coef_fs%Ccurv * nucleus%alpCurv * nucleus%A_cl**CST_p13 
    endif
    !write(*,*)'E_curv',nucleus%E_curv
    !
    !write(*,*)'Cmodel 2 =',param%doModel2
    !write(*,*)'Ecurv =',nucleus%E_curv
    !write(*,*)'CoulDir. CoulExc =',nucleus%E_coul_dir, nucleus%E_coul_exc
    !  defines center of mass energy (total) 
    nucleus%E_CoM  = coef_fs%aCoM * nucleus%A_cl**(-CST_p13) 
    !write(*,*)'E_CoM',nucleus%E_CoM
    !
    !********************************************************************
    !  defines bulk cluster properties from the metaModel
    !  set densities : i_denb = ncl and xi = i_xd
    !********************************************************************
    ! uniform matter
    !n_nuc = 0.05! nsat
    !d_nuc = 0.8
    !call matterBarT0All_setup_matter(n_nuc,  d_nuc, .false., coef_meta, den, mattmf, mattpair, mattall)
    !write(*,*)'UM:', mattall%k_nuc    
    !stop
    !
    !call metaeos_T0_set_densities(inpvar%ncl,nucleus%xi,0._pr,GLOBAL_coef_meta,.false.,eosDen_cl)
    ! call metaeos_T0_set_densities(inpvar%ncl,nucleus%deltaCl,0._pr,GLOBAL_coef_meta,.false.,eosDen_cl)
    ! call metaeos_T0_baryons(GLOBAL_coef_meta,eosDen_cl,.false.,.false.,eos_cl_bulk,eosq0)
    n_nuc = nucleus%n_cl
    d_nuc = nucleus%xi
    call matterBarT0All_setup_matter(n_nuc, d_nuc, .false., coef_meta, den, mattmf, mattpair, mattall)
    !write(*,'(10f10.2)')den%n_nuc, den%d_nuc, mattall%e2a_b, mattall%pre_b
    ! 
    nucleus%pre_bulk  = mattall%pre_b    !pressure at uniform matter (for ncl) 
    nucleus%e2a_bulk  = mattall%e2a_nuc    !energy per particle at uniform matter
    nucleus%E_bulk    = nucleus%e2a_bulk * nucleus%A_cl
    nucleus%mu_n_bulk = mattall%mu_n
    nucleus%mu_p_bulk = mattall%mu_p
    nucleus%k_bulk    = mattall%k_nuc
    !write(*,*)'bulk',nucleus%e2a_bulk,nucleus%pre_bulk
      !
    ! write(*,*)'bulk=',mattall%pre_b ,mattall%e2a_b ,mattall%mu_n, mattall%k_b,mattall%k_nuc
    ! IF(int(inpvar%Acl).eq.50.and.int(inpvar%Zcl).eq.17)then
    !       write(*,*)'coef', coef%mm_nep(1,1)
    !write(*,*)'E :',mattall%e2a_nuc ,nucleus%E_coul,nucleus%E_surf 
    !endif
    !
    !  defines cluster energies with only bulk, Surf and Coul (bsc)
    !
    nucleus%E_cl_bsc = nucleus%E_bulk + nucleus%E_surf + nucleus%E_coul 
    !
    !********************************************************************
    !     defines pairing energy
    !********************************************************************
    !
    nucleus%alpPair = coef_fs%Cpair * coef_fs%aPair_scalar + coef_fs%Cpairsym * coef_fs%aPair_vector * nucleus%xi**2
    !
    nucleus%E_pair = 0._pr
    !
    if(coef_fs%doModel5.eq.1)then  !with pairing 
       !
       if(MOD(iN,2).ne.0.and.MOD(iZ,2).ne.0)then     ! both are odd
          !deltaPair = + 1._pr
          nucleus%E_pair = nucleus%alpPair * nucleus%A_cl**(-1._pr/coef_fs%aPair_p)
       elseif(MOD(iN,2).eq.0.and.MOD(iZ,2).eq.0)then ! both are even
          !deltaPair = - 1._pr
          nucleus%E_pair = - nucleus%alpPair * nucleus%A_cl**(-1._pr/coef_fs%aPair_p)
       else!  one odd and other even
          !deltaPair = 0._pr
          nucleus%E_pair =  0._pr
       endif
       !
    endif
    !
    !********************************************************************
    !     defines Wigner energy
    !********************************************************************
    !
    nucleus%E_wig = 0._pr
    !
    if (coef_fs%doModel6.eq.1) then  !with wigner 
       !
       nucleus%E_wig = coef_fs%Cwig * coef_fs%Vwig * dexp(-coef_fs%lambdaWig * nucleus%xi**2) +  & 
            &  coef_fs%Vwig2 * dabs(nucleus%xi) * nucleus%A_cl * &
            &  dexp(- (nucleus%A_cl/coef_fs%A0wig)**2 )
       !
    endif
    !  
    !********************************************************************
    !  defines total cluster energy 
    !********************************************************************
    !
    nucleus%E_cl = nucleus%E_cl_bsc  + nucleus%E_curv + nucleus%E_pair & 
         &   + nucleus%E_wig !+ nucleus%E_CoM
    nucleus%e2a_cl = nucleus%E_cl / nucleus%A_cl
    !
    !write(*,*)'= N,Z',iNcl, iZcl,'EPair =',nucleus%E_pair
    !write(*,*)'eners/A',nucleus%E_coul/inpvar%Acl, nucleus%E_surf/inpvar%Acl,nucleus%e2acl_bulk
    !write(*,*)'Ecl/A',nucleus%E_cl/inpvar%Acl
    ! write(*,*)'Csurf. Csig =',param%Csurf,param%CsigI
    !write(*,*)'WIG =',param%Cwig,param%Vwig,param%lambdaWig
    !write(*,*)'WIG2 =',param%Cwig2,param%Vwig2,param%A0wig
    !
    !write(*,*)'skin? yes(1) or no(0) :',param%doNeutronSkin, ', skin size= ',nucleus%DeltaR 
    !write(*,*)'a_c   = ',nucleus%ac,'; alpha-c_dir = ',nucleus%alpc_dir,'; alpha-c_exc = ',nucleus%alpc_exc
    !write(*,*)'np    = ',nucleus%npCl,'; ncl     = ',inpvar%ncl, '; nsat = ', GLOBAL_coef_meta%nsat
    !write(*,*)'r0p   = ',nucleus%r0P, '; r0cl    = ',nucleus%r0cl,'; r0sat = ',nucleus%r0sat
    !write(*,*)'a_c   = ',nucleus%ac,  '; acDelta = ',nucleus%acDelta
    !write(*,*)'Icl   = ',nucleus%xi,  '; Deltacl = ',nucleus%deltaCl
    !write(*,*)'E_curv = ',nucleus%E_curv
    !stop
    !write(*,*) 
    !write(*,*)'E_cl_bsc = ',nucleus%E_cl_bsc,'E_cl= ',nucleus%E_cl 
    !******************************************************************** 
    !  defines cluster pressures
    !********************************************************************
    !
    nucleus%pre_coul =  nucleus%n_cl * nucleus%E_coul / (3._pr * nucleus%A_cl )  
    !
    ! pressure from CLDM without density dependence on surface tension
    nucleus%pre_surf_cldm = - 2._pr * nucleus%E_surf * nucleus%n_cl / (3._pr * nucleus%A_cl )
    ! pressure from density dependence on surface tension
    nucleus%pre_surf_dd =  4.0 * CST_pi * nucleus%rcl**2.0 * nucleus%n_cl**2.0 &
       & * dSigma_dNcl / nucleus%A_cl
    !   
    nucleus%pre_surf = nucleus%pre_surf_cldm + nucleus%pre_surf_dd
    !
    nucleus%pre_curv = - nucleus%E_curv * nucleus%n_cl / (3._pr * nucleus%A_cl )
    !
    !nucleus%P_coul = param%Ccoul * inpvar%ncl * nucleus%E_coul / (3._pr * inpvar%Acl)  
    !write(*,*)'**********************************************************' 
    !
    nucleus%pre_cl = nucleus%pre_bulk  + nucleus%pre_surf + nucleus%pre_coul + nucleus%pre_curv 
    !write(*,*)'pcl',nucleus%pre_cl,nucleus%pre_bulk, nucleus%pre_surf, nucleus%pre_coul, nucleus%pre_curv
    !write(*,*)
    !
    if (coef_fs%doModel0.eq.1) nucleus%pre_cl = nucleus%pre_bulk
    !
    !********************************************************************
    ! Incompressibility from the metaModel + LDM (similar as Blaizot)
    !********************************************************************
    !
    ! defines third derivative therm: nsat**2 (d^3 eps / d n^3)
    !
    nsat2_d3eps_dn3 = Ksat / 3._pr + Qsat * nucleus%n_cl / (27._pr * nsat)
    nsat2_d3eps_dn3 = Ksat / 3._pr + Qsat * nsat / (27._pr * nsat)
    if (coef_fs%doModel0.eq.1) nsat2_d3eps_dn3 = Ksat / 3._pr + Qsat * nsat / (27._pr * nsat)
    ! 
    ! Bulk
    !
    nucleus%K_tau = Ksym + 3._pr * Lsym - 27._pr * Lsym * nsat2_d3eps_dn3 / Ksat
    !
    nucleus%KA_bulk = Ksat +  nucleus%K_tau * d_nuc**2._pr
    !
    ! Kbulk ~ x, before repacing in terms of P_FS
    ! nucleus%KA_bulk = Ksat * nucleus%n_cl / nsat  +  9.0 * ( (nucleus%n_cl - nsat) / nsat) * nsat2_d3eps_dn3 
    !
    ! Coulomb term (direct)
    !
    nucleus%K_coul_dir = nucleus%ac * (1._pr - 27._pr * nsat2_d3eps_dn3 / Ksat)
    nucleus%KA_coul_dir = nucleus%K_coul_dir * nucleus%Z_cl**2._pr / nucleus%A_cl**CST_p43 
	!
    ! Surface term CLDM + sigma = sigma (ncl)
    !
    nucleus%KsurfCLDM = 4._pr * nucleus%alpSurf * (1._pr + 27._pr * nsat2_d3eps_dn3 / (Ksat * 2._pr))
	!  
	nucleus%Ksigmadot = - 12._pr * CST_pi *  nucleus%n_cl * nucleus%r0cl**2.0 * dSigma_dNcl * &
      &	(10._pr + Qsat * nucleus%n_cl / (Ksat * nsat) ) 
	nucleus%Ksigma2dots = 36.0 * CST_pi * nucleus%n_cl**2.0 * nucleus%r0cl**2.0 * d2Sigma_dNcl
    nucleus%Ksurf_new   =  nucleus%Ksigma2dots + nucleus%Ksigmadot
    !
    nucleus%K_surf  = nucleus%KsurfCLDM + nucleus%Ksurf_new
    nucleus%KA_surf = nucleus%K_surf / nucleus%A_cl**CST_p13 
	!
    ! extra term, with x**2, not use in Blaizot
    !
    nucleus%KA_eTerm = - 3.0 * ( (nucleus%n_cl - nsat) / nsat)**2.0 * ( &
      &  Ksat - 2.0 * ( (nucleus%n_cl - nsat) / nsat) * nsat2_d3eps_dn3)
    if (coef_fs%doModel0.eq.1) nucleus%KA_eTerm = - 3.0 * (Ksat - 2.0 * nsat2_d3eps_dn3)
    !        
    ! Complete K_A
    !
    nucleus%KA_cl = nucleus%KA_bulk + nucleus%KA_coul_dir + nucleus%KA_surf !+ nucleus%KA_eTerm
    !    
!    KA_coul =  nucleus%K_coul_dir
    !********************************************************************
    ! if we use all terms and extend Blaizot derivation
    !********************************************************************
    !
    !nucleus%KA_SM = (1._pr + 3._pr * x_den) * ( (1._pr + 9._pr * x_den) * Ksat + &
    !   & (1._pr + 6._pr * x_den) * x_den * Qsat)
    !
    !nucleus%KA_sym = (1._pr + 3._pr * x_den) * ( 6._pr * Lsym + (1._pr + 9._pr * x_den) * Ksym + &
    !   & (1._pr + 6._pr * x_den) * x_den * Qsym)
    !
    !nucleus%KA_bulk = nucleus%KA_SM + nucleus%KA_sym * d_nuc**2._pr    
    !
    ! Coulomb term (direct)
    !
    !nucleus%K_coul_dir  = 4._pr * nucleus%ac  
    !nucleus%KA_coul_dir = nucleus%K_coul_dir * nucleus%Z_cl**2._pr / nucleus%A_cl**CST_p43 
	!
    ! Surface term CLDM + sigma = sigma (ncl)
    !
    !nucleus%KsurfCLDM = - 2._pr * nucleus%alpSurf 
	!  
	!nucleus%Ksigmadot   = 6._pr * CST_pi *  nucleus%n_cl * nucleus%r0cl**2.0 * dSigma_dNcl
	!nucleus%Ksigma2dots = 36.0 * CST_pi * nucleus%n_cl**2.0 * nucleus%r0cl**2.0 * d2Sigma_dNcl
    !nucleus%Ksurf_new   =  nucleus%Ksigma2dots + nucleus%Ksigmadot
    !
    !nucleus%K_surf  = nucleus%KsurfCLDM + nucleus%Ksurf_new
    !nucleus%KA_surf = nucleus%K_surf / nucleus%A_cl**CST_p13 
    !
    ! Complete K_A
    !
    !nucleus%KA_cl = nucleus%KA_bulk + nucleus%KA_coul_dir + nucleus%KA_surf !+ nucleus%KA_eTerm
    !        
    !write(*,*)'KA =',nucleus%KA_cl
    !stop
    !********************************************************************
    !  defines energy of GMR
    !********************************************************************
    !
    nucleus%E_GMR = 0._pr
    nucleus%E_GMRrsat = 0._pr
    if(nucleus%KA_cl.ge.0.0) then
       nucleus%E_GMR = CST_hbc / nucleus%rcl * dsqrt(CST_p53 * nucleus%KA_cl/CST_mnuc2)
       if (coef_fs%doModel0.eq.1) nucleus%E_GMR = CST_hbc / (nucleus%r0sat*nucleus%A_cl**CST_p13) * dsqrt(CST_p53 * nucleus%KA_cl/CST_mnuc2)
       nucleus%E_GMRrsat = CST_hbc / (nucleus%r0sat*nucleus%A_cl**CST_p13) * dsqrt(CST_p53 * nucleus%KA_cl/CST_mnuc2)
    endif
    !

    !********************************************************************
    !  defines the cluster chemical potentials from the metaModel + LDM
    !********************************************************************
    !  the derivative of e_unif with respect to xi is related to the mu_np 
    !d_E_cl_bulk_d_I = eos_cl_bulk%mu_np / 2._pr
    !  derivative of sigma with respect to xi  
    !d_sigma_d_I = 0.5_pr * GLOBAL_IsolNucleus_inp%pSurf * nucleus%sigma * ( &
    !     & (1._pr - nucleus%Yp)**( -GLOBAL_IsolNucleus_inp%pSurf - 1._pr) - nucleus%Yp**( -GLOBAL_IsolNucleus_inp%pSurf - 1._pr) )&
    !     & / ( nucleus%Yp**( -GLOBAL_IsolNucleus_inp%pSurf) + GLOBAL_IsolNucleus_inp%bSurf + &
    !     & (1._pr - nucleus%Yp)**( -GLOBAL_IsolNucleus_inp%pSurf) )
    !  derivative of E_surf with respect to xi
    !d_E_surf_d_I = 4._pr * CST_pi * d_sigma_d_I * nucleus%rcl**2
    !  derivative of E_coul with respect to xi
    !  d_E_coul_d_I = 0.125_pr * fcn_nucleus%ac * fcn_nucleus%A_cl**CST_p53 * (1._pr - fcn_nucleus%xi) * (fcn_nucleus%u - fcn_nucleus%u**CST_p13 - 4._pr * f_u ) * CST_alphahbc
    !d_E_c_dir_d_I = - 2._pr * nucleus%E_coul_dir / (1._pr - nucleus%xi) +  &
    !     & 0.5_pr * nucleus%ac * (1._pr - nucleus%xi) * (nucleus%u - nucleus%u**CST_p13) * Acl**CST_p53
    !d_E_c_exc_d_I = nucleus%E_coul_exc * ( -CST_p43 / (1._pr - nucleus%xi) + nucleus%u**CST_p13 /(3._pr * nucleus%hu) )
    !d_E_coul_d_I = d_E_c_dir_d_I + d_E_c_exc_d_I
    !  derivative of E_curv with respect to xi
    !d_E_curv_d_I =  8._pr * CST_pi * nucleus%r0cl * (GLOBAL_IsolNucleus_inp%sigCurv / GLOBAL_IsolNucleus_inp%sigSurf) *   &
    !    &   GLOBAL_IsolNucleus_inp%alphaCurv * Acl**CST_p13 * ( 0.5_pr * nucleus%sigma +  &
    !    &   d_sigma_d_I * (GLOBAL_IsolNucleus_inp%betaCurv - (1._pr - nucleus%xi)/2._pr) ) 
    !  derivative of E_pair with respect to xi
    !d_E_pair_d_I = 2._pr * GLOBAL_IsolNucleus_inp%aPair_vector * nucleus%xi * Acl**(-1._pr/GLOBAL_IsolNucleus_inp%aPair_p)
    !  derivative of total E_cl with respect to xi
    !d_E_cl_d_I   = d_E_cl_bulk_d_I * Acl + d_E_coul_d_I + d_E_surf_d_I + d_E_curv_d_I
    !
    !  defines chemical potential of isolated nucleus (if no gas, mu_cl=-8MeV at symmetric matter)
    !
    !nucleus%mu_cl_isol_n = nucleus%E_cl / Acl + (1._pr - nucleus%xi) * d_E_cl_d_I / Acl 
    !nucleus%mu_cl_isol_p = nucleus%E_cl / Acl - (1._pr + nucleus%xi) * d_E_cl_d_I / Acl
    !
    !
    !********************************************************************
    !  defines total quantities
    !********************************************************************
    !
    !   total energy per particle and pressure in the crust (cluster + gas + electros) 
    !crust%e2a_tot = ( crust%E_cl / crust%VWS + ( 1._pr - Acl / (inpvar%ncl * crust%VWS) ) * crust%e2v_g ) &
    !     & / GLOBAL_nBar + crust%e2a_el 
    ! total pressure
    !crust%p_tot  = crust%P_cl + crust%p_el
    ! total energy density
    !crust%rho = GLOBAL_nBar * ( CST_mnuc2 + crust%e2a_tot )
    ! total enthalpy
    !crust%enthalpy = ( crust%rho + crust%p_tot ) / GLOBAL_nBar

    !GLOBAL_counter = GLOBAL_counter + 1 
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
  end subroutine nucleusCLDM_nucleus
  !
  !
end MODULE nucleusCLDMCore
