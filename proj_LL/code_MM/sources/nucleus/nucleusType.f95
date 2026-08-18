! =============================================================
!
!                      MODULE nucleiType
!
! =============================================================
!
! ----------------------Public types---------------------------
!
!
! -------------------------------------------------------------
! Code by Guiherme Grams and Jerome Margueron
! Date: 29-04-2021
! Latest revision - 29-04-2021
! -------------------------------------------------------------

module nucleusType

  use acc;

  implicit none

  ! ===================================================
  ! PARAMETERS
  ! ===================================================
  ! number of parameters
  integer, parameter :: nucleusCLDM_Param = 8
  !
  ! number of std parameters
  integer, parameter :: nucleusCLDM_Param_std = 10
  ! number of data
  integer, parameter :: nucleus_ndata = 10000
  ! verbose mode (=1), noverbose mode (=0)
!  logical, parameter :: nucleus_lverb = .true.
  !  logical, parameter :: nucleus_lverb = .false.
  ! for python wrapper: here no wrapper
  !logical, parameter :: nucleus_py = .true.
 ! logical, parameter :: nucleus_py = .false.


  ! ===================================================
  ! TYPED VARIABLES
  ! ===================================================

  TYPE nucleus_inputs
     real (kind=pr)     :: Acl, Zcl
     real (kind=pr)     :: ncl_init
     real (kind=pr)     :: deltacl_init
     integer            :: FS, fit
     character (len=10) :: nucEP        
     character (len=3)  :: solvePcl0        
  END TYPE nucleus_inputs


  TYPE nucleusCLDM_coef
     real (kind=pr)     :: Ccoul, xiCoul
     real (kind=pr)     :: Ccoul_min, Ccoul_max
     real (kind=pr)     :: sigCurv, bSurf
     real (kind=pr)     :: aSurf
     real (kind=pr)     :: Csurf, Csurf_min, Csurf_max
     real (kind=pr)     :: Ccurv, Ccurv_min, Ccurv_max
     real (kind=pr)     :: Cbeta, Cbeta_min, Cbeta_max
     real (kind=pr)     :: Cpair, Cpair_min, Cpair_max
     real (kind=pr)     :: Cpairsym
     real (kind=pr)     :: Cwig,  Cwig_min,  Cwig_max
     real (kind=pr)     :: Cwig2, Cwig2_min, Cwig2_max
     real (kind=pr)     :: sigI, CsigI, CsigI_min, CsigI_max
     real (kind=pr)     :: pSurf, pSurf_min, pSurf_max
     real (kind=pr)     :: sigSurf
     integer            :: doModel0,doModel1,doModel2,doModel3 
     integer            :: doModel4,doModel5,doModel6,doModel7
     integer            :: par_model, par_fit, par_solve
     integer            :: nvar
     !integer            :: FSnparam,FSmodel
     !integer            :: fit
     integer            :: doNeutronSkin 
     real (kind=pr)     :: aCom
     real (kind=pr)     :: alphaCurv, betaCurv
     real (kind=pr)     :: aPair_scalar,aPair_vector,aPair_p
     real (kind=pr)     :: Vwig, Vwig2
     real (kind=pr)     :: lambdaWig, A0wig
     integer            :: counter
     character (len=3)  :: Pcleq0
  END TYPE nucleusCLDM_coef

  TYPE nucleus_variables
     real (kind=pr) :: ncl, Acl, Zcl, deltaCl
  END type nucleus_variables

  TYPE nucleus_output
     ! variables
     real (kind=pr) :: A_cl, Z_cl, NN_cl, n_cl, delta_cl, xi, Yp
     real (kind=pr) :: n_n_cl, n_p_cl
     real (kind=pr) :: r0_p, r0_n, r_p, r_n !neutron and proton radius
     real (kind=pr) :: r_np    ! neutron skin
     real (kind=pr) :: V_cl, V_WS, r_WS
     ! parameters
     real (kind=pr) :: r0cl, rcl, r0sat
     real (kind=pr) :: acDelta, ac, ac_exc, alpc_dir, alpc_exc
     real (kind=pr) :: bsurf
     real (kind=pr) :: sigma, sigmaI, sigma_Icl
     real (kind=pr) :: alpSurf, alpCurv
     real (kind=pr) :: alpPair
     ! thermo quantities
     ! energy
     real (kind=pr) :: E_cl, E_cl_bsc, E_bulk, E_coul, E_coul_dir, E_coul_exc, E_surf, E_curv
     real (kind=pr) :: e2a_bulk, e2a_cl
     real (kind=pr) :: E_cl_err, e2a_cl_err
     real (kind=pr) :: E_Wig, E_pair, E_CoM
     !chemical potential
     real (kind=pr) :: mu_n_bulk, mu_p_bulk
     ! pressure
     real (kind=pr) :: pre_cl, pre_bulk, pre_coul, pre_coul_dir, pre_coul_exc, pre_surf, pre_curv
     real (kind=pr) :: pre_surf_dd, pre_surf_cldm
     ! compressibility parameters
     real (kind=pr) :: a_surf, cSat
     ! compressibility
     real (kind=pr) :: K_bulk, K_coul, K_coul_dir, K_coul_exc, K_surf, K_curv
     real (kind=pr) :: KA_cl, KA_bulk, KA_coul, KA_coul_dir, KA_coul_exc, KA_surf, KA_curv
     real (kind=pr) :: KA_cl1, KA_bulk1, KA_coul1, KA_surf1, KA_curv1       
     real (kind=pr) :: KA_cl2, KA_bulk2, KA_coul2, KA_surf2, KA_curv2       
     real (kind=pr) :: K_cl1, K_bulk1, K_coul1, K_surf1, K_curv1       
     real (kind=pr) :: K_cl2, K_bulk2, K_coul2, K_surf2, K_curv2       
     real (kind=pr) :: K_coul1_exc, K_coul1_dir, K_coul2_exc, K_coul2_dir        
     real (kind=pr) :: KA_coul1_exc, KA_coul1_dir, KA_coul2_exc, KA_coul2_dir        
     real (kind=pr) :: Ksurf_new, Ksigmadot, Ksigma2dots, KsurfCLDM
     real (kind=pr) :: KsigmadotNsat, Ksigma2dotsNsat, KsurfCLDMnsat
     real (kind=pr) :: K_tau
     real (kind=pr) :: KA_SM, KA_sym
     real (kind=pr) :: KA_eTerm
     ! GMR energy
     real (kind=pr) :: E_GMR, E_GMRrsat

  END type nucleus_output

  TYPE nucleus_data
     integer                                 :: nMax
     integer, dimension(nucleus_ndata)       :: A, Z
     real (kind=pr),dimension(nucleus_ndata) :: BE, dBE
  END type nucleus_data

  TYPE nucleus_thermo
     real (kind=pr) :: nnWS
     real (kind=pr) :: r0cl, rcl, r0sat
     real (kind=pr) :: u, fu, hu
     real (kind=pr) :: sigma, alpSurf, alpCurv
     real (kind=pr) :: alpPair
     ! thermo
     real (kind=pr) :: E_cl, E_cl_bsc, E_bulk, E_surf, E_curv, E_pair
     real (kind=pr) :: E_coul, E_coul_dir, E_coul_exc
     real (kind=pr) :: E_wig, E_CoM
     real (kind=pr) :: e2a_cl, e2a_bulk
     real (kind=pr) :: mu_cl_isol_n, mu_cl_isol_p
     real (kind=pr) :: mu_cl_n, mu_cl_p
     real (kind=pr) :: mu_n_bulk, mu_p_bulk
     real (kind=pr) :: P_cl, P_bulk, P_coul, P_coul_dir, P_coul_exc, P_surf, P_curv
     real (kind=pr) :: KA_cl,  KA_bulk,  KA_coul,  KA_coul_dir, KA_coul_exc, KA_surf, KA_curv       
     real (kind=pr) :: KA_cl1, KA_bulk1, KA_coul1, KA_surf1, KA_curv1       
     real (kind=pr) :: KA_cl2, KA_bulk2, KA_coul2, KA_surf2, KA_curv2       
     real (kind=pr) :: K_cl, K_bulk, K_coul, K_surf, K_curv       
     real (kind=pr) :: K_cl1, K_bulk1, K_coul1, K_surf1, K_curv1       
     real (kind=pr) :: K_cl2, K_bulk2, K_coul2, K_surf2, K_curv2       
     real (kind=pr) :: K_coul1_exc, K_coul1_dir, K_coul2_exc, K_coul2_dir        
     real (kind=pr) :: KA_coul1_exc, KA_coul1_dir, KA_coul2_exc, KA_coul2_dir        
     real (kind=pr) :: K_coul_dir, K_coul_exc
     real (kind=pr) :: KA_SM, KA_sym
     real (kind=pr) :: KA_eTerm
     real (kind=pr) :: E_GMR, E_GMRrsat, E_GMRK2       
     ! sound speed
     real (kind=pr) :: cs
     ! enthalpy
     real (kind=pr) :: enthalpy
     !
  END type nucleus_thermo

end module nucleusType
