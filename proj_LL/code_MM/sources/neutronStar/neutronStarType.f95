! =============================================================
!
!                      MODULE neutronStartype
!
! =============================================================

! --------------------------NOTES------------------------------
!
!
! ----------------------Public types---------------------------
!
!
! -------------------------------------------------------------
! Code by Guilherme Grams and Jerome Margueron
! Date: 15-09-2009
! Latest revision - 10-05-2011
! -------------------------------------------------------------


module neutronStarType

  use acc;

  implicit none

  ! ===================================================
  ! PARAMETERS
  ! ===================================================
 
  ! Fixes the number of point density for the search of the EOS
  integer, parameter   :: neutronStar_nunif = 5000
  ! Fixes the number of point density for the output crust object
  integer, parameter   :: neutronStar_neos = 1500
  ! Fixes the number of variables at the ns crust
  integer, parameter   :: neutronStar_nVar = 4
  ! number of variables in output array to python code 
  integer, parameter   :: neutronStar_nOutArray = 24
  ! Fixes the number of flags for the ns crust
  integer, parameter   :: neutronStar_nFlags = 2
  ! verbose mode (=1), noverbose mode (=0)
!  logical, parameter :: neutronStar_lverb = .true.
!  logical, parameter :: neutronStar_lverb = .false.
  ! for python wrapper: here no wrapper
!  logical, parameter :: neutronStar_py = .true.
!  logical, parameter :: neutronStar_py = .false.

  ! ===================================================
  ! TYPED VARIABLES
  ! ===================================================

  TYPE neutronStar_variables
     real (kind=pr) :: Acl, Zcl, ncl, Ye, ng
  END type neutronStar_variables

  TYPE neutronStar_inputs
     character (len=20) :: model
     real (kind=pr)     :: nb, temp
     real (kind=pr)     :: den_min, den_max, den_log_max, den_GS
     real (kind=pr)     :: Acl_init, Ye_init, ncl_init    
     integer            :: dobeta,doGS
     integer            :: FS, fit
     character (len=10) :: nucEP     
!     character (len=30) :: fname_type
 END TYPE neutronStar_inputs

  TYPE neutronStar_parameters
     integer            :: doloopnb, do_outercrust, linearLoop
     integer            :: doPair, doCurv, doCoulExc, doWig, doCoM 
     integer            :: doModel0,doModel1,doModel2 
     integer            :: FSparam
     real (kind=pr)     :: Ccoul, Csurf, CsigI, Ccurv, Cbeta
     real (kind=pr)     :: Cpair, Cwig, Cwig2
     real (kind=pr)     :: aCoM, sigCurv, bsurf
     real (kind=pr)     :: alphaCurv, betaCurv
     real (kind=pr)     :: aPair_scalar,aPair_vector,aPair_p
     real (kind=pr)     :: sigI, sigSurf, pSurf
     real (kind=pr)     :: Vwig, Vwig2, lambdaWig, A0wig   
 END TYPE neutronStar_parameters 

  TYPE neutronStar_UnifiedEoS
     ! EoS 
     real (kind=pr) :: nb, rho, pre, mu_n, cs
     ! transition densities and energies
     real (kind=pr) :: nb_drip, nb_pasta, nb_core, nb_cc, nb_max
     real (kind=pr) :: rho_drip, rho_pasta, rho_core, rho_cc, rho_max
     ! number of points on EOS array
     integer        :: ndata, ndataFinal
     integer        :: i_drip  ! neutron drip
     integer        :: i_cc    ! crust core
     ! array with the EOS
     !   -crust%EosLog(1,i): baryon density (fm-3)
     !   -crust%EosLog(2,i): total energy density (g cm-3)
     !   -crust%EosLog(3,i): total pressure (dyn cm-2)
     !   -crust%EosLog(4,i): square of the total sound velocity (in c2)
     real (kind=pr), dimension(5,neutronStar_nunif)    :: eos
     real (kind=pr), dimension(5,neutronStar_nunif)    :: eosLog
     real (kind=pr), dimension(19,neutronStar_nunif)   :: crust
!     real (kind=pr), dimension(3,neutronStar_nunif)    :: eosSolUnit 
     !   -crust%eos2(1,i): neutron chemical potential (MeV)
     !   -crust%eos2(2,i): total energy density (MeV fm-3)
     !   -crust%eos2(3,i): total pressure (MeV fm-3)
     !   -crust%eos2(4,i): square of the total sound velocity (in c2) from backward finite diffference
     real (kind=pr), dimension(4,neutronStar_nunif)    :: eos2
     real (kind=pr), dimension(4,neutronStar_nunif)    :: eos2Log
     ! in Solar Units
     real (kind=pr), dimension(4,neutronStar_nunif)    :: eosSu
     real (kind=pr), dimension(4,neutronStar_nunif)    :: eosSuLog
     !  to compose
     real (kind=pr), dimension(16,neutronStar_nunif)    :: eosCompose
     real (kind=pr), dimension(16,neutronStar_nunif)    :: eosComposeLog
     !     
  END type neutronStar_UnifiedEoS
  
  TYPE neutronStar_eos_outputs
     !
     ! number of points in the xxx.eos file
     integer                                :: ndata
     ! crust-core energy-density
     real (kind=pr)                         :: rho_cc
     integer                                :: i_cc
     ! drip energy-density
     integer                                :: i_drip
     real (kind=pr)                         :: rho_drip
     ! maximal density (in fm-3)
     real (kind=pr)                         :: denb_max
     ! maximal density (in fm-3)
     real (kind=pr)                         :: rho_max
     ! array with the EOS
     !   -crust%EosLog(1,i): baryon density (fm-3)
     !   -crust%EosLog(2,i): total energy density (g cm-3)
     !   -crust%EosLog(3,i): total pressure (dyn cm-2)
     !   -crust%EosLog(4,i): square of the total sound velocity (in c2)
     real (kind=pr), dimension(5,neutronStar_neos)    :: eos
     real (kind=pr), dimension(5,neutronStar_neos)    :: EosLog
     !
     real (kind=pr), dimension(4,neutronStar_nunif)    :: eos2
     real (kind=pr), dimension(4,neutronStar_nunif)    :: eos2Log
     !
     real (kind=pr), dimension(4,neutronStar_nunif)    :: eosSu
     real (kind=pr), dimension(4,neutronStar_nunif)    :: eosSuLog
     !  to compose
     real (kind=pr), dimension(16,neutronStar_nunif)    :: eosCompose
     real (kind=pr), dimension(16,neutronStar_nunif)    :: eosComposeLog
     !
  END type neutronStar_eos_outputs

  TYPE neutronStar_crust
     ! densities, asymmetry, volumes
     real (kind=pr) :: nnCl, nnWS
     real (kind=pr) :: ne, xi, Itot, Yp
     real (kind=pr) :: Vcl, VWS, rWS
     real (kind=pr) :: r0cl, rcl
     real (kind=pr) :: u, fu, hu
     ! CLDM
     real (kind=pr) :: sigma, alpSurf, alpCurv
     real (kind=pr) :: ac, alpc_dir, alpc_exc
     real (kind=pr) :: alpPair
     ! thermo
     real (kind=pr) :: E_cl, E_surf, E_curv, E_pair
     real (kind=pr) :: E_coul, E_coul_dir, E_coul_exc
     real (kind=pr) :: E_wig
     real (kind=pr) :: Acl0, A_delta
     real (kind=pr) :: Pcl_bulk, e2acl_bulk, muncl_bulk, mupcl_bulk
     real (kind=pr) :: E_cl_0, E_CoM
     real (kind=pr) :: P_cl, P_coul, P_surf, P_curv 
     real (kind=pr) :: mu_cl_isol_n, mu_cl_isol_p
     real (kind=pr) :: mu_cl_n, mu_cl_p
     real (kind=pr) :: Virial
     real (kind=pr) :: K_crust
     ! gas
     real (kind=pr) :: N_g, X_g 
     real (kind=pr) :: e2v_g, P_g 
     real (kind=pr) :: e2v_g_pair, P_g_pair 
     real (kind=pr) :: mu_g_n, mu_g_n_pair
     real (kind=pr) :: E_Fn, Delta_g_n
     ! electrons
     real (kind=pr) :: e2a_el, p_el 
     real (kind=pr) :: mu_el_unif, mu_el_coul, mu_el
     ! total
     real (kind=pr) :: e2a_tot, p_tot, rho
     ! sound speed, adiabatic index at frozen composition
     real (kind=pr) :: cs2_crust_fr, gamma_crust_fr
     ! enthalpy
     real (kind=pr) :: enthalpy
     !
  END type neutronStar_crust
  

  TYPE neutronStar_pastaInputs
!   input variables to pasta routine
     real (kind=pr), dimension(neutronStar_nunif)   :: xunif, yunif, xcl, ycl, xNb
     real (kind=pr), dimension(neutronStar_nunif)   :: rhounif, rhocl
     real (kind=pr), dimension(neutronStar_nunif)   :: csunif, cscl
     real (kind=pr), dimension(neutronStar_nunif)   :: enthunif, enthcl
     integer                                   :: ipmax, idshift
!     integer      , dimension(neutronStar_nunif)    :: id
  END TYPE neutronStar_pastaInputs

  TYPE neutronStar_pastaOutputs
!   output variables to pasta routine
     real (kind=pr)                :: Nb_cl, Nb_unif
     integer                       :: ip_cl, ip_unif
  END TYPE neutronStar_pastaOutputs


end module neutronStarType
