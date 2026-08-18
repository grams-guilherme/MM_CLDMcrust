! =============================================================
!
!                      MODULE crusttype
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


module crustType

  use acc;

  implicit none

  ! ===================================================
  ! PARAMETERS
  ! ===================================================
 
  ! Fixes the number of point density for the search of the EOS
  integer, parameter   :: crust_nunif = 5000
  ! Fixes the number of point density for the output crust object
  integer, parameter   :: crust_neos = 1500
  ! Fixes the number of variables at the ns crust
  integer, parameter   :: crust_nVar = 4
  ! Fixes the number of flags for the ns crust
  integer, parameter   :: crust_nFlags = 2
  ! verbose mode (=1), noverbose mode (=0)
!  logical, parameter :: crust_lverb = .true.
!  logical, parameter :: crust_lverb = .false.
  ! for python wrapper: here no wrapper
!  logical, parameter :: crust_py = .true.
!  logical, parameter :: crust_py = .false.

  ! ===================================================
  ! TYPED VARIABLES
  ! ===================================================

  TYPE crust_variables
     real (kind=pr) :: Acl, Zcl, ncl, Ye, ng
  END type crust_variables

  TYPE crust_inputs
     character (len=20) :: model
     real (kind=pr)     :: nb, temp
     real (kind=pr)     :: den_min, den_max, den_log_max, den_GS
     real (kind=pr)     :: Acl_init, Ye_init, ncl_init    
     integer            :: dobeta,doGS
     integer            :: FS, fit
     character (len=10) :: nucEP     
!     character (len=30) :: fname_type
 END TYPE crust_inputs

  TYPE crust_parameters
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
 END TYPE crust_parameters 

  TYPE crust_UnifiedEoS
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
     real (kind=pr), dimension(5,crust_nunif)    :: eos
     real (kind=pr), dimension(5,crust_nunif)    :: eosLog
     real (kind=pr), dimension(17,crust_nunif)   :: crust
!     real (kind=pr), dimension(3,crust_nunif)    :: eosSolUnit 
     !   -crust%eos2(1,i): neutron chemical potential (MeV)
     !   -crust%eos2(2,i): total energy density (MeV fm-3)
     !   -crust%eos2(3,i): total pressure (MeV fm-3)
     !   -crust%eos2(4,i): square of the total sound velocity (in c2) from backward finite diffference
     real (kind=pr), dimension(4,crust_nunif)    :: eos2
     real (kind=pr), dimension(4,crust_nunif)    :: eos2Log
     ! in Solar Units
     real (kind=pr), dimension(4,crust_nunif)    :: eosSu
     real (kind=pr), dimension(4,crust_nunif)    :: eosSuLog
     !  to compose
     real (kind=pr), dimension(16,crust_nunif)    :: eosCompose
     real (kind=pr), dimension(16,crust_nunif)    :: eosComposeLog
     !     
  END type crust_UnifiedEoS
  
  TYPE crust_eos_outputs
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
     real (kind=pr), dimension(5,crust_neos)    :: eos
     real (kind=pr), dimension(5,crust_neos)    :: EosLog
     !
     real (kind=pr), dimension(4,crust_nunif)    :: eos2
     real (kind=pr), dimension(4,crust_nunif)    :: eos2Log
     !
     real (kind=pr), dimension(4,crust_nunif)    :: eosSu
     real (kind=pr), dimension(4,crust_nunif)    :: eosSuLog
     !  to compose
     real (kind=pr), dimension(16,crust_nunif)    :: eosCompose
     real (kind=pr), dimension(16,crust_nunif)    :: eosComposeLog
     !
  END type crust_eos_outputs

  TYPE crust_crust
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
     ! sound speed
     real (kind=pr) :: cs
     ! enthalpy
     real (kind=pr) :: enthalpy
     !
  END type crust_crust
  

  TYPE crust_pastaInputs
!   input variables to pasta routine
     real (kind=pr), dimension(crust_nunif)   :: xunif, yunif, xcl, ycl, xNb
     real (kind=pr), dimension(crust_nunif)   :: rhounif, rhocl
     real (kind=pr), dimension(crust_nunif)   :: csunif, cscl
     real (kind=pr), dimension(crust_nunif)   :: enthunif, enthcl
     integer                                   :: ipmax, idshift
!     integer      , dimension(crust_nunif)    :: id
  END TYPE crust_pastaInputs

  TYPE crust_pastaOutputs
!   output variables to pasta routine
     real (kind=pr)                :: Nb_cl, Nb_unif
     integer                       :: ip_cl, ip_unif
  END TYPE crust_pastaOutputs


end module crustType
