! =============================================================
!
!                      MODULE neutronStartype
!
! =============================================================
!
! --------------------------NOTES------------------------------
!
!
! ----------------------Public types---------------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! Date: 15-11-2021
! Latest revision - 15-11-2021
! -------------------------------------------------------------
!
module tovSolverType
  !
  use acc;
  use commType;
  !
  implicit none
  !
  ! ===================================================
  ! PARAMETERS
  ! ===================================================
  !
  ! Fixes the number of point density for the search of the EOS
  !  integer, parameter   :: neutronStar_nunif = 5000
  ! Fixes the number of point density for the output crust object
  !  integer, parameter   :: neutronStar_neos = 1500
  ! Fixes the number of variables at the ns crust
  !  integer, parameter   :: neutronStar_nVar = 4
  ! Fixes the number of flags for the ns crust
  !  integer, parameter   :: neutronStar_nFlags = 2
  ! verbose mode (=1), noverbose mode (=0)
  !  logical, parameter :: neutronStar_lverb = .true.
  !  logical, parameter :: neutronStar_lverb = .false.
  ! for python wrapper: here no wrapper
  !  logical, parameter :: neutronStar_py = .true.
  !  logical, parameter :: neutronStar_py = .false.
  !
  integer, parameter :: tov_nrad = 100000 ! number of points in the radial mesh
  !  integer, parameter :: tov_neos = 1500 ! number of densities for the EOS
  integer, parameter :: tov_nvar = 29 ! number of variables transfered in atov vector
  integer, parameter :: tovSolver_nden = 500 ! number of densities for the TOV solver
  !
  ! ===================================================
  ! TYPED VARIABLES
  ! ===================================================
  !
  TYPE TY_TOV_inputs
     ! Type Description
     character (len=common_length_max) :: eosfname
     character (len=common_length_3) :: eosform
     character (len=common_length_6) :: eqdif, method
     character (len=common_length_1)  :: domi, dotd
     real (kind=pr)     :: dradmax, dradmin, brad
     real (kind=pr)     :: nbc, nbexit
     ! Minimal pressure defining the radius (P<pressMin) in dyn/cm2
     real (kind=pr)     :: pressMin
     real (kind=pr)     :: aom0
!     character (len=30) :: fname_type
!     character (len=50) :: fname_full
  END TYPE TY_TOV_inputs
  !
  TYPE TY_TOV_spline
     ! Precomputed spline
     real (kind=pr), dimension(common_nden) :: helpPNba,auPNba
     real (kind=pr), dimension(common_nden) :: helpPRho,auPRho
     real (kind=pr), dimension(common_nden) :: helpPCs2,auPCs2
     !
     real (kind=pr), dimension(common_nden) :: helpNPre,auNPre
     real (kind=pr), dimension(common_nden) :: helpNRho,auNRho
     real (kind=pr), dimension(common_nden) :: helpNCs2,auNCs2
  END TYPE TY_TOV_spline
  !
  TYPE TY_TOV_EOS
     character (len=common_length_3)        :: eosform
     integer                                :: neos
     real (kind=pr)                         :: rhomax, nbmax
     ! crust-core energy-density
     real (kind=pr)                         :: rhomin
     real (kind=pr)                         :: rhocc
     integer                                :: icc
     ! drip energy-density
     real (kind=pr)                         :: rhodrip
     !
     real (kind=pr), dimension(common_nden)    :: EosLogNba ! baryon density (fm-3)
     real (kind=pr), dimension(common_nden)    :: EosLogPre ! total pressure (dyn cm-2)
     real (kind=pr), dimension(common_nden)    :: EosLogRho ! total energy density (g cm-3)
     real (kind=pr), dimension(common_nden)    :: EosLogCs2 ! square of the total sound velocity (in c2)
     real (kind=pr), dimension(common_nden)    :: EosLogEnthalpy ! enthalpy per particle
  END type TY_TOV_EOS
  !
  TYPE TY_TOV_outputs
     real (kind=pr), dimension(tov_nrad) :: radi, dradi, mvr, pvr, nbvr, rhovr
     real (kind=pr), dimension(tov_nrad) :: cs2, phivr, mpvr, cs2vr
     real (kind=pr)    :: rhoav
     integer           :: imax ! index of the radius
     real (kind=pr)    :: radtot, radtot_err ! total radius
     real (kind=pr)    :: m, m_err ! total mass
     real (kind=pr)    :: radcc, radcc_err ! radius of the inner crust
     real (kind=pr)    :: raddrip, raddrip_err ! radius of the inner-outer crust transition
     real (kind=pr)    :: nbaryon ! Number of baryons
     real (kind=pr)    :: mp ! proper mass
     real (kind=pr)    :: pmin ! Minumum period in ms (From Chabanat NPA627 page 710 (1997)
     real (kind=pr)    :: mbar, zsurf, be
     !
     real (kind=pr)    :: pc ! central pressure in dyn/cm2
     real (kind=pr)    :: rhoc ! central energy density in g/cm3
     real (kind=pr)    :: cs2c ! central sound speed
     real (kind=pr)    :: xpc ! central proton fraction
     !    real (kind=pr)    :: xp_c, xp_c_DURCA
  END TYPE TY_TOV_outputs
  !
  TYPE TY_TOVROT_outputs
     real (kind=pr)    :: omega
     real (kind=pr)    :: mi, mi_err
     real (kind=pr)    :: migr, migr_err
  END type TY_TOVROT_outputs
  !
  TYPE TY_TOVTD_outputs
     real (kind=pr)    :: yR, yR_err
     real (kind=pr)    :: beta, beta_err ! compactness parameter
     real (kind=pr)    :: k2, k2_err ! tidal love number
     real (kind=pr)    :: tdlda, tdlda_err ! dimensionless tidal deformability (lambda)
     real (kind=pr), dimension(tov_nrad) :: y, dy, func_F, func_r2Q
  END type TY_TOVTD_outputs
  !
  !
END MODULE tovSolverType
