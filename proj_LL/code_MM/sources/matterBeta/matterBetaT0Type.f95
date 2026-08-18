!
! =============================================================
!
!                      MODULE matterBetaT0Type
!
! =============================================================
!
! --------------------------NOTES------------------------------
!
!  Defines the types used in metaeos modules and modules
!  
!
! ----------------------Public types---------------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 22-01-2018
! Latest revision - 07-04-2021
! -------------------------------------------------------------
!
!
module matterBetaT0Type
  
  use ACC; use CST;
  use commType;
  !  use matterBarT0AllType;

  implicit none
  !
  ! ***************************************
  ! ***************************************
  ! Definition of parameters and global variables
  ! ***************************************
  ! ***************************************
  !
  ! ---------------------------------------
  ! Parameters
  ! ---------------------------------------
  !
  integer, parameter :: matterBetaT0ArgMax = 1
!  integer, parameter :: matterBetaT0_param_max = 30
!  integer, parameter :: matterBetaT0ArgMax = 4 + matterBarT0AllParamMax
  !
  ! maximal number of density iteration
  !
!  integer, parameter :: matterBetaT0_nden = 1000
  !
  ! ---------------------------------------
  ! Control the outputs printed on the screen
  ! ---------------------------------------
  !
  ! verbose mode (=1), noverbose mode (=0)
!  logical, parameter :: matterBetaT0_lverb = .true.
!  logical, parameter :: matterBetaT0_lverb = .false.
!  logical, parameter :: matterBetaT0_py = .true.
!  logical, parameter :: matterBetaT0_py = .false.
  !
  ! ***************************************
  ! ***************************************
  ! Definition of object type variables
  ! ***************************************
  ! ***************************************
  !
  ! ---------------------------------------
  ! Output file names
  ! ---------------------------------------
  !
  TYPE matterBetaT0_outfname
     !
     character (len=50)   :: path
     character (len=20)   :: name
     character (len=70)   :: full
     !
  END type matterBetaT0_outfname
  !
  ! ---------------------------------------
  ! Densities
  ! ---------------------------------------
  !
  TYPE matterBetaT0_den
     !
     !real (kind=pr)       :: d_nuc
     !real (kind=pr)       :: n_muon
     !real (kind=pr)       :: n_nue
     !real (kind=pr)       :: n_numuon
     !
     ! nucleon densities
     !
     real (kind=pr)                  :: n_sat
     real (kind=pr)                  :: d_nuc, x_n, x_p
     real (kind=pr)                  :: n_nuc, n_n, n_p
     real (kind=pr)                  :: kf_nuc, kf_n, kf_p
     ! Fermi energy
     real (kind=pr)                  :: EF_n, EF_p
     ! Density of state
     real (kind=pr)                  :: gF_n, gF_p
     !
     ! Quark density
     !
     real (kind=pr)                  :: kf_nuc_min, kf_n_min, kf_p_min
     real (kind=pr)                  :: x_u, x_d, x_s
     real (kind=pr)                  :: delta, kf_q, kf_u, kf_d, kf_s
     real (kind=pr)                  :: n_u, n_d, n_s, n_q, d_q
     !
     ! baryon densities
     !
     real (kind=pr)                  :: n_b, d_b
     !
     ! charged lepton densities
     !
     real (kind=pr)                  :: y_e, y_muon, y_lep, y_qCharge  ! y_i = n_i / n_b
     real (kind=pr)                  :: y_le, y_lmuon
     real (kind=pr)                  :: n_e, n_muon, n_lep
     real (kind=pr)                  :: n_le, n_lmuon
     real (kind=pr)                  :: n_qCharge
     real (kind=pr)                  :: x_e, x_muon              ! x_i = n_i / n_lep
     real (kind=pr)                  :: kf_e, kf_muon
     !
     ! neutrino densities
     !
     real (kind=pr)                  :: n_nue, n_numuon, n_nu
     real (kind=pr)                  :: x_nue, x_numuon
     real (kind=pr)                  :: kf_nue, kf_numuon
     !
  END type matterBetaT0_den
  !
  TYPE matterBetaT0_thermo
     !
     ! low-density approximation
     real (kind=pr)                  :: gap_lowd_n, gap_lowd_p
     ! gap
     real (kind=pr)                  :: gap_n, gap_p
     ! energy
     real (kind=pr)                  :: e2a_nuc, e2v_nuc, rho_nuc
     real (kind=pr)                  :: e2a_b, e2v_b, rho_b
     real (kind=pr)                  :: e2a_q, e2v_q, rho_q
!     real (kind=pr)                  :: rho_b, rho_nuc, rho_q, rho_noq
!     real (kind=pr)                  :: e2v_b, e2a_b, e2v_noq, e2a_noq
!     real (kind=pr)                  :: e2v_n, e2v_p
!     real (kind=pr)                  :: e2a_nuc, e2v_nuc ! total energy (kinetic+potential) for n=4
     ! symmetry energy (to be done)
     real (kind=pr)                  :: esym_b, esym2_b
     real (kind=pr)                  :: esym_nuc, esym2_nuc
     real (kind=pr)                  :: esym_q, esym2_q
     ! effective mass (to be done)
     real (kind=pr)                  :: ms_n, ms_p
     ! mean field (to be done)
     real (kind=pr)                  :: umf_n, umf_p
     ! chemical potential
     real (kind=pr)                  :: mu_n, mu_p, mu_np, mu_u, mu_d, mu_s
     real (kind=pr)                  :: EF_n, EF_p
     real (kind=pr)                  :: mu_e, mu_muon, mu_nue, mu_numuon
     ! other (to be done)
     real (kind=pr)                  :: nu_n, nu_p, nu_np, nu_u, nu_d, nu_s
     real (kind=pr)                  :: nu_e, nu_muon, nu_nue, nu_numuon
     ! pressure
     real (kind=pr)                  :: pre_nuc, pre_b, pre_q
     ! incompressibility
     real (kind=pr)                  :: k_nuc, k_b, k_q
     ! enthalpy
     real (kind=pr)                  :: h_nuc, h_b, h_q
     ! sound velocity
     real (kind=pr)                  :: cs2_nuc, cs2_b, cs2_q
  END type matterBetaT0_thermo
  !
end module matterBetaT0Type
