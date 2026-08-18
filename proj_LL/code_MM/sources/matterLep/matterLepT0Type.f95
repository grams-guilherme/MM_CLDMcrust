!
! =============================================================
!
!                      MODULE matterLepT0Type
!
! =============================================================
!
! --------------------------NOTES------------------------------
!
!  Defines the types used in eos modules and modules
!  
!
! ----------------------Public types---------------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 27-03-2021
! Latest revision - 27-03-2021
! -------------------------------------------------------------
!
module matterLepT0Type
  !
  use ACC; use CST;
  use commType;
  !use matterFFGT0Type;
  !
  implicit none
  !
  ! ***************************************
  ! ***************************************
  ! Definition of parameters
  ! ***************************************
  ! ***************************************
  !
  ! ---------------------------------------
  ! Parameters
  ! ---------------------------------------
  !
!  integer, parameter :: matterLepT0_nden = 1000
  !
  ! ---------------------------------------
  ! Control the outputs printed on the screen
  ! ---------------------------------------
  !
  ! verbose mode (=1), noverbose mode (=0)
!  logical, parameter :: matterLepT0_lverb = .true.
!  logical, parameter :: matterLepT0_lverb = .false.
  ! for python wrapper
!  logical, parameter :: matterLepT0_py = .true.
!  logical, parameter :: matterLepT0_py = .false.
  !
  ! ***************************************
  ! ***************************************
  ! Definition of object type variables
  ! ***************************************
  ! ***************************************
  !
  ! ---------------------------------------
  ! set coefficients
  ! ---------------------------------------
  !
  TYPE matterLepT0_coef
     ! electrons
     character (common_length_max)  :: e_type
     real (kind=pr), dimension(2)        :: e_param
     ! muons
     character (common_length_max)  :: muon_type
     real (kind=pr), dimension(2)        :: muon_param
     ! neutrino electron
     character (common_length_max)  :: nue_type
     real (kind=pr), dimension(2)        :: nue_param
     ! neutrino muon
     character (common_length_max)  :: numuon_type
     real (kind=pr), dimension(2)        :: numuon_param
  END type matterLepT0_coef
  !
  ! ---------------------------------------
  ! Output files
  ! ---------------------------------------
  TYPE matterLepT0_outfname
     !
     character (len=50)   :: path
     character (len=20)   :: name
     character (len=70)   :: full
     !
  END type matterLepT0_outfname
  !
  ! ---------------------------------------
  ! set densities
  ! ---------------------------------------
  !
  TYPE matterLepT0_den
     ! charged lepton densities
     real (kind=pr)                  :: n_e, n_muon, n_lep
     real (kind=pr)                  :: n_le, n_lmuon
     real (kind=pr)                  :: n_q
     real (kind=pr)                  :: x_e, x_muon
     real (kind=pr)                  :: kf_e, kf_muon
     ! neutrino densities
     real (kind=pr)                  :: n_nue, n_numuon, n_nu
     real (kind=pr)                  :: x_nue, x_numuon
     real (kind=pr)                  :: kf_nue, kf_numuon
  END type matterLepT0_den
  !
  ! ---------------------------------------
  ! electrons, muons and neutrons at T=0
  ! ---------------------------------------
  !
  TYPE matterLepT0_thermo
     real (kind=pr)                  :: e2n_lep ! energy
     real (kind=pr)                  :: e2n_e, e2n_muon, e2n_nue, e2n_numuon 
     real (kind=pr)                  :: rho_lep ! energy-density including rest mass
     real (kind=pr)                  :: rho_e, rho_muon, rho_nue, rho_numuon 
     real (kind=pr)                  :: e2v_lep ! energy
     real (kind=pr)                  :: e2v_e, e2v_muon, e2v_nue, e2v_numuon 
     real (kind=pr)                  :: pre_lep ! pressure
     real (kind=pr)                  :: pre_e, pre_muon, pre_nue, pre_numuon 
     real (kind=pr)                  :: mu_e, mu_muon, mu_nue, mu_numuon 
     real (kind=pr)                  :: nu_e, nu_muon, nu_nue, nu_numuon 
     real (kind=pr)                  :: k_lep
     real (kind=pr)                  :: h_lep
     real (kind=pr)                  :: cs2_lep
  end type matterLepT0_thermo
  !
end module matterLepT0Type
