!
! =============================================================
!
!                      MODULE matterFFGT0type
!
! =============================================================
!
! --------------------------NOTES------------------------------
!
!  Compute the free Fermi gas (FFG) equation of state.
!  
!
! ----------------------Public types---------------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 14-02-2021
! Latest revision - 05-04-2021
! -------------------------------------------------------------
!
module matterFFGT0Type
  !
  use ACC; use CST;
  use commType;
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
!  integer, parameter :: matterFFGT0_length_max = 20
  !
  integer, parameter :: matterFFGT0ArgMax = 3
  integer, parameter :: matterFFGT0_Param = 2
  !
  ! maximal number of density iteration
  !
!  integer, parameter :: matterFFGT0_nden = 1000
  !
  ! ---------------------------------------
  ! Control the outputs printed on the screen
  ! ---------------------------------------
  !
  ! verbose mode, noverbose mode
  !logical, parameter :: matterFFGT0_lverb = .true.
!  logical, parameter :: matterFFGT0_lverb = .false.
  ! for python wrapper
!  logical, parameter :: matterFFGT0_py = .true.
!  logical, parameter :: matterFFGT0_py = .false.
  !
  ! ***************************************
  ! ***************************************
  ! Definition of object type variables
  ! ***************************************
  ! ***************************************
  !
  ! ---------------------------------------
  ! Empirical Parameters
  ! ---------------------------------------
  !
  TYPE matterFFGT0_nep
     real (kind=pr), dimension(0:2,0:4)  :: nep
     real (kind=pr)                      :: nsat
     real (kind=pr)                      :: eFFGsat
  END type matterFFGT0_nep
  !
  ! ---------------------------------------
  ! Coefficients
  ! ---------------------------------------
  !
  TYPE matterFFGT0_Coef
     character (common_length_2)  :: ffgtype
     real (kind=pr)               :: mc2, deg
  END type matterFFGT0_Coef
  !
  ! ---------------------------------------
  ! Output file names
  ! ---------------------------------------
  !
  TYPE matterFFGT0_outfname
     !
     character (len=50)   :: path
     character (len=20)   :: name
     character (len=70)   :: full
     !
  END type matterFFGT0_outfname
  !
  ! ---------------------------------------
  ! set densities
  ! ---------------------------------------
  !
  TYPE matterFFGT0_den
     real (kind=pr)                  :: n
     real (kind=pr)                  :: kf
  END type matterFFGT0_den
  !
  ! ---------------------------------------
  ! baryons at T=0
  ! ---------------------------------------
  !
  TYPE matterFFGT0_thermo
     ! Landau mass
     real (kind=pr)                  :: ms
     ! total baryon energy
     real (kind=pr)                  :: e2n, e2v, eFFG ! total energy
     real (kind=pr)                  :: rho ! total energy including the rest mass
     ! Chemical potentials
     real (kind=pr)                  :: mu, nu, EF, umf
     ! Mean-field
     real (kind=pr)                  :: umf_n ! n and p mean field
     ! pressure
     real (kind=pr)                  :: pre ! total pressure
     ! 2nd order devivatives
     ! incompressibility
     real (kind=pr)                  :: k ! total incompressibility
     ! enthalpy
     real (kind=pr)                  :: h 
     ! Baryon sound velocity square
     real (kind=pr)                  :: cs2 ! sound velocity
  END type matterFFGT0_thermo
  !
end module matterFFGT0Type
