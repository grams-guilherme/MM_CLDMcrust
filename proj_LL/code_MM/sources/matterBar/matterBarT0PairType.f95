!
! =============================================================
!
!                      MODULE matterBarT0Pairtype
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
! Latest revision - 04-04-2021
! -------------------------------------------------------------
!
module matterBarT0PairType
  !
  use ACC; use CST;
  use commType;
  !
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
  ! Number of parameters to read: 13 empirical parameters
  ! plus 5 variables for non-quadraticities
  ! and b is changed in to bsat and bsym
  integer, parameter :: matterBarT0PairParamMax = 8
  integer, parameter :: matterBarT0PairArgMax = 2 + matterBarT0PairParamMax
  !
  ! maximal number of density iteration
  !
!  integer, parameter :: matterBarT0Pair_nden = 1000
  !
  ! ---------------------------------------
  ! Control the outputs printed on the screen
  ! ---------------------------------------
  !
  ! verbose mode (=1), noverbose mode (=0)
!  logical, parameter :: matterBarT0All_lverb = .true.
!  logical, parameter :: matterBarT0All_lverb = .false.
  ! for python wrapper
!  logical, parameter :: matterBarT0All_py = .true.
!  logical, parameter :: matterBarT0All_py = .false.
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
!  TYPE matterBarT0Pair_nep
!     real (kind=pr), dimension(0:2,0:4)  :: nep
!  END type matterBarT0Pair_nep
  !
  ! ---------------------------------------
  ! Coefficients
  ! ---------------------------------------
  !
!  TYPE matterBarT0Pair_Coef
!     real (kind=pr), dimension(matterBarT0PairParamMax)  :: par
!     character (len=4)                   :: type
!     character (len=4)                   :: fit
!     real (kind=pr)                      :: pol
!     real (kind=pr), dimension(0:2,0:4)  :: nep
!  END type matterBarT0Pair_Coef
  !
!  TYPE matterBarT0Pair_ms
!     real (kind=pr)                  :: kapsat, kapsym
!     real (kind=pr)                  :: kapsat2, kapsym2
!     real (kind=pr)                  :: nsat
!  END type matterBarT0Pair_ms
  !
  ! ---------------------------------------
  ! Output file name
  ! ---------------------------------------
  !
  TYPE matterBarT0Pair_outfname
     character (len=50)   :: path
     character (len=20)   :: name
     character (len=70)   :: full
  END type matterBarT0Pair_outfname
  !
  ! ---------------------------------------
  ! baryons at T=0
  ! ---------------------------------------
  !
  TYPE matterBarT0Pair_thermo
     ! low-density approximation
     real (kind=pr)                  :: gap_lowd_n, gap_lowd_p
     ! gap
     real (kind=pr)                  :: gap_n, gap_p
     ! Landau mass
     real (kind=pr)                  :: ms_n, ms_p
     ! total baryon energy
     real (kind=pr)                  :: e2v_n, e2v_p ! total energy (kinetic+potential) for n=4
     real (kind=pr)                  :: e2a_nuc, e2v_nuc ! total energy (kinetic+potential) for n=4
     real (kind=pr)                  :: rho_nuc ! total energy including the rest mass
     ! symmetry energy 
     real (kind=pr)                  :: esym_nuc ! total symmetry energy (kinetic+potential) for n=4
     ! symmetry energy S_2
     real (kind=pr)                  :: esym2_nuc ! total symmetry energy (kinetic+potential) for n=4
     ! Chemical potentials
     real (kind=pr)                  :: mu_n, mu_p, mu_np, nu_n, nu_p
     ! Mean-field
     real (kind=pr)                  :: umf_n, umf_p ! n and p mean field for n=4
     ! 1st order devivatives
     ! pressure
     real (kind=pr)                  :: pre_nuc ! total pressure for n=4
     ! 2nd order devivatives
     ! incompressibility
     real (kind=pr)                  :: K_nuc ! total incompressibility for n=4
     ! enthalpy
     real (kind=pr)                  :: h_nuc
     ! Baryon sound velocity square
     real (kind=pr)                  :: cs2_nuc ! sound velocity for n=4
     ! pressure derivatives
     !
  END type matterBarT0Pair_thermo
  !
  !
end module matterBarT0PairType
