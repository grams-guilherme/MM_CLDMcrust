! =============================================================
!
!                      MODULE type
!
! =============================================================
!
! ----------------------Public types---------------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! Date: 29-04-2021
! Latest revision - 29-04-2021
! -------------------------------------------------------------

module commType
  !
  use acc;
  !
  implicit none
  !
  ! ===================================================
  ! PARAMETERS
  ! ===================================================
  !
  ! number of data
  !
  integer, parameter :: common_ndata = 10000
  !
  ! maximum length of input strings
  !
  integer, parameter :: common_length_1 = 1
  integer, parameter :: common_length_2 = 2
  integer, parameter :: common_length_3 = 3
  integer, parameter :: common_length_4 = 4
  integer, parameter :: common_length_5 = 5
  integer, parameter :: common_length_6 = 6
  integer, parameter :: common_length_7 = 7
  integer, parameter :: common_length_max = 200
  !
  ! maximal number of density iteration
  !
  integer, parameter :: common_nden = 1000
  ! verbose / noverbose mode:
  !logical, parameter :: lverb = .true.
  logical, parameter :: lverb = .false.
  !logical, parameter :: lverb_ffg = .true.
  logical, parameter :: lverb_ffg = .false.
  !logical, parameter :: lverb_inp = .true.
  logical, parameter :: lverb_inp = .false.
  !logical, parameter :: lverb_ns = .true.
  logical, parameter :: lverb_ns = .false.
  !logical, parameter :: lverb_tov = .true.
  logical, parameter :: lverb_tov = .false.
  !logical, parameter :: lverb_nuc = .true.
  logical, parameter :: lverb_nuc = .false.
  logical, parameter :: lverb_fit = .true.
  !logical, parameter :: lverb_fit = .false.
  !logical, parameter :: lverb_newraph = .true.
  logical, parameter :: lverb_newraph = .false.
  !
  ! for python wrapper:
  !logical, parameter :: lpy = .true.
  logical, parameter :: lpy = .false.
  !logical, parameter :: lipy = .true.
  logical, parameter :: lipy = .false.
  !
  ! ===================================================
  ! TYPED VARIABLES
  ! ===================================================
  !
  ! ---------------------------------------
  ! Output file name
  ! ---------------------------------------
  !
  TYPE common_outfname
     !
     character (len=50)   :: path
     character (len=50)   :: pathCOMPOSE, pathLORENE, pathOMNI, pathTOV
     character (len=20)   :: name
     character (len=70)   :: full
     character (len=70)   :: fullCOMPOSE, fullLORENE, fullOMNI, fullTOV
     !
  END type common_outfname
  !
  !
end module commType
