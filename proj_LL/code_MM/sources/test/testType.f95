!
! =============================================================
!
!                      MODULE simpleTesttype
!
! =============================================================
!
! --------------------------NOTES------------------------------
!
!  Simple test for the python wrapper interface.
!  
!
! ----------------------Public types---------------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 15-03-2021
! Latest revision - 15-03-2021
! -------------------------------------------------------------
!
module testType
  !
  use ACC; use CST;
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
  ! Control the outputs printed on the screen
  ! ---------------------------------------
  !
  ! verbose mode, noverbose mode
  logical, parameter :: test_lverb = .true.
!  logical, parameter :: test_lverb = .false.
  ! for python wrapper
  logical, parameter :: test_py = .true.
!  logical, parameter :: test_py = .false.
  !
end module testType
