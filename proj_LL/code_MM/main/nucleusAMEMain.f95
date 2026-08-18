! ===================================================
!
!                       MAIN PROGRAM
!
! ===================================================

! --------------------------NOTES------------------------------
!
!
! ----------------------Public types---------------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 22-01-2018
! Latest revision - 28-03-2021
! ===================================================

Program nucleusAMEMain
  !
  use acc; use cst;
  use nucleusAMEIo, only : &
       nucleusAME_write_nuc_py, &
       nucleusAME_write_nuc
  use nucleusType;
  use commType;
  !
  implicit none
  !
  ! +++++++++++++++++++
  ! local variable
  ! +++++++++++++++++++
  !
  ! for python only:
  ! +++++++++++++++++++
  !
  real (kind=pr), dimension(:,:), allocatable          :: aNuc
  real (kind=pr), dimension(:,:), allocatable          :: aOut
  integer                                              :: nNuc, iNuc
  !
  ! for fortran only:
  ! +++++++++++++++++++
  !
  character (len=common_length_max) :: fs_force
  character(len=50)                 :: path
  character(len=20)                 :: name
  !
  ! for all:
  ! +++++++++++++++++++
  !
  !
  ! for CPU time
  ! +++++++++++++++++++
  !
  real (kind=pr)      :: t0, ttot, cpu0, cpu1, cputot
  !
  ! ======================================================
  ! BEGINING OF THE MAIN CODE
  ! ======================================================
  !
  ! Store init time
  !
  t0=second()
  !
  call cpu_time(cpu0)
  !
  if (lpy) then
     !
     ! ======================================================
     ! TEST PYTHON CODE
     ! ======================================================
     !
     ! calculate finite nucleus taking as input A,Z,ncl
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"READ AME2016 nucleus with A, Z as input (python)"
     if (lverb) write(*,*)
     !
     ! Read inputs
     !
     ! input array: mass number, charge (A,Z)
     !     
     nNuc = 7
     !
     allocate(aNuc(nNuc,2))
     allocate(aOut(nNuc,6))
     aNuc(:,1) = (/ 50, 48, 56, 78, 100, 132, 208 /)
     aNuc(:,2) = (/ 17, 20, 28, 28,  50,  50,  82 /)
     !
     call nucleusAME_write_nuc_py(nNuc, aNuc, aOut)
     !
     ! Show results on screen
     !
     if (lverb) write(*,'(a4,30a12)')"inuc","A","Z","Ecl","err","Ecl/A","err"
     !
     do iNuc = 1, nNuc
        write(*,'(i4,30f12.4)')iNuc,aOut(iNuc,:)
     enddo
     !
     deallocate(aNuc,aOut)
     !
  else
     !
     ! ======================================================
     ! FORTRAN CODE
     ! ======================================================
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"READ AME2016 nucleus with A, Z as input (fortran)"
     if (lverb) write(*,*)
     !
     call nucleusAME_write_nuc()
     !
  endif
  !
  ! ======================================================
  ! CPU TIME
  ! ======================================================
  !
  ttot=second()-t0
  if(ttot.lt.0.0d0) ttot=ttot+86.4d3
  call cpu_time(cpu1)
  cputot=cpu1-cpu0
  if (lverb) write(6,*)
  if (lverb) write(6,'(''  Elapsed time = '',f10.2,'' seconds'')') ttot
  if (lverb) write(6,'(''      CPU time = '',f10.2,'' seconds'')') cputot
  if (lverb) write(6,*)
   !
  ! ======================================================
  ! END OF THE MAIN CODE
  ! ======================================================
  !
end Program nucleusAMEMain



!  -------------------------------------------------------------
!  -------------------------------------------------------------
!
!    END OF THE MAIN CODE
!
!  -------------------------------------------------------------
!  -------------------------------------------------------------

