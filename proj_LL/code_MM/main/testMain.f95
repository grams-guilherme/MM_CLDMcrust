! ===================================================
!
!                       MAIN PROGRAM
!
! ===================================================

! --------------------------NOTES------------------------------
!
!  Simple test for the python wrapper interface.
!
! ----------------------Public types---------------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 15-03-2021
! Latest revision - 15-03-2021
! ===================================================

Program testMain
  !
  use acc; use cst;
  use testIo;
  use testType;
  !
  implicit none
  !
  ! local variable
  !
  integer                                     :: nDen, iden
  real (kind=pr), dimension(:,:), allocatable :: aDen
  real (kind=pr), dimension(:,:), allocatable :: aOut
  integer, dimension(:,:), allocatable :: aDenI
  integer, dimension(:,:), allocatable :: aOutI
  !
  character (len=4) :: str
  !
  ! CPU time
  !
  real (kind=pr)      :: t0, ttot, cpu0, cpu1, cputot
  !
  ! CPU time
  !
  t0=second()
  !
  call cpu_time(cpu0)
  !
  ! Call helloWorld
  !
  if (test_py) then
     !
     call test_helloWorld_py()
     !
  else
     !
     !call simpleTest_helloWorld()
     !
  endif
  !
  ! Call helloWorldLoop
  !
  nDen = 5
  allocate(aDen(nDen,2))
  do iden = 1, nDen
     aDen(iden,1) = iden
     aDen(iden,2) = 2*iden
  enddo
  !
  if (test_py) then
     !
     call test_helloWorldLoop_py(nDen,aDen)
     !
  else
     !
     !call simpleTest_helloWorldLoop(nDen,aDen)
     !
  endif
  deallocate(aDen)
  !
  ! Call helloWorldLoop 2
  !
  nDen = 5
  allocate(aDen(nDen,2))
  allocate(aOut(nDen,2))
  do iden = 1, nDen
     aDen(iden,1) = iden
     aDen(iden,2) = 2*iden
  enddo
  !
  if (test_py) then
     !
     call test_helloWorldLoop_py2(nDen,aDen,aOut)
     !
  else
     !
     !
  endif
  do iden = 1, nDen
     write(*,*)"aOut2:",aOut(iden,:)
  enddo
  deallocate(aDen,aOut)
  !
  ! Call helloWorldLoop 3
  !
  nDen = 5
  allocate(aDenI(nDen,2))
  allocate(aOutI(nDen,2))
  do iden = 1, nDen
     aDenI(iden,1) = iden
     aDenI(iden,2) = 2*iden
  enddo
  !
  if (test_py) then
     !
     call test_helloWorldLoop_py3(nDen,aDenI,aOutI)
     !
  else
     !
     !
  endif
  do iden = 1, nDen
     write(*,*)"aOut3:",aOutI(iden,:)
  enddo
  deallocate(aDenI,aOutI)
  !
  ! Call helloWorld_str
  !
  str = "abcd"
  !
  if (test_py) then
     !
     call test_helloWorld_str_py(str)
     !
  else
     !
     !call simpleTest_helloWorld_str(str)
     !
  endif
  !
  ttot=second()-t0
  if(ttot.lt.0.0d0) ttot=ttot+86.4d3
  call cpu_time(cpu1)
  cputot=cpu1-cpu0
  if (test_lverb) write(6,*)
  if (test_lverb) write(6,'(''  Elapsed time = '',f10.2,'' seconds'')') ttot
  if (test_lverb) write(6,'(''      CPU time = '',f10.2,'' seconds'')') cputot
  if (test_lverb) write(6,*)
  !
end Program TESTMAIN



!  -------------------------------------------------------------
!  -------------------------------------------------------------
!
!    END OF THE MAIN CODE
!
!  -------------------------------------------------------------
!  -------------------------------------------------------------

