! ===================================================
!
!                       MAIN PROGRAM
!
! ===================================================

! --------------------------NOTES------------------------------
!
!  Compute the free Fermi gas (FFG) equation of state.
!
! ----------------------Public types---------------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 14-02-2021
! Latest revision - 06-04-2021
! ===================================================

Program matterFFGT0Main
  !
  use acc; use cst;
  use commType;
  use matterFFGT0Io, only : &
       matterFFGT0_write_AM_py, &
       matterFFGT0_write_AM
  use matterFFGT0Type;
  !
  implicit none
  !
  ! +++++++++++++++++++
  ! local variables
  ! +++++++++++++++++++
  !
  ! for python only:
  ! +++++++++++++++++++
  !
  character(len=common_length_max)             :: ffgtype
  real (kind=pr), dimension(matterFFGT0_Param) :: ffgparam
  real (kind=pr), dimension(:),   allocatable  :: aDen
  real (kind=pr), dimension(:,:), allocatable  :: aOut
  real (kind=pr)      :: stepDen, mc2
  integer             :: nDen, iden, deg
  !
  ! for fortran only:
  ! +++++++++++++++++++
  !
  character(len=50)            :: path
  character(len=20)            :: name
  !
  ! for all:
  ! +++++++++++++++++++
  !
  real (kind=pr)  :: d_nuc
  !
  ! for CPU time:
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
     ! calculate the FFG-EOS in AM taking as input density parameters
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"Calculate FFG EOS in AM with densities as input"
     if (lverb) write(*,*)
     !
     ! Read inputs
     !
     ffgtype="NR"
     !ffgtype="RL"
     !ffgtype="UR"
     ffgparam = (/ 939.0, 4.0 /)
     !
     ! Density array
     !
     nDen = 10 ! 20
     stepDen = 0.1 ! CST_nsat / 5._pr
     !
     allocate(aDen(nDen))
     allocate(aOut(nDen,14))
     do iden = 1, nDen
        aDen(iden) = iden*stepDen
     enddo
     !
     ! Call (and test) the routine dedicated to python
     !
     call matterFFGT0_write_AM_py(ffgtype,ffgparam,nDen,aDen,aOut)
     !
     ! Show results on screen
     !
     if (lverb) write(*,'(a4,22a12)')"iden", "n", "kF", &
          & "rho", "E/N", "E/V", "mu", "nu", "EF", "P", "h", "k", "cs^2_nuc"
     !
     do iden = 1, nDen
        write(*,'(i4,30f12.4)')iden,aOut(iden,1:2),aOut(iden,8:10),&
             & aOut(iden,5:7),aOut(iden,11:14)
     enddo
     deallocate(aDen)
     !
  else
     !
     ! ======================================================
     ! FORTRAN CODE
     ! ======================================================
     !
     ! calculate the FFG-EOS in AM
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"Calculate FFG EOS in AM"
     if (lverb) write(*,*)
     !
     ! Set up the output file name: the folder storage and name
     ! are optional and you can define them here:
     ! path="../res/"
     ! name="test"
     !
     d_nuc = 0.0
     !
     call matterFFGT0_write_AM(d_nuc)
!     call matterFFGT0_write_AM(d_nuc,path,name)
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
end Program MATTERFFGT0MAIN



