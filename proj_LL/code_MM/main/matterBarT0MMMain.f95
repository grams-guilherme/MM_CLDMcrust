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
! Latest revision - 06-04-2021
! ===================================================

Program matterBarT0MMMain
  !
  use acc; use cst;
  use commType;
  use matterBarT0MMIo, only : &
       matterBarT0MM_write_AM_py, &
       matterBarT0MM_write_AM
  use matterBarT0AllType;
  !
  implicit none
  !
  ! +++++++++++++++++++
  ! local variable
  ! +++++++++++++++++++
  !
  ! for python only:
  ! +++++++++++++++++++
  character(len=common_length_4)                     :: mm_type
  integer, dimension(matterBarT0All_Param_MM)        :: mm_param
  real (kind=pr), dimension(matterBarT0All_Param_MM) :: mm_paramR
  real (kind=pr), dimension(:,:), allocatable        :: aDen
  real (kind=pr), dimension(:,:), allocatable        :: aOut
  real (kind=pr)                                     :: stepDen
  integer                                            :: nDen, iden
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
  real (kind=pr)      :: d_nuc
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
     ! calculate the Meta-EOS in AM taking as input density parameters
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"Calculate metaEOS in AM with densities as input"
     if (lverb) write(*,*)
     !
     ! Read inputs
     !
     !mm_type="MMPO"
     mm_type="MMNR"
     !mm_type="MMRL"
     mm_paramR = (/ -15.85, 0.1586, 239.3, -88.30, -896.0, &
          & 30.00,  43.92, -152.1,  213.0,  -676.0, &
          & 0.80, 0.030, 0.0, 0.0, 0.0, 0.0, 0.0, 1.22, 0.01 /)
     !mm_paramR(:) = float( mm_param(:) )
     !
     ! Density array
     !
     d_nuc = 0.0
     nDen = 10 !20
     stepDen = 0.1 !CST_nsat / 5._pr
     !
     allocate(aDen(nDen,2))
     allocate(aOut(nDen,72))
     do iden = 1, nDen
        aDen(iden,1) = iden*stepDen
        aDen(iden,2) = d_nuc
     enddo
     !
     ! Call (and test) the routine dedicated to python
     !
     call matterBarT0MM_write_AM_py(mm_type, mm_paramR, nDen, aDen, aOut)
     !
     ! Show results on screen
     !
     if (lverb) write(*,'(a4,22a12)')"iden", "n_b", "d_b", "kF_nuc", &
          & "n_n", "n_p", "kF_n", "kF_p", "rho_b", "E/A_b", "Esym_b", "Esym2_b", &
          & "mu_n", "mu_p", "mu_np", "P_b", "K_b", "u_n", "u_p", "h_b", "cs^2_b"
     !
     do iden = 1, nDen
        write(*,'(i4,30f12.4)')iden,aOut(iden,22:23),aOut(iden,4),aOut(iden,5:8),&
             & aOut(iden,47),aOut(iden,50),aOut(iden,57:58),aOut(iden,34:36),aOut(iden,62),&
             & aOut(iden,26:27),aOut(iden,65),aOut(iden,71)
     enddo
     !
     deallocate(aDen)
     !
  else
     !
     ! ======================================================
     ! FORTRAN CODE
     ! ======================================================
     !
     ! calculate the meta-EOS in AM
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"Calculate metaEOS in AM"
     if (lverb) write(*,*)
     !
     ! Set up the output file name: the folder storage and name
     ! are optional and you can define them here:
     ! path="../res/"
     ! name="test"
     !
     d_nuc = 0.5
     !
     call matterBarT0MM_write_AM(d_nuc)
     !call matterBarT0MM_write_AM(d_nuc,path,name)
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
end Program MATTERBART0MMMAIN


