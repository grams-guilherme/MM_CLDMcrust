! ===================================================
!
!                       MAIN PROGRAM
!
! ===================================================

! --------------------------NOTES------------------------------
!
!  Compute the lepton contribution to the equation of state.
!
! ----------------------Public types---------------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 27-03-2021
! Latest revision - 10-04-2021
! ===================================================

Program matterLepT0Main
  !
  use acc; use cst; use commType;
  use matterLepT0Io, only : &
       matterLepT0_write_AM_py, &
       matterLepT0_write_AM
  use matterLepT0Type;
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
  character(len=common_length_1)  :: fmuon
  character(len=common_length_1)  :: fneutrino
  real (kind=pr), dimension(:,:), allocatable :: aDen
  real (kind=pr), dimension(:,:), allocatable :: aOut
  real (kind=pr)                              :: stepDen
  integer                                     :: nDen, iden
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
  real (kind=pr)      :: n_e, n_muon
  real (kind=pr)      :: n_nu_e, n_nu_muon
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
     if (lverb) write(*,*)"Calculate Lep EOS with densities as input"
     if (lverb) write(*,*)
     !
     ! Density array
     !
     nDen = 10 !20
!     nDen = 4
     stepDen = 0.1 ! CST_nsat / 5._pr
!     stepDen = 0.1
     !
     allocate(aDen(nDen,4))
     allocate(aOut(nDen,36))
     do iden = 1, nDen
        n_e       = iden*stepDen
        n_muon    = 0.1*aDen(iden,1)
        n_nu_e    = 0._pr
        n_nu_muon = 0._pr
        aDen(iden,1) = n_e
        aDen(iden,2) = n_muon
        aDen(iden,3) = n_nu_e
        aDen(iden,4) = n_nu_muon
     enddo
     !
     ! Call (and test) the routine dedicated to python
     !
     fmuon = "y"
     fneutrino = "n"
     !
     call matterLepT0_write_AM_py( fmuon, fneutrino, nDen, aDen, aOut )
     !
     ! Show results on screen
     !
     if (lverb) write(*,'(a4,30a12)')"iden", "n_b", "d_b", "kF_nuc", &
          & "n_n", "n_p", "kF_n", "kF_p", "rho_b", "E/A_b", "Esym_b", "Esym2_b", &
          & "mu_n", "mu_p", "mu_np", "P_b", "K_b", "u_n", "u_p", "cs^2_b", "h_b"
     do iden = 1, nDen
        write(*,'(i4,30f12.4)')iden,aOut(iden,1:8),aOut(iden,10:29)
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
     ! calculate the FFG-EOS in AM
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"Calculate Lep EOS"
     if (lverb) write(*,*)
     !
     ! Set up the output file name: the folder storage and name
     ! are optional and you can define them here:
     ! path="../res/"
     ! name="test"
     fmuon = "y"
     fneutrino = "n"
     !o
     call matterLepT0_write_AM(fmuon, fneutrino)
     !call matterLepT0_write_AM(path,name)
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
end Program MATTERLEPT0MAIN




!  -------------------------------------------------------------
!  -------------------------------------------------------------
!
!    END OF THE MAIN CODE
!
!  -------------------------------------------------------------
!  -------------------------------------------------------------

