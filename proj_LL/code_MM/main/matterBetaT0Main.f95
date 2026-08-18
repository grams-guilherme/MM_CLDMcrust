! ==============================================================
!
!                       MAIN PROGRAM
!
! ==============================================================

! --------------------------NOTES-------------------------------
!
!
! ----------------------Public types----------------------------
!
!
! --------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 22-01-2018
! Latest revision - 07-04-2021
! ==============================================================

Program matterBetaT0Main
  !
  use acc; use cst;
  use commType;
  use matterBetaT0Io, only : &
       matterBetaT0_write_beta_py, &
       matterBetaT0_write_beta
  use matterBarT0AllType;
  use matterBetaT0Type;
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
  character(len=common_length_max)             :: mf_model
  character(len=common_length_max)             :: pair_model
  !
  character(len=common_length_max)             :: ffg_type
  !
  character(len=common_length_max)             :: mm_type
  integer, dimension(matterBarT0All_Param_MM)          :: mm_param
  real (kind=pr), dimension(matterBarT0All_Param_MM)   :: mm_paramR
  !
  character(len=common_length_max)             :: qyc_type
  integer, dimension(matterBarT0All_Param_Qyc)         :: qyc_param
  real (kind=pr), dimension(matterBarT0All_Param_Qyc)  :: qyc_paramR
  !
  character(len=common_length_max)             :: pair_type
  character(len=common_length_max)             :: pair_bcs
  real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pair_paramR
  !
  character(len=common_length_max)             :: beta_muon
  character(len=common_length_max)             :: beta_neutrino
  !
  real (kind=pr), dimension(:),   allocatable          :: aDen
  real (kind=pr), dimension(:,:), allocatable          :: aOut, aOutL
  real (kind=pr)                                       :: stepDen
  integer                                              :: nDen, iden
  !
  ! for fortran only:
  ! +++++++++++++++++++
  !
  character(len=50)              :: path
  character(len=20)              :: name
  !
  ! for all:
  ! +++++++++++++++++++
  !
  real (kind=pr)      :: x_muon
  !
  ! for CPU time
  ! +++++++++++++++++++
  !
  real (kind=pr)      :: t0, ttot, cpu0, cpu1, cputot
  !
  ! ============================================================
  ! BEGINING OF THE MAIN CODE
  ! ============================================================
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
     ! calculate the total EOS in AM taking as input density parameters
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"Calculate total EOS in AM with densities as input"
     if (lverb) write(*,*)
     !
     ! Read inputs
     !
!     mf_model = "FFG"
     mf_model = "MM_"
!     mf_model = "QYC"
!     mf_model = "SKY"
!     mf_model = "HEB"
     !
     !ffg_type="NR"
     !ffg_type="RL"
     !ffg_type="UR"
     !
     !mm_type="MMPO"
     mm_type="MMNR"
     !mm_type="MMRL"
     mm_param = (/ 1597, 1595, 2300, -2250, -443, &
          & 3201,  4600, -1200,  350,  -690, &
          & 10000, 0000, 0, 0, 0, 0, 0, 690, 000 /)
     mm_paramR(:) = float( mm_param(:) )
     !
     qyc_type="QYCIS__"
     !qyc_param = (/ 250, 3 /)
     !qyc_paramR(:) = float( qyc_param(:) )
     qyc_paramR(:) =  (/ 250.0, 0.3 /)
     !
     pair_model="no_"
     !pair_model="fit"
     pair_type="pair1"
     pair_bcs="BCS"
     !pair_bcs="POL"
     pair_paramR = (/ 1.573e-03, 3.105, 8.551e-02, 1.386, 0.0, 0.0, 0.0, 0.0 /) ! fit1-BCS
!     pair_paramR = (/ 5.014, 1.872, 2.161, 4.971e-01, 0.0, 0.0, 0.0, 0.0 /) ! fit1-AV4 + pol
!     pair_paramR = (/ 5.049e-04, 2.880, 2.563e-02, 1.61, 0.0, 0.0, 0.0, 0.0 /) ! fit1-s-wave + pol
!     pair_paramR = (/ 3.239e-03, 1.523, 1.713e-03, 2.364, 0.0, 0.0, 0.0, 0.0 /) ! fit1-AFDMC + pol
!     pair_paramR = (/ 2.876e-04, 3.487, 2.039e-02, 1.77, 0.0, 0.0, 0.0, 0.0  /) ! fit1-dQMC  + pol
     !
     !beta_muon="no_muon"
     beta_muon="with_muon"
     beta_neutrino="no_neutrino"
     !
     ! Density array
     !
     nDen = 20
     stepDen = CST_nsat / 5._pr
     !
     allocate(aDen(nDen))
     allocate(aOut(nDen,72))
     allocate(aOutL(nDen,36))
     do iden = 1, nDen
        aDen(iden) = iden*stepDen
     enddo
     !
     ! Call (and test) the routine dedicated to python
     !
     call matterBetaT0_write_beta_py(mf_model, ffg_type, mm_type, mm_paramR, &
          & qyc_type, qyc_paramR, pair_model, pair_type, pair_bcs, pair_paramR, &
          & beta_muon, beta_neutrino, nDen, aDen, aOut, aOutL)
     !
     ! Show results on screen
     !
     if (lverb) write(*,'(a4,22a12)')"iden", "n_b", "d_b", "kF_nuc", &
          & "n_n", "n_p", "kF_n", "kF_p", "rho_b", "E/A_b", "Esym_b", "Esym2_b", &
          & "mu_n", "mu_p", "mu_np", "P_b", "K_b", "u_n", "u_p", "h_b", "cs^2_b"
     !
     do iden = 1, nDen
        write(*,'(i4,30f12.4)')iden,aOut(iden,22:23),aOut(iden,4),aOut(iden,5:8),&
             & aOut(iden,47),aOut(iden,50),aOut(iden,57:58),aOut(iden,28:30),aOut(iden,62),&
             & aOut(iden,68),aOut(iden,26:27),aOut(iden,65),aOut(iden,71)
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
     if (lverb) write(*,*)"Calculate total EOS in beta-eq"
     if (lverb) write(*,*)
     !
     ! Set up the output file name: the folder storage and name
     ! are optional and you can define them here:
     ! path="../res/"
     ! name="test"
     !
     call matterBetaT0_write_beta()
     !call matterBetaT0_write_AM(x_muon,path,name)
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
end Program MATTERBETAT0MAIN





!  -------------------------------------------------------------
!  -------------------------------------------------------------
!
!    END OF THE MAIN CODE
!
!  -------------------------------------------------------------
!  -------------------------------------------------------------
