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

Program matterBarT0AllMain
  !
  use acc; use cst;
  use commType;
  use matterBarT0AllIo, only : &
       matterBarT0All_write_AM_py, &
       matterBarT0All_write_AM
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
  !
  character(len=common_length_3)             :: mf_model
  character(len=common_length_3)             :: pair_model
  !
  character(len=common_length_2)             :: ffg_type
  !
  character(len=common_length_4)             :: mm_type
  integer, dimension(matterBarT0All_Param_MM)          :: mm_eparam
  real (kind=pr), dimension(matterBarT0All_Param_MM)   :: mm_paramR
  !
  character(len=common_length_7)             :: qyc_type
  integer, dimension(matterBarT0All_Param_Qyc)         :: qyc_eparam
  real (kind=pr), dimension(matterBarT0All_Param_Qyc)  :: qyc_paramR
  !
  character(len=common_length_5)             :: pair_type
  character(len=common_length_3)             :: pair_bcs
  real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pair_paramR
  !
  real (kind=pr), dimension(:,:), allocatable          :: aDen
  real (kind=pr), dimension(:,:), allocatable          :: aOut
  real (kind=pr), dimension(:,:), allocatable          :: aOutP
  !
  real (kind=pr)                                       :: stepDen
  integer                                              :: nDen, iden
  !
  ! for python only:
  ! +++++++++++++++++++
  !
  integer                                      :: imfmodel, iffgtype, immtype, iqyctype
  integer                                      :: ipairmodel, ipairtype, ipairbcs  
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
     if (lverb) write(*,*)"Calculate all baryon models in AM with densities as input"
     if (lverb) write(*,*)
     !
     ! Read inputs
     !
     ! mf_model = "FFG"
     mf_model = "MM_"
!     mf_model = "QYC"
!     mf_model = "SKY"
     ! mf_model = "HEB"
     !
     ffg_type="NR"
     !ffg_type="RL"
     !ffg_type="UR"
     !
     !mm_type="MMPO"
     mm_type="MMNR"
     !mm_type="MMRL"
     !
     !mm_eparam = (/ 1597, 1595, 2300, -2250, -443, &
     !     & 3201,  4600, -1200,  350,  -690, &
     !     & 10000, 0000, 0, 0, 0, 0, 0, 690, 000 /)
     !mm_eparamR(:) = float( mm_eparam(:) )
     mm_paramR = (/ -15.97, 0.1595, 230.0, -225.00, -443.0, &
          & 32.01,  46.00, -120.0,  350.0,  -690.0, &
          & 1.0000, 0.000, 0.0, 0.0, 0.0, 0.0, 0.0, 6.90, 0.00 /)
     !
     !qyc_type="QYCSM__"
     !qyc_type="QYCNM__"
     qyc_type="QYCIS__"
     !qyc_type="QYCNCIS"
     !qyc_type="QYCCIS"
     !
     !qyc_eparam = (/ 250, 3 /)
     !qyc_paramR(:) = float( qyc_eparam(:) )
     qyc_paramR(:) =  (/ 250.0, 0.3 /)
     !
     !pair_model="no_"
     pair_model="fit"
     !
     pair_type="pair1"
     !pair_type="pair2"
     !
     pair_bcs="BCS"
     !pair_bcs="POL"
     !
     pair_paramR = (/ 1.573e-03, 3.105, 8.551e-02, 1.386, 0.0, 0.0, 0.0, 0.0 /) ! fit1-BCS
!     pair_eparamR = (/ 5.014, 1.872, 2.161, 4.971e-01, 0.0, 0.0, 0.0, 0.0 /) ! fit1-AV4 + pol
!     pair_eparamR = (/ 5.049e-04, 2.880, 2.563e-02, 1.61, 0.0, 0.0, 0.0, 0.0 /) ! fit1-s-wave + pol
!     pair_eparamR = (/ 3.239e-03, 1.523, 1.713e-03, 2.364, 0.0, 0.0, 0.0, 0.0 /) ! fit1-AFDMC + pol
!     pair_eparamR = (/ 2.876e-04, 3.487, 2.039e-02, 1.77, 0.0, 0.0, 0.0, 0.0  /) ! fit1-dQMC  + pol
     !
     ! Density array
     !
     d_nuc = 0.5
     nDen = 20
     stepDen = CST_nsat / 5._pr
     !
     allocate(aDen(nDen,2))
     allocate(aOut(nDen,70))
     allocate(aOutP(nDen,16))
     do iden = 1, nDen
        aDen(iden,1) = iden*stepDen
        aDen(iden,2) = d_nuc
     enddo
     !
     ! Call (and test) the routine dedicated to python
     !
     call matterBarT0All_write_AM_py(mf_model, ffg_type, mm_type, mm_paramR, &
       & qyc_type, qyc_paramR, pair_model, pair_type, pair_bcs, pair_paramR, &
       & nDen, aDen, aOut, aOutP)
     !
     ! Show results on screen
     !
     if (lverb) write(*,'(a4,22a12)')"iden", "n_b", "d_b", "kF_nuc", &
          & "n_n", "n_p", "kF_n", "kF_p", "rho_b", "E/A_b", "Esym_b", "Esym2_b", &
          & "mu_n", "mu_p", "mu_np", "P_b", "K_b", "u_n", "u_p", "h_b", "cs^2_b"
     !
     do iden = 1, nDen
        write(*,'(i4,30f12.4)')iden,aOut(iden,22:23),aOut(iden,4),aOut(iden,5:8),&
             & aOut(iden,44),aOut(iden,47),aOut(iden,53:54),aOut(iden,28:30),aOut(iden,59),&
             & aOut(iden,65),aOut(iden,26:27),aOut(iden,62),aOut(iden,68)
     enddo
     !
     !
     write(*,*) 'pairing properties'
     do iden = 1, nDen
        write(*,'(i4,30f12.4)')iden,aOutP(iden,1),aOutP(iden,2),&
             & aOutP(iden,3),aOutP(iden,5)
     enddo
     !
     deallocate(aDen)
     deallocate(aOut)
     deallocate(aOutP)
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
     if (lverb) write(*,*)"Calculate Baryonic EOS (total) in AM"
     if (lverb) write(*,*)
     !
     ! Set up the output file name: the folder storage and name
     ! are optional and you can define them here:
     ! path="../res/"
     ! name="test"
     !
     d_nuc = 0.9
     !
     call matterBarT0All_write_AM(d_nuc)
     !call matterBarT0All_write_AM(d_nuc,path,name)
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
end Program MATTERBART0ALLMAIN



!  -------------------------------------------------------------
!  -------------------------------------------------------------
!
!    END OF THE MAIN CODE
!
!  -------------------------------------------------------------
!  -------------------------------------------------------------

