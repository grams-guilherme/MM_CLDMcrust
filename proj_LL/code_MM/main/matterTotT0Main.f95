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
! Date: 01-12-2021
! Latest revision - 01-12-2021
! ==============================================================

Program matterTotT0Main
  !
  use acc; use cst;
  use commType;
  use matterTotT0Io, only : &
       matterTotT0_write_AM_py, &
       matterTotT0_write_AM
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
  character(len=common_length_3)             :: mf_model
  character(len=common_length_3)             :: pair_model
  !
  character(len=common_length_2)             :: ffg_type
  !
  character(len=common_length_4)             :: mm_type
  !integer, dimension(matterBarT0All_Param_MM)          :: mm_param
  real (kind=pr), dimension(matterBarT0All_Param_MM)   :: mm_paramR
  !
  character(len=common_length_7)             :: qyc_type
  character(len=common_length_7)             :: chempot_version
  integer, dimension(matterBarT0All_Param_Qyc)         :: qyc_param
  real (kind=pr), dimension(matterBarT0All_Param_Qyc)  :: qyc_paramR
  !
  character(len=common_length_5)             :: pair_type
  character(len=common_length_3)             :: pair_bcs
  real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pair_paramR
  !
  character(len=common_length_1)             :: fmuon
  character(len=common_length_1)             :: fneutrino
  character(len=common_length_1)             :: fbnuc
  character(len=common_length_1)             :: fblep
  !
  real (kind=pr), dimension(:,:),   allocatable        :: aDen
  real (kind=pr), dimension(:,:), allocatable          :: aOut, aOutL
  real (kind=pr)                                       :: stepDen
  integer                                              :: nDen, iden
  !
  ! for ipython only:
  ! +++++++++++++++++++
  !
  integer                                    :: imfmodel, iffgtype, immtype, iqyctype
  integer                                    :: ipairmodel, ipairtype, ipairbcs
  integer                                    :: ifmuon, ifneutrino, ifbnuc, ifblep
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
     mf_model = "FFG"
     !mf_model = "MM_"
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
     !mm_paramR = (/ -15.97, 0.1595, 230.0, -225.00, -443.0, &
     !     & 32.01,  46.00, -120.0,  350.0,  -690.0, &
     !     & 1.0000, 0.000, 0.0, 0.0, 0.0, 0.0, 0.0, 6.90, 0.00 /)
     mm_paramR = (/ -15.85, 0.1586, 239.3, -88.30, -896.0, &
          & 30.00,  43.92, -152.1,  213.0,  -676.0, &
          & 0.80, 0.030, 0.0, 0.0, 0.0, 0.0, 0.0, 1.22, 0.01 /)
     !
     !qyc_type="QYCSM__"
     !qyc_type="QYCNM__"
      qyc_type="QYCIS__"
     !qyc_type="QYCNCIS"
     !qyc_type="QYCCIS_"
     !
     !
     chempot_version = "thermo_"
     !chempot_version = "noqtypo"
     !chempot_version = "noq____"
     !chempot_version = "fermi__"
     !
     !qyc_param = (/ 250, 3 /)
     !qyc_paramR(:) = float( qyc_param(:) )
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
!     pair_paramR = (/ 5.014, 1.872, 2.161, 4.971e-01, 0.0, 0.0, 0.0, 0.0 /) ! fit1-AV4 + pol
!     pair_paramR = (/ 5.049e-04, 2.880, 2.563e-02, 1.61, 0.0, 0.0, 0.0, 0.0 /) ! fit1-s-wave + pol
!     pair_paramR = (/ 3.239e-03, 1.523, 1.713e-03, 2.364, 0.0, 0.0, 0.0, 0.0 /) ! fit1-AFDMC + pol
!     pair_paramR = (/ 2.876e-04, 3.487, 2.039e-02, 1.77, 0.0, 0.0, 0.0, 0.0  /) ! fit1-dQMC  + pol
     !
     !fmuon="n"
     fmuon="y"
     fneutrino="n"
     !fneutrino="y"
     !fbnuc="n"
     fbnuc="y"
     !fblep="n"
     fblep="y"
     !
     ! Density array
     !
     nDen = 10 !20
     stepDen = 0.1 !CST_nsat / 5._pr
     !
     allocate(aDen(nDen,3))
     allocate(aOut(nDen,72))
     allocate(aOutL(nDen,36))
     do iden = 1, nDen
        ! den_b, Y_e, Y_lep
        aDen(iden,1) = iden*stepDen
        aDen(iden,2) = 0.1
        aDen(iden,3) = 0.0
     enddo
     !
     ! Call (and test) the routine dedicated to python
     !
     call matterTotT0_write_AM_py(mf_model, ffg_type, mm_type, mm_paramR, &
          & qyc_type, chempot_version,qyc_paramR, pair_model, pair_type, pair_bcs, pair_paramR, &
          & fmuon, fneutrino, fbnuc, fblep, nDen, aDen, aOut, aOutL)
     !
     ! Show results on screen
     !
     if (lverb) write(*,'(a4,22a12)')"iden", "n_b", "d_b", "kF_nuc", &
          & "n_n", "n_p", "kF_n", "kF_p", "rho_b", "E/A_b", "Esym_b", "Esym2_b", &
          & "mu_n", "mu_p", "mu_np", "P_b", "K_b", "u_n", "u_p", "h_b", "cs^2_b"
     !
     do iden = 1, nDen
      !  write(*,'(i4,30f12.4)')iden,aOut(iden,22:23),aOut(iden,4),aOut(iden,5:8),&
       !      & aOut(iden,47),aOut(iden,50),aOut(iden,57:58),aOut(iden,28:30),aOut(iden,62),&
        !     & aOut(iden,68),aOut(iden,26:27),aOut(iden,65),aOut(iden,71)

                write(*,*)
                write(*,*)'gap_n', aOut(iden,40)
                write(*,*)'gap_p', aOut(iden,41)
                write(*,*)'gap_lowd_n', aOut(iden,42)
                write(*,*)'gap_lowd_p', aOut(iden,43)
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
     call matterTotT0_write_AM()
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
end Program MATTERTOTT0MAIN





!  -------------------------------------------------------------
!  -------------------------------------------------------------
!
!    END OF THE MAIN CODE
!
!  -------------------------------------------------------------
!  -------------------------------------------------------------
