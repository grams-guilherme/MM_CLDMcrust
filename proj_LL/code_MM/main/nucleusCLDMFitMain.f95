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
! Code by Guilherme Grams and Jerome Margueron
! IP2I Lyon, France
! Date: 02-05-2021
! Latest revision - 12-02-2022
! ===================================================
!
Program nucleusCLDMFitMain
  !
  use acc; use cst; use commType;
  use nucleusCLDMIo
  use nucleusCLDMFitIo
  use nucleusType;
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
  character(len=common_length_1)             :: remove_oems
  !
  character(len=common_length_2)             :: ffg_type
  !
  character(len=common_length_4)             :: mm_type
  real (kind=pr), dimension(matterBarT0All_Param_MM)   :: mm_paramR
  !
  character(len=common_length_7)             :: qyc_type
  integer, dimension(matterBarT0All_Param_Qyc)         :: qyc_param
  real (kind=pr), dimension(matterBarT0All_Param_Qyc)  :: qyc_paramR
  !
  character(len=common_length_5)             :: pair_type
  character(len=common_length_3)             :: pair_bcs
  real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pair_paramR
  !
  real (kind=pr), dimension(:,:), allocatable          :: aNuc
  real (kind=pr), dimension(:,:), allocatable          :: aOut
  integer                                              :: nNuc, iNuc
  !
  real (kind=pr), dimension(nucleusCLDM_Param_std) :: fs_param_std
  integer                                              :: j, nGsNucData
  real (kind=pr), dimension(4,nucleus_ndata)	       :: aGsNucData
  real (kind=pr), dimension(4)                         :: AKANucData
  integer                                              :: reason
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
  integer,        dimension(3)                 :: aFsFlag
  real (kind=pr), dimension(nucleusCLDM_Param) :: fs_param, fs_paramOut
  real (kind=pr), dimension(nucleusCLDM_Param) :: stepOut
  real (kind=pr)                               :: aSurf
  real (kind=pr), dimension(1)                 :: aSurfOut
  real (kind=pr), dimension(3)                 :: chiOut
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
     if (lverb_fit) write(*,*)
     if (lverb_fit) write(*,*)"Fit CLDM parameters (python)"
     if (lverb_fit) write(*,*)
     !
     ! read mass table and create array
     ! in python version it takes from python code
     !
     open(20,file="inputs/nucleusAME2016.in")
     read(20,*)
     j = 1
     !
     do
       read(20,*,IOSTAT=reason)aGsNucData(1,j),aGsNucData(2,j),aGsNucData(3,j),aGsNucData(4,j)
       if (lverb_nuc) write(*,*)'j,A,Z,BE,dBE =',j,aGsNucData(1,j),aGsNucData(2,j),aGsNucData(3,j),aGsNucData(4,j)
       if (reason.lt.0) exit
       j = j + 1
     enddo
     !
     nGsNucData = j - 1
     if (lverb_nuc) write(*,*)'n = ',nGsNucData,' nuclei in aGsNucData array.'
     close(20)
     !
     ! Read inputs
     !
     ! define Finite Size model and parameters
     !fs_force : SLy5, SIII, SGII, RATP, LNS5, BSK14, BSK16, SKO, SKI2, F0 
     fs_force = "SLy5"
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
     mm_type="MMPO"
     !mm_type="MMNR"
     !mm_type="MMRL"
     !mm_eparam = (/ 1597, 1595, 2300, -2250, -443, &
     !     & 3201,  4600, -1200,  350,  -690, &
     !     & 10000, 0000, 0, 0, 0, 0, 0, 690, 000 /)
     ! MMNR 1598 1604 2300 -3640 1592 3203  4830 -1120  501  -3087  7000 -1800 0 0 0 0 0 690  000 
     ! SLy5
     mm_paramR = (/ -15.98, 0.1604, 230.0, -364.30, 1592.0, &
          & 32.03,  48.30, -112.0,  501.0,  -3087.0, &
          & 0.70, -0.180, 0.0, 0.0, 0.0, 0.0, 0.0, 6.9, 0.0 /)    
!     mm_paramR = (/ -15.85, 0.1586, 239.3, -88.30, -896.0, &
!          & 30.00,  43.92, -152.1,  213.0,  -676.0, &
!          & 0.80, 0.030, 0.0, 0.0, 0.0, 0.0, 0.0, 1.22, 0.01 /)    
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
     ! define finite size model
     !
     aFsFlag(1) = 2 ! FS model, FS 1,2,3 or 4
     aFsFlag(2) = 1 ! fit procedure, 1= fit to Etot, 2 = E/A, or 0 if no fit and use standard values
     aFsFlag(3) = 0 ! solve Pcl = 0, 0: yes, solve it; 1: do not solve
     !
     !fs_param_std(:) = (/ sigsurf, sigI, bsurf, psurf, alphaCurv , betaCurv , sigCurv, PairScalr, pairVector, pair_power /)
     fs_param_std(:) = (/ 1.1, 2.3, 29.9,  3.0,  5.5 ,  0.7 ,  0.1 , -12.0, 44.0, 2.0 /)
       ! initial guess for the fincit size coefficients
     !
     ! remove ODD-EVEN STAGGERING ?
     !
     remove_oems = 'y'
     !
     fs_param(:) = 1.0_pr
!     fs_param(:) = (/ 0.94020 ,  1.05666 ,  1.13433,   1.0,  1.0 ,  1.0 ,  1.0 ,  1.0 /)
     !asurf = 0.0_pr
     asurf = 0.0_pr
     !
     ! FIT 'C' PARMAETERS TO CLDM COUL, SURF AND COUL TERMS 
     !
     call nucleusCLDMFit_setup_coef_FS_py(mf_model, ffg_type, mm_type, mm_paramR, &
       & qyc_type, qyc_paramR, pair_model, pair_type, pair_bcs, pair_paramR, &
       & remove_oems, aFsFlag, fs_param, fs_param_std, aSurf, nGsNucData, aGsNucData, &
       fs_paramOut, chiOut, stepOut)
     !
     ! Show results on screen
!     fs_param(:) = fs_paramOut(:)
     if (lverb_fit) write(*,*)'fs_param:',fs_paramOut(:)
     if (lverb_fit) write(*,*)'step:',stepOut(:)
     if (lverb_fit) write(*,*)'chi:',chiOut(:)
     !
     ! OPTIMIZE ASURF PARAMETER IN K_A COMPUTE BY HF CALCULATIONS
     !
     ! define nucleus
     aKANucData(1) = 100.0 ! A
     aKANucData(2) = 50.0  ! Z
     aKANucData(3) = 0.16         ! ncl 
     !
     ! define KA_Sn100 of reference. Now is used HF calculations
     !
     !fs_force : SLy5, SGII, RATP, LNS5, BSK14, BSK16, SKO, SKI2, F0 
     select case (trim(adjustl(fs_force)))
        !
        ! aKANucData(4) = KA_Sn100_CHFB
     case ("SLy5")
        aKANucData(4) = 142.8  
     case ("SGII")
        aKANucData(4)  = 133.2 
     case ("RATP")
        aKANucData(4)  = 147.9
     case ("BSK14")
        aKANucData(4)  = 153.6
     case ("BSK16")
        aKANucData(4)  = 154.4  
     case ("SKO")
        aKANucData(4)  = 139.3 
     case ("SKI2")
        aKANucData(4)  = 151.2 							
     case ("F0")
        aKANucData(4)  = 142.3 								
     case ("LNS5")
        aKANucData(4)  = 150.7 										
     case default
        write(*,*)'Force not well defined. stop.'
        write(*,*)'Defined forces: SLy5, SGII, RATP, LNS5, BSK14, BSK16, SKO, SKI2, F0'
        stop
     end select    
     !
     if (lverb_fit) write(*,*)' nucleus of reference to asurf fit'
     if (lverb_fit) write(*,*)'A       = AKANucData(1) =',aKANucData(1)
     if (lverb_fit) write(*,*)'Z       = AKANucData(2) =',aKANucData(2)
     if (lverb_fit) write(*,*)'nclInit = AKANucData(3) =',aKANucData(3)
     if (lverb_fit) write(*,*)'KA_ref  = AKANucData(4) =',aKANucData(4)
     !
     ! call routine to fit asurf 
     !
!     call nucleusCLDMFit_setup_coef_aSurf_py(mf_model, ffg_type, mm_type, mm_paramR, &
 !      & qyc_type, qyc_paramR, pair_model, pair_type, pair_bcs, pair_paramR, &
  !     & aFsFlag, fs_param, fs_param_std, aSurf, aKANucData, aSurfOut) 
     !
     ! Show results on screen
     write(*,*)'fs_force:',fs_force
     write(*,*)'fs_param:',fs_param(:)
    ! write(*,*)'aSurf =',aSurfOut(1)
   !  if (lverb_nuc) write(*,*)'aSurf =',aSurfOut(1)
     !
     if (lverb_fit) write(*,*)
     if (lverb_fit) write(*,*)" *** End Fit CLDM parameters (python) *** "
     if (lverb_fit) write(*,*)
     !
  else
     !
     ! ======================================================
     ! FORTRAN CODE
     ! ======================================================
     !
     if (lverb_fit) write(*,*)
     if (lverb_fit) write(*,*)"Fit CLDM parameters (fortran)"
     if (lverb_fit) write(*,*)
     !
!     aFsFlag(1) = 2 ! FS model, FS 1,2,3 or 4
!     aFsFlag(2) = 1 ! fit procedure, 1= fit to Etot, 2 = E/A, or 0 if no fit and use standard values
!     aFsFlag(3) = 0 ! solve Pcl = 0, i_FS(3) = 0 = yes, solve it; i_FS(3) = 1 = do not solve
     !
     ! remove ODD-EVEN STAGGERING ?
     remove_oems = 'n'
     !fs_param_std(:) = (/ sigsurf, sigI, bsurf, psurf, alphaCurv, betaCurv, sigCurv, + pairing /)
     fs_param_std(:)  =  (/ 1.1,  2.3,  29.9,   3.0,   5.5 ,   0.7 ,   0.1 ,  6.0, -12.0, 2.0 /)
     !fs_param_std(:) = (/ 1.1, 2.3, 29.9,  3.0,  3.0 ,  0.7 ,  0.1 , 6.0, -12.0, 2.0 /)
     ! define Finite Size model and parameters
     !fs_force : SLy5, SIII, SGII, RATP, LNS5, BSK14, BSK16, SKO, SKI2, F0 
 !    fs_force = "SLy5"
     !
     call nucleusCLDMFit_setup_coef_FS(remove_oems, fs_param_std)
     !call nucleusCLDMFit_setup_coefFS(aFsFlag, fs_force, i_path, i_name)
     !
     ! COMMENT IN FORTRAN WHEN WE DON'T WANT a_Surf of eCLDM
     !call nucleusCLDMFit_setup_coef_aSurf(fs_param_std) 
     !
     ! write fs_param into file
     !
     ! call nucleusCLDMFit_write_FSfile(fs_force,fs_param)
     !
     if (lverb_fit) write(*,*)
     if (lverb_fit) write(*,*)"End Fit CLDM parameters (fortran)"
     if (lverb_fit) write(*,*)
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
end Program nucleusCLDMFitMain



!  -------------------------------------------------------------
!  -------------------------------------------------------------
!
!    END OF THE MAIN CODE
!
!  -------------------------------------------------------------
!  -------------------------------------------------------------

