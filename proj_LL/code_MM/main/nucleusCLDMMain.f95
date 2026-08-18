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

Program nucleusCLDMMain
  !
  use acc; use cst;
  use nucleusCLDMIo, only : &
       nucleusCLDM_write_nuc_py, &
       nucleusCLDM_write_nuc
  use nucleusType;
  use commType;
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
  real (kind=pr), dimension(nucleusCLDM_Param) :: fs_param
  real (kind=pr), dimension(nucleusCLDM_Param_std) :: fs_param_std
  real (kind=pr)                             :: asurf

  !
  real (kind=pr), dimension(:,:), allocatable :: aNuc
  real (kind=pr), dimension(:,:), allocatable :: aOut
  integer                                     :: nNuc, iNuc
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
  integer, dimension(3)             :: aFsFlag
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
     if (lverb) write(*,*)"Calculate finite nucleus with A, Z, ncl as input (python)"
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
     mm_type="MMPO"
!     mm_type="MMNR"
     !mm_type="MMRL"
    ! mm_eparam = (/ 1597, 1595, 2300, -2250, -443, &
     !     & 3201,  4600, -1200,  350,  -690, &
      !    & 10000, 0000, 0, 0, 0, 0, 0, 690, 000 /)
    !
    ! SLy5
     mm_paramR = (/ -15.85, 0.1586, 239.3, -88.30, -896.0, &
          & 30.00,  43.92, -152.1,  213.0,  -676.0, &
          & 0.80, 0.030, 0.0, 0.0, 0.0, 0.0, 0.0, 1.22, 0.01 /)
     !
    ! bizarre param
   ! mm_paramR = (/ -15.85, 0.1586, -9.3, 0.30, -896.0, &
    !      & 30.00,  0.92, 152.1,  213.0,  -676.0, &
     !     & 0.80, 0.030, 0.0, 0.0, 0.0, 0.0, 0.0, 1.22, 0.01 /)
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
!     pair_eparamR = (/ 5.014, 1.872, 2.161, 4.971e-01, 0.0, 0.0, 0.0, 0.0 /) ! fit1-AV4 + pol
!     pair_eparamR = (/ 5.049e-04, 2.880, 2.563e-02, 1.61, 0.0, 0.0, 0.0, 0.0 /) ! fit1-s-wave + pol
!     pair_eparamR = (/ 3.239e-03, 1.523, 1.713e-03, 2.364, 0.0, 0.0, 0.0, 0.0 /) ! fit1-AFDMC + pol
!     pair_eparamR = (/ 2.876e-04, 3.487, 2.039e-02, 1.77, 0.0, 0.0, 0.0, 0.0  /) ! fit1-dQMC  + pol
     ! Finite size fitted parameters
     !
     !  coef_fs%aPair_vector  = fs_std_param(8)!  0._pr! - 44.0
     !  coef_fs%aPair_scalar  = fs_std_param(9) !-12.0! 7.20  
     !  coef_fs%aPair_p       = fs_std_param(10) ! 2._pr !3._pr                  ! power on A, on E_pair
     !fs_param_std(:) = (/ sigsurf, sigI, bsurf, psurf, alphaCurv , betaCurv , sigCurv /)
     fs_param_std(:) = (/ 1.1, 2.3, 29.9,  3.0,  5.5 ,  0.7 ,  0.1 , 6.0, -12.0, 2.0 /)
     !
     ! SLy5
     !fs_param(:) = 1.0_pr ! with no fit
     fs_param(:) = (/ 0.94020 ,  1.05666 ,  1.13433,   1.0,  1.0 ,  1.0 ,  1.0 ,  1.0 /)
     !
     ! asurf : parameter optimized to K_A_HF 
     !
     ! SLy5
     !asurf = -20.10 
     asurf = 0.0 
     !asurf = -19.0 ! defaut     	           	 
     !input array: mass number, charge, nuclear density (A,Z,ncl)
     !     
     nNuc = 7
     !
     allocate(aNuc(nNuc,3))
     allocate(aOut(nNuc,19))
     !aNuc(:,1) = (/ 50, 48, 56, 78, 100, 132, 208 /)
     !aNuc(:,2) = (/ 17, 20, 28, 28,  50,  50,  82 /)
     aNuc(:,1) = (/ 100, 106, 114, 120, 180, 200, 208 /)
     aNuc(:,2) = (/ 50, 50, 50, 50,  82,  82,  82 /)
     aNuc(:,3) = (/ 0.15, 0.15, 0.15, 0.15, 0.15, 0.15, 0.15 /)
     !
     ! define finite size model
     !
     aFsFlag(1) = 4 ! FS model, FS 1,2,3 or 4
     aFsFlag(2) = 1 ! fit procedure, 1= fit to Etot, 2 = E/A, or 0 if no fit and use standard values
     aFsFlag(3) = 0 ! 0: solve Pcl = 0, 1: do not solve (take ncl from input value=aNuc(:,3))
     !
     call nucleusCLDM_write_nuc_py(mf_model, ffg_type, mm_type, mm_paramR, &
       & qyc_type, qyc_paramR, pair_model, pair_type, pair_bcs, pair_paramR, &
       & aFsFlag, fs_param, fs_param_std, asurf, nNuc, aNuc, aOut)
     !
     ! Show results on screen
     !
     if (lverb_nuc) write(*,*)"-------------- PYTHON VERSION -------------------"
     !if (lverb) write(*,*)" Binding energy "
     if (lverb_nuc) write(*,'(10a9)')"i","Acl","Zcl","ncl","E/A","KAnuc","E_GMR"
!     if (lverb_nuc) write(*,'(a4,30a12)')"inuc","A","Z","ncl_init","ncl","Ecl","Ecl/A","Ebulk","Ecoul","Esurf",&
 !         & "Ecurv","Ewig","Epair","ECoM","KA_cl","KA_bulk","KA_surf","KA_coul","E_GMR"
     !
     do iNuc = 1, nNuc
        if (lverb_nuc) write(*,'(3i6,20f12.4)') inuc, int(aOut(inuc,1)), int(aOut(inuc,2)), &
             & aOut(inuc,4), aOut(inuc,6), aOut(inuc,14), aOut(inuc,18)
        if (lverb_nuc) write(*,'(a11,6i3)')"-> ifail =",int(aOut(iNuc,19))
     enddo
     !      fs_std_param(:) = (/ 1.1, 2.3, 29.9,  3.0,  5.5 ,  0.7 ,  0.1  /)
     !if (lverb_nuc) write(*,*)" convergence?"
     ! if (lverb_nuc) write(*,*)" ifail = 0 = yes. ifail = 1 = no"
     ! look for


     if (lverb_nuc) write(*,*)" Std parameters to CLDM"
     if (lverb_nuc) write(*,*)" sigSurf, sigI, bsurf, psurf, alphaCurv , betaCurv , sigCurv "
     if (lverb_nuc) write(*,'(20f12.4)') fs_param_std(1), fs_param_std(2), &
             & fs_param_std(3),fs_param_std(4),fs_param_std(5), &
             & fs_param_std(6),fs_param_std(7)
     !
     deallocate(aNuc,aOut)

     if (lverb_nuc) write(*,*)
     if (lverb_nuc) write(*,*)"------END Nucleus Python version -------------------"
     if (lverb_nuc) write(*,*)
     !
  else
     !
     ! ======================================================
     ! FORTRAN CODE
     ! ======================================================
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"Calculate finite nucleus (fortran)"
     if (lverb) write(*,*)
     !
!     aFsFlag(1) = 2 ! FS model, FS 1,2,3 or 4
 !    aFsFlag(2) = 1 ! fit procedure, 1= fit to Etot, 2 = E/A, or 0 if no fit and use standard values
  !   aFsFlag(3) = 0 ! solve Pcl = 0, i_FS(3) = 0 = yes, solve it; i_FS(3) = 1 = do not solve
     !
     ! define Finite Size model and parameters
     !fs_force fitted (FS1-FS4, Etot and E2A): SLy4 
     !fs_force fitted (just FS2 Etot): SLy5, SIII, SGII, RATP, LNS5, BSK14, BSK16, SKO, SKI2, F0 
   !  fs_force = "SLy5"
     !
     ! standard param to cldm
     !  coef_fs%aPair_vector  = fs_std_param(8)!  0._pr! - 44.0
     !  coef_fs%aPair_scalar  = fs_std_param(9) !-12.0! 7.20  
     !  coef_fs%aPair_p       = fs_std_param(10) ! 2._pr !3._pr         ! power on A, on E_pair
     !fs_param_std(:) = (/ sigsurf, sigI, bsurf, psurf, alphaCurv , betaCurv , sigCurv /)
     fs_param_std(:) = (/ 1.1, 2.3, 29.9,  3.0,  5.5 ,  0.7 ,  0.1 , 6.0, -12.0, 2.0 /)
     !
     call nucleusCLDM_write_nuc(fs_param_std)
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
end Program nucleusCLDMMain



!  -------------------------------------------------------------
!  -------------------------------------------------------------
!
!    END OF THE MAIN CODE
!
!  -------------------------------------------------------------
!  -------------------------------------------------------------

