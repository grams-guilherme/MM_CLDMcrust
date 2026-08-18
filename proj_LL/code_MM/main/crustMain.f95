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
! Date: 22-01-2018
! Latest revision - 28-03-2021
! ===================================================

Program crustMain
  !
  use acc; use cst;
  use crustIo, only : &
       crust_write_nsEos_ipy, &
       crust_write_nsEos_py, &
       crust_write_nsEos
  use matterBarT0AllCoef;
  use matterBarT0AllType;
  use matterBetaT0Type;
  use nucleusCLDMCoef;
  use nucleusType
  use crustType;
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
  character(len=common_length_3)             :: mfModel
  character(len=common_length_3)             :: pairModel
  character(len=common_length_2)             :: ffgType
  character(len=common_length_4)             :: mmType
  integer, dimension(matterBarT0All_Param_MM)          :: mmParam
  real (kind=pr), dimension(matterBarT0All_Param_MM)   :: mmParamR
  !
  character(len=common_length_5)             :: qycType
  integer, dimension(matterBarT0All_Param_Qyc)         :: qycParam
  real (kind=pr), dimension(matterBarT0All_Param_Qyc)  :: qycParamR
  !
  character(len=common_length_5)             :: pairType
  character(len=common_length_3)             :: pairBcs
  real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pairParamR
  !
  character(len=common_length_1)             :: fmuon
  character(len=common_length_1)             :: fneutrino
  character(len=common_length_1)             :: fbnuc
  character(len=common_length_1)             :: fblep
  !
  integer                 :: NPOINT, iDen, nDen, ndata
  real (kind=pr)          :: nBar
  real (kind=pr)          :: den_min, den_max, den_log_max
  real (kind=pr)          :: den_step_lin, den_step_core, den_step_log
  real (kind=pr),dimension(:),allocatable  :: nBVec
  !
  integer, parameter                             :: nVar   = 4
  integer, parameter                             :: nFlags = 2
  real (kind=pr), dimension(nVar)                :: aInit
  integer, dimension(nFlags)                     :: flags_ns
  real (kind=pr), dimension(nucleusCLDM_Param)   :: aCoefFS
    real (kind=pr), dimension(nucleusCLDM_Param_std):: fs_std_param

  real (kind=pr), dimension(3)      		 :: ns_massRef
  character (len=1), dimension(4)		    :: ns_outFileFormat
!  integer                                           :: nNuc, iNuc
!  real (kind=pr), dimension(:,:), allocatable       :: aNuc
  real (kind=pr), dimension(:,:), allocatable    :: aOut
  real (kind=pr), dimension(9)                   :: aPT
  !
  ! for ipython only:
  ! +++++++++++++++++++
  !
  integer                                    :: imfmodel, iffgtype, immtype, iqyctype
  integer                                    :: ipairmodel, ipairtype, ipairbcs
  integer                                    :: ifmuon, ifneutrino, ifbnuc, ifblep
  integer, dimension(4)		             :: ns_ioutFileFormat
  !
  !
  ! for fortran only:
  ! +++++++++++++++++++
  !
  character (len=common_length_max) :: ns_force
  character(len=50)                 :: path
  character(len=20)                 :: name
  !
  ! for all:
  ! +++++++++++++++++++
  !
  integer                 :: i_ns
  integer                 :: ns_beta
  integer, dimension(3)   :: ns_param  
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
    if (lipy) then
     !
     ! ======================================================
     ! TEST PYTHON CODE
     ! ======================================================
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"Calculate EoS neutron star in ipython mode"
     if (lverb) write(*,*)
     !
     ! =======================================
     ! Read inputs for uniform matter
     ! =======================================
     !
     ! mf_model = "FFG"
     !imfModel = 1
     !mf_model = "MM"
     imfModel = 2
!     mf_model = "QYC"
     !imfModel = 3
!     mf_model = "SKY"
     !imfModel = 4
     ! mf_model = "HEB"
     !imfModel = 5
     !
     !ffg_type="NR"
     iffgType=0
     !ffg_type="RL"
     !iffgType=1
     !ffg_type="UR"
     !iffgType=2
     !
     !mm_type="MMPO"
     !immType=0
     !mm_type="MMNR"
     immType=1
     !mm_type="MMRL"
     !immType=2
     !
     ! empirical parameters for meta model coefficients:
    ! SLy4
     !mm_eparam = (/ 1597, 1595, 2300, -2250, -443, & 
     !      & 3201,  4600, -1200,  350,  -690, &
     !      & 10000, 0000, 0, 0, 0, 0, 0, 690, 000 /)
     ! SLy5          
     !mm_eparam = (/ 1598, 1604, 2300, -1040,-749, & 
     !     & 3203,  4828, -1124, 194,  -326, &
     !     & 7000, -1800, 0, 0, 0, 0, 0,   126, -1 /)
     ! H2
     !mm_eparam = (/ 1577, 1761, 2361, -2200, -200, &
     !     & 3205,  4388, -1435,  700,  -500, &
     !     & 6100, 4100, 0, 0, 0, 0, 0, 959, 934 /)
     !mm_eparamR(:) = float( mm_eparam(:) )
     mmParamR = (/ -15.97, 0.1595, 230.0, -225.00, -443.0, &
          & 32.01,  46.00, -120.0,  350.0,  -690.0, &
          & 1.0000, 0.000, 0.0, 0.0, 0.0, 0.0, 0.0, 6.90, 0.00 /)
     ! 
     !qyc_type="QYCSM"
     !iqycType=1
     !qyc_type="QYCNM"
     !iqycType=2
     !qyc_type="QYCIS"
     iqycType=3
     !qyc_type="QYCNCIS"
     !iqycType=4
     !qyc_type="QYCCIS"
     !iqycType=5
     !
      !pair_model="no"
     ipairModel=0
     !pair_model="fit"
     !ipairModel=1
     !
     !pair_type="pair1"
     ipairType=1
     !pair_type="pair2"
     !ipairType=2
     !
     !pair_bcs="BCS"
     ipairBcs=1
     !pair_bcs="POL"
     !ipairBcs=2
     !
     pairParamR = (/ 1.573e-03, 3.105, 8.551e-02, 1.386, 0.0, 0.0, 0.0, 0.0 /) ! fit1-BCS
!    pair_paramR = (/ 5.014, 1.872, 2.161, 4.971e-01, 0.0, 0.0, 0.0, 0.0 /) ! fit1-AV4 + pol
!    pair_paramR = (/ 5.049e-04, 2.880, 2.563e-02, 1.61, 0.0, 0.0, 0.0, 0.0 /) ! fit1-s-wave + pol
!    pair_paramR = (/ 3.239e-03, 1.523, 1.713e-03, 2.364, 0.0, 0.0, 0.0, 0.0 /) ! fit1-AFDMC + pol
!    pair_paramR = (/ 2.876e-04, 3.487, 2.039e-02, 1.77, 0.0, 0.0, 0.0, 0.0  /) ! fit1-dQMC  + pol
     !
     ! ---------------------------------------
     !  include or not muons and neutrinos ! 
     !  ATTENTION!! neutrinos alwyas no!!!!
     ! ---------------------------------------
     !
     !fmuon="n"
     !ifmuon=0
     !fmuon="y"
     ifmuon=1
     !fneutrino="n"
     ifneutrino=0
     !fneutrino="y"
     !ifneutrino=1
     !fbnuc="n"
     !ifbnuc=0
     !fbnuc="y"
     ifbnuc=1
     !fblep="n"
     !ifblep=0
     !fblep="y"
     ifblep=1
     !
     ! =======================================
     ! Read inputs for crust matter
     ! =======================================
     !
     ! ---------------------------------------
     ! define Finite Size model and parameters
     ! for crust model within CLDM
     ! ---------------------------------------
     !
     ns_param(1) = 4 ! FS model: FS 1,2,3 or 4
     ns_param(2) = 1 ! fit procedure: =0: no fit (use std param), =1: fit to Etot, =2: E/A
     ns_param(3) = 0 ! =0: solve Pcl, =1: fix n_cl=n_sat
     !
     ! ---------------------------------------
     ! flags crust calculation
     ! for now do not change!
     ! ---------------------------------------
     !
     flags_ns(1) =  0 ! =0: beta-eq, =1: fixed Z, =2: fixed Ye
     flags_ns(2) =  1 ! =0: just uniform matter, =1: compute crust
     !
     ! ---------------------------------------
     ! Finite size fitted coeficients for CLDM
     ! ---------------------------------------
     !
     ! SLy4 FS=2 Fit =E2A
     !aCoefFS = (/ 0.9335, 1.0694, 1.1044,  1.0, 1.0, 1.0,  1.0, 1.0 /) 
     ! H2 FS=4 Fit = ETOT 
     !aCoefFS = (/ 0.927 , 1.037,  1.123,  1.053, 1.141, 1.0,  1.0, 1.0 /) 
     ! SLy5 FS=4 Fit = ETOT 
     aCoefFS = (/ 0.967, 1.039, 1.257, 1.116,  0.980, 1.0,  1.0, 1.0 /)
     ! define others as dictionary
     !
     ! ---------------------------------------
     ! read reference mass for a given force
     ! ---------------------------------------
     !
     ! SLy5
     ns_massRef(1) = 8.67 ! BE in MeV
     ns_massRef(2) = 68.0 ! A
     ns_massRef(3) = 30.0 ! Z
     ! H2
     !ns_massRef(1) = 8.37 ! BE in MeV
     !ns_massRef(2) = 70.0 ! A
     !ns_massRef(3) = 30.0 ! Z
     ! if not present take Iron56
     !ns_massRef(1) = 8.8  ! BE in MeV
     !ns_massRef(2) = 56.0 ! A
     !ns_massRef(3) = 26.0 ! Z
     !
     ! ---------------------------------------
     !      set-up initial guess
     ! ---------------------------------------
     !
     aInit(1)  =  60.0   ! Acl
     aInit(2)  =  0.167  ! ncl 
     aInit(3)  =  0.4    ! Ye
     aInit(4)  =  0.0    ! ng (start on outer crust) 
     !
     ! ---------------------------------------
     !   decide eos output format (write in file)
     ! ---------------------------------------
     !
     !ns_outFileFormat(1) = "y"  ! LORENE
     !ns_outFileFormat(2) = "n"  ! OMNI
     !ns_outFileFormat(3) = "y"  ! COMPOSE
     !ns_outFileFormat(4) = "y"  ! TOV: format for tov solver used in this toolkit
     !
     ns_ioutFileFormat(1) = 1  ! LORENE
     ns_ioutFileFormat(2) = 0  ! OMNI
     ns_ioutFileFormat(3) = 1  ! COMPOSE
     ns_ioutFileFormat(4) = 1  ! TOV: format for tov solver used in this toolkit
     !
     ! =======================================
     !             Density array
     ! =======================================
     !
     den_min     = 1.d-7    ! min density for the empirical eos in fm-3
     den_max     = 1.2      ! max density for the empirical eos in fm-3
     den_log_max = 1.01d-3  ! end of the log scale in the crust
     !den_GS      = 1.0d-2   !1.0d-5 ! ! start of the fixed Z solution (shells)     
     !
     NPOINT = 300           ! number of points in log scale
     den_step_log = (log10(den_log_max) - log10(den_min))/(NPOINT-1)
     den_step_lin  = 0.0001 
     den_step_core = 0.01
     !
     iDen = NPOINT + 1
     !
     nBar = den_log_max
     !
     do
        if (nBar.gt.den_max) exit
        !
        if (nBar.lt.0.1) then
           nBar = nBar + den_step_lin
        else	
           nBar = nBar + den_step_core
        endif
        !
        iDen = iDen + 1
     enddo
     !
     ! store number of data points
     !
     nDen = iDen - 1
     !ndata = nDen
     !
     if (nDen.gt.crust_nunif) then
        write(*,*)"Increase global parameter crust_nunif",crust_nunif,nDen
        stop
     endif
     !
     allocate(nBVec(nDen))
     !
     do iDen = 1, NPOINT 
        nBVec(iDen) = 10**( log10(den_min) + (iDen - 1)*den_step_log)	
     enddo
     !
     do iDen = NPOINT + 1, nDen
        !
        if (nBVec(iDen-1).lt.0.1) then
           nBVec(iDen) = nBVec(iDen-1) + den_step_lin
        else
           nBVec(iDen) = nBVec(iDen-1) + den_step_core
        endif
        !
     enddo
     !
     !
     allocate(aOut(nDen,22))
     !
     ! =======================================
     ! Call (and test) the routine dedicated
     ! to python
     ! =======================================
     !
     call crust_write_nsEOS_ipy(ns_massRef, imfmodel, iffgType, immtype, &
          & mmParamR, iqyctype, qycParamR, ipairmodel, ipairtype, ipairbcs, &
          & pairParamR, ifmuon, ifneutrino, ifbnuc, ifblep, ns_param, &
          & aInit, flags_ns,fs_std_param, aCoefFS, ns_ioutFileFormat, nDen, nBVec, aOut, aPT)
     !
     ! =======================================
     !         Write results on terminal
     ! =======================================
     !
     if (lverb)write(*,*)'Write EoS (python routine)'   
     !
     do i_ns = 1, nDen
       !
       !  write EoS 
        if (lverb) write(*,'(a25,i5,5e15.5)')'i, nb, rho, p, vsc, h =',i_ns,&
             & aOut(i_ns,1),aOut(i_ns,2),aOut(i_ns,3),aOut(i_ns,4),aOut(i_ns,5)   
        if (lverb) write(*,*)  
        !  write crust properties  	
        if (lverb.and.i_ns.le.int(aPT(8))) write(*,'(a25,2i5,5e15.5)')&
             & 'Acl, Zcl, ncl, ng, Icl =',int(aOut(i_ns,6)),int(aOut(i_ns,10)),&
             & aOut(i_ns,7),aOut(i_ns,8),aOut(i_ns,9)   
       if (lverb.and.i_ns.le.int(aPT(8))) write(*,*)  
	   !
       !
     enddo
     !
     if (lverb) write(*,*)"# Outer-Inner Crust Transition :"
     if (lverb) write(*,'(a15,1e15.3,2a10,1e15.2,2a10,1e15.2,2a10,1e15.2,a6)')&
          & "# nB_inner =", aPT(1),"fm-3,"," rho =",aPT(4),"MeV/fm3," , &
          & " p =",aOut(int(aPT(7)),2),"MeV/fm3, " ," mu_cl_n =",aOut(int(aPT(7)),20),&
          & "MeV"
     if (lverb) write(*,*)
     if (lverb) write(*,*)"# Crust-Core Transition:	"
     if (lverb) write(*,'(a15,1e15.3,2a10,1e15.2,2a10,1e15.2,2a10,1e15.2,a6)')&
          & "# nB_cc =",aPT(2),"fm-3,"," rho =",aPT(5),"MeV/fm3,", &
          & " p =",aOut(int(aPT(8)),2),"MeV/fm3, "," mu_cl_n_ =",aOut(int(aPT(8)),20),"MeV"
     if (lverb) write(*,*)
     !
     if (lverb) write(*,'(a35,1e15.5,a10)')"# Neutron drip rho              = ",&
          & aPT(4),"g/cm3"
     if (lverb) write(*,'(a35,1e15.5,a10)')"# Core-crust transition rho     = ",&
          & aPT(5),"g/cm3"
     if (lverb) write(*,'(a35,1e15.5,a10)')"# Max value of baryon-density   = ",&
          & aPT(3),"fm-3"
     if (lverb) write(*,'(a35,1e15.5,a10)')"# Max value of rho              = ",&
          & aPT(6),"g/cm3"
     if (lverb) write(*,'(a35,i5)')        "# Number of data                = ",&
          & int(aPT(9))
     ! 
     deallocate(nBVec)
     deallocate(aOut)
     !
     !
     !
  end if
  !
  if (lpy) then
     !
     ! ======================================================
     ! TEST PYTHON CODE
     ! ======================================================
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"Calculate EoS neutron star in python mode"
     if (lverb) write(*,*)
     !
     ! =======================================
     ! Read inputs for uniform matter
     ! =======================================
     !
     mfModel = "MM_"
     !
     ffgType="NR"
     !
     mmType="MMNR"
     !
     ! empirical parameters for meta model coefficients:
    ! SLy4
     !mm_eparam = (/ 1597, 1595, 2300, -2250, -443, & 
     !      & 3201,  4600, -1200,  350,  -690, &
     !      & 10000, 0000, 0, 0, 0, 0, 0, 690, 000 /)
     ! SLy5          
     !mm_eparam = (/ 1598, 1604, 2300, -1040,-749, & 
     !     & 3203,  4828, -1124, 194,  -326, &
     !     & 7000, -1800, 0, 0, 0, 0, 0,   126, -1 /)
     ! H2
     !mm_eparam = (/ 1577, 1761, 2361, -2200, -200, &
     !     & 3205,  4388, -1435,  700,  -500, &
     !     & 6100, 4100, 0, 0, 0, 0, 0, 959, 934 /)
     !mm_eparamR(:) = float( mm_eparam(:) )
     mmParamR = (/ -15.97, 0.1595, 230.0, -225.00, -443.0, &
          & 32.01,  46.00, -120.0,  350.0,  -690.0, &
          & 1.0000, 0.000, 0.0, 0.0, 0.0, 0.0, 0.0, 6.90, 0.00 /)
     ! 
     qycType="QYCIS__"
     !
     pairModel="no_"
     !
     pairType="pair1"
     !
     pairBcs="BCS"
     !
     pairParamR = (/ 1.573e-03, 3.105, 8.551e-02, 1.386, 0.0, 0.0, 0.0, 0.0 /) ! fit1-BCS
!    pair_paramR = (/ 5.014, 1.872, 2.161, 4.971e-01, 0.0, 0.0, 0.0, 0.0 /) ! fit1-AV4 + pol
!    pair_paramR = (/ 5.049e-04, 2.880, 2.563e-02, 1.61, 0.0, 0.0, 0.0, 0.0 /) ! fit1-s-wave + pol
!    pair_paramR = (/ 3.239e-03, 1.523, 1.713e-03, 2.364, 0.0, 0.0, 0.0, 0.0 /) ! fit1-AFDMC + pol
!    pair_paramR = (/ 2.876e-04, 3.487, 2.039e-02, 1.77, 0.0, 0.0, 0.0, 0.0  /) ! fit1-dQMC  + pol
     !
     ! ---------------------------------------
     !  include or not muons and neutrinos ! 
     !  ATTENTION!! neutrinos alwyas no!!!!
     ! ---------------------------------------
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
     ! =======================================
     ! Read inputs for crust matter
     ! =======================================
     !
     ! ---------------------------------------
     ! define Finite Size model and parameters
     ! for crust model within CLDM
     ! ---------------------------------------
     !
     ns_param(1) = 4 ! FS model: FS 1,2,3 or 4
     ns_param(2) = 1 ! fit procedure: =0: no fit (use std param), =1: fit to Etot, =2: E/A
     ns_param(3) = 0 ! =0: solve Pcl, =1: fix n_cl=n_sat
     !
     ! ---------------------------------------
     ! flags crust calculation
     ! for now do not change!
     ! ---------------------------------------
     !
     flags_ns(1) =  0 ! =0: beta-eq, =1: fixed Z, =2: fixed Ye
     flags_ns(2) =  1 ! =0: just uniform matter, =1: compute crust
     !
     ! ---------------------------------------
     ! Finite size fitted coeficients for CLDM
     ! ---------------------------------------
     !
     ! SLy4 FS=2 Fit =E2A
     !aCoefFS = (/ 0.9335, 1.0694, 1.1044,  1.0, 1.0, 1.0,  1.0, 1.0 /) 
     ! H2 FS=4 Fit = ETOT 
     !aCoefFS = (/ 0.927 , 1.037,  1.123,  1.053, 1.141, 1.0,  1.0, 1.0 /) 
     ! SLy5 FS=4 Fit = ETOT 
     aCoefFS = (/ 0.967, 1.039, 1.257, 1.116,  0.980, 1.0,  1.0, 1.0 /)
     ! define others as dictionary
     !fs_std_param(:) = (/ sigsurf, sigI, bsurf, psurf, alphaCurv , betaCurv , sigCurv /)
     fs_std_param(:) = (/ 1.1, 2.3, 29.9,  3.0,  5.5 ,  0.7 ,  0.1 , 0.0, -12.0, 2.0 /)     !
     ! ---------------------------------------
     ! read reference mass for a given force
     ! ---------------------------------------
     !
     ! SLy5
     ns_massRef(1) = 8.67 ! BE in MeV
     ns_massRef(2) = 68.0 ! A
     ns_massRef(3) = 30.0 ! Z
     ! H2
     !ns_massRef(1) = 8.37 ! BE in MeV
     !ns_massRef(2) = 70.0 ! A
     !ns_massRef(3) = 30.0 ! Z
     ! if not present take Iron56
     !ns_massRef(1) = 8.8  ! BE in MeV
     !ns_massRef(2) = 56.0 ! A
     !ns_massRef(3) = 26.0 ! Z
     !
     ! ---------------------------------------
     !      set-up initial guess
     ! ---------------------------------------
     !
     aInit(1)  =  60.0   ! Acl
     aInit(2)  =  0.167  ! ncl 
     aInit(3)  =  0.4    ! Ye
     aInit(4)  =  0.0    ! ng (start on outer crust) 
     !
     ! ---------------------------------------
     !   decide eos output format (write in file)
     ! ---------------------------------------
     !
     !ns_outFileFormat(1) = "y"  ! LORENE
     !ns_outFileFormat(2) = "n"  ! OMNI
     !ns_outFileFormat(3) = "y"  ! COMPOSE
     !ns_outFileFormat(4) = "y"  ! TOV: format for tov solver used in this toolkit
     !
     ns_ioutFileFormat(1) = 1  ! LORENE
     ns_ioutFileFormat(2) = 0  ! OMNI
     ns_ioutFileFormat(3) = 1  ! COMPOSE
     ns_ioutFileFormat(4) = 1  ! TOV: format for tov solver used in this toolkit
     !
     ! =======================================
     !             Density array
     ! =======================================
     !
     den_min     = 1.d-7    ! min density for the empirical eos in fm-3
     den_max     = 1.2      ! max density for the empirical eos in fm-3
     den_log_max = 1.01d-3  ! end of the log scale in the crust
     !den_GS      = 1.0d-2   !1.0d-5 ! ! start of the fixed Z solution (shells)     
     !
     NPOINT = 300           ! number of points in log scale
     den_step_log = (log10(den_log_max) - log10(den_min))/(NPOINT-1)
     den_step_lin  = 0.0001 
     den_step_core = 0.01
     !
     iDen = NPOINT + 1
     !
     nBar = den_log_max
     !
     do
        if (nBar.gt.den_max) exit
        !
        if (nBar.lt.0.1) then
           nBar = nBar + den_step_lin
        else	
           nBar = nBar + den_step_core
        endif
        !
        iDen = iDen + 1
     enddo
     !
     ! store number of data points
     !
     nDen = iDen - 1
     !ndata = nDen
     !
     if (nDen.gt.crust_nunif) then
        write(*,*)"Increase global parameter crust_nunif",crust_nunif,nDen
        stop
     endif
     !
     allocate(nBVec(nDen))
     !
     do iDen = 1, NPOINT 
        nBVec(iDen) = 10**( log10(den_min) + (iDen - 1)*den_step_log)	
     enddo
     !
     do iDen = NPOINT + 1, nDen
        !
        if (nBVec(iDen-1).lt.0.1) then
           nBVec(iDen) = nBVec(iDen-1) + den_step_lin
        else
           nBVec(iDen) = nBVec(iDen-1) + den_step_core
        endif
        !
     enddo
     !
     !
     allocate(aOut(nDen,22))
     !
     ! =======================================
     ! Call (and test) the routine dedicated
     ! to python
     ! =======================================
     !
     !call crust_write_nsEOS_py(ns_massRef, mfModel, ffgType, mmType, &
     !     & mmParamR, qycType, qycParamR, pairModel, pairType, pairBcs, &
     !     & pairParamR, fmuon, fneutrino, fbnuc, fblep, ns_param, &
     !     & aInit, flags_ns, aCoefFS, ns_outFileFormat, nDen, nBVec, aOut, aPT)
     !
     ! =======================================
     !         Write results on terminal
     ! =======================================
     !
     if (lverb)write(*,*)'Write EoS (python routine)'   
     !
     do i_ns = 1, nDen
       !
       !  write EoS 
        if (lverb) write(*,'(a25,i5,5e15.5)')'i, nb, rho, p, vsc, h =',i_ns,&
             & aOut(i_ns,1),aOut(i_ns,2),aOut(i_ns,3),aOut(i_ns,4),aOut(i_ns,5)   
        if (lverb) write(*,*)  
        !  write crust properties  	
        if (lverb.and.i_ns.le.int(aPT(8))) write(*,'(a25,2i5,5e15.5)')&
             & 'Acl, Zcl, ncl, ng, Icl =',int(aOut(i_ns,6)),int(aOut(i_ns,10)),&
             & aOut(i_ns,7),aOut(i_ns,8),aOut(i_ns,9)   
       if (lverb.and.i_ns.le.int(aPT(8))) write(*,*)  
	   !
       !
     enddo
     !
     if (lverb) write(*,*)"# Outer-Inner Crust Transition :"
     if (lverb) write(*,'(a15,1e15.3,2a10,1e15.2,2a10,1e15.2,2a10,1e15.2,a6)')&
          & "# nB_inner =", aPT(1),"fm-3,"," rho =",aPT(4),"MeV/fm3," , &
          & " p =",aOut(int(aPT(7)),2),"MeV/fm3, " ," mu_cl_n =",aOut(int(aPT(7)),20),&
          & "MeV"
     if (lverb) write(*,*)
     if (lverb) write(*,*)"# Crust-Core Transition:	"
     if (lverb) write(*,'(a15,1e15.3,2a10,1e15.2,2a10,1e15.2,2a10,1e15.2,a6)')&
          & "# nB_cc =",aPT(2),"fm-3,"," rho =",aPT(5),"MeV/fm3,", &
          & " p =",aOut(int(aPT(8)),2),"MeV/fm3, "," mu_cl_n_ =",aOut(int(aPT(8)),20),"MeV"
     if (lverb) write(*,*)
     !
     if (lverb) write(*,'(a35,1e15.5,a10)')"# Neutron drip rho              = ",&
          & aPT(4),"g/cm3"
     if (lverb) write(*,'(a35,1e15.5,a10)')"# Core-crust transition rho     = ",&
          & aPT(5),"g/cm3"
     if (lverb) write(*,'(a35,1e15.5,a10)')"# Max value of baryon-density   = ",&
          & aPT(3),"fm-3"
     if (lverb) write(*,'(a35,1e15.5,a10)')"# Max value of rho              = ",&
          & aPT(6),"g/cm3"
     if (lverb) write(*,'(a35,i5)')        "# Number of data                = ",&
          & int(aPT(9))
     ! 
     deallocate(nBVec)
     deallocate(aOut)
     !
     !
     !
  else
     !
     ! ======================================================
     ! FORTRAN CODE
     ! ======================================================
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"compute the EOS from the crust to the core (fortran)"
     if (lverb) write(*,*)
     !
     !  define parameters for crust model within CLDM
     !
     !ns_param(1) = 2 ! FS model, FS 1,2,3 or 4
     !ns_param(2) = 1 ! fit procedure, 1= fit to Etot, 2 = E/A, or 0 if no fit and use standard values
     !ns_param(3) = 0 ! solve Pcl = 0, i_FS(3) = 0 = yes, solve it; i_FS(3) = 1 = do not solve
     !
     ! define Finite Size model and parameters
     !fs_force = "SLy4Sat"
     !ns_force = "SLy4"
     !
     !fs_std_param(:) = (/ sigsurf, sigI, bsurf, psurf, alphaCurv , betaCurv , sigCurv /)
      fs_std_param(:) = (/ 1.1, 2.3, 29.9,  3.0,  5.5 ,  0.7 ,  0.1 , 0.0, -12.0, 2.0 /)
	 !
	 !do iDen = 1, nDen
		!
		!nBar = nBVec(iDen)          
		!
		!call crust_setup_nsEos(ns_param, ns_force, nBVec, nDen)
		!call nsUnif_compute_eos(coef_meta, nsUnif_inp, nsUnif_param, nseosUM, nseosBeta, nseosGS)
		!
		call crust_write_nsEos(fs_std_param)
		!call crust_write_nsEos(ns_param, ns_force)
		!call crust_write_nsEos(ns_param, ns_force, nBVec, nDen)
		! 
		!
	 !enddo	
     !deallocate(nBVec)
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
  if (lverb) write(6,'(''End of Neutron Star main program '')') 
  if (lverb) write(6,'(''  Elapsed time = '',f10.2,'' seconds'')') ttot
  if (lverb) write(6,'(''      CPU time = '',f10.2,'' seconds'')') cputot
  if (lverb) write(6,*)
   !
  ! ======================================================
  ! END OF THE MAIN CODE
  ! ======================================================
  !
end Program crustMain



!  -------------------------------------------------------------
!  -------------------------------------------------------------
!
!    END OF THE MAIN CODE
!
!  -------------------------------------------------------------
!  -------------------------------------------------------------

