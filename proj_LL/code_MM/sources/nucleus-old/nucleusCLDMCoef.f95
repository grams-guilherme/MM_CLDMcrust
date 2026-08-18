!
! =============================================================
!
!                        MODULE nucleusCLDMCoef
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!  Calculate the meta equation of state
!
!
! --------------------Public subroutines-----------------------
!
!
! -------------------------------------------------------------
! Code by Guilherme Grams and Jerome Margueron
! IP2I Lyon, France
! Date: 29-04-2021
! Latest revision - 29-04-2021
! -------------------------------------------------------------
!
module nucleusCLDMCoef
  !
  use acc; use cst;
  use commType;
  use nucleusType
  !
  implicit none
  !
  public &
       nucleusCLDM_setup_coef
  !
  private
  !
contains
  !
  ! *************************************************************
  ! *************************************************************
  !                     PUBLIC SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  ! ======================================================
  ! ======================================================
  ! Set up coef_fs
  ! ======================================================
  ! ======================================================
  !
  !
  subroutine nucleusCLDM_setup_coef(i_aFsFlag, fs_param, fs_param_std, asurf,coef_fs)
    !
    IMPLICIT None
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    integer,        dimension(3),                     intent(in) :: i_aFsFlag
    real (kind=pr), dimension(nucleusCLDM_Param),     intent(in) :: fs_param
    real (kind=pr),                                   intent(in) :: asurf
    real (kind=pr), dimension(nucleusCLDM_Param_std), intent(in) :: fs_param_std
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    TYPE (nucleusCLDM_coef), intent(out) :: coef_fs
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb_nuc) write(*,*)" - enter nucleusCLDM_setup_coef"
    !  
    ! standard parameters of the liquid-drop model
    !
    ! surface     
    coef_fs%sigSurf   = fs_param_std(1) !
    coef_fs%sigI      = fs_param_std(2)
    coef_fs%bsurf     = fs_param_std(3)
    coef_fs%pSurf     = fs_param_std(4)
    !
    ! Curvature
    coef_fs%alphaCurv   = fs_param_std(5)                   ! parameter Curvature
    coef_fs%betaCurv    = fs_param_std(6)                 ! parameter betaCurvature
    coef_fs%sigCurv     = fs_param_std(7)                 ! sigma Curvature
    !
    ! pairing
    coef_fs%aPair_scalar  = fs_param_std(8) !-12.0! 7.20  
    coef_fs%aPair_vector  = fs_param_std(9) !  0._pr! - 44.0
    coef_fs%aPair_p       = fs_param_std(10) ! 2._pr !3._pr                  ! power on A, on E_pair

    ! wigner
    coef_fs%Vwig       = -2.05   
    coef_fs%Vwig2      = 0.697   
    coef_fs%lambdaWig  = 485.0             
    coef_fs%A0wig      = 28.      
    !
    ! Define the normalisation coefficient of the standard parameters
    !
    coef_fs%aSurf  = asurf    
    !
    coef_fs%Ccoul = fs_param(1)
    coef_fs%Csurf = fs_param(2)
    coef_fs%CsigI = fs_param(3)
    coef_fs%Ccurv = fs_param(4)
    coef_fs%Cbeta = fs_param(5)
    coef_fs%Cpair = fs_param(6)
    coef_fs%Cpairsym = fs_param(7)
    coef_fs%Cwig     = fs_param(8)
    !
    ! Define FS model
    !  
    if (i_aFsFlag(1).eq.1) then
       coef_fs%doModel0  = 1     ! 1 = yes, 0 = no : coulomb + surface. with nSat in r0cl 
       coef_fs%doModel1  = 0     ! 1 = yes, 0 = no : coulomb + surface. with ncl in r0cl
       coef_fs%doModel2  = 0     ! 1 = yes, 0 = no : proton density and radius in Ecoul  (neutron skin)
       coef_fs%doModel3  = 0     ! 1 = yes, 0 = no : add coul exchange                            
       coef_fs%doModel4  = 0     ! 1 = yes, 0 = no : add curvature                               
       coef_fs%doModel5  = 0     ! 1 = yes, 0 = no : add pairing                                  
       coef_fs%doModel6  = 0     ! 1 = yes, 0 = no : add Wigner                              
       coef_fs%nvar      = 3     ! number of parameters
    else if (i_aFsFlag(1).eq.2) then
       coef_fs%doModel0  = 0     ! 1 = yes, 0 = no : coulomb + surface. with nSat in r0cl 
       coef_fs%doModel1  = 1     ! 1 = yes, 0 = no : coulomb + surface. with ncl in r0cl
       coef_fs%doModel2  = 0     ! 1 = yes, 0 = no : proton density and radius in Ecoul  (neutron skin)
       coef_fs%doModel3  = 0     ! 1 = yes, 0 = no : add coul exchange                            
       coef_fs%doModel4  = 0     ! 1 = yes, 0 = no : add curvature                                
       coef_fs%doModel5  = 0     ! 1 = yes, 0 = no : add pairing                                  
       coef_fs%doModel6  = 0     ! 1 = yes, 0 = no : add  Wigner                                   
       coef_fs%nvar      = 3     !  number of parameters
    else if (i_aFsFlag(1).eq.3) then
       coef_fs%doModel0  = 0     ! 1 = yes, 0 = no : coulomb + surface. with nSat in r0cl 
       coef_fs%doModel1  = 1     ! 1 = yes, 0 = no : coulomb + surface. with ncl in r0cl
       coef_fs%doModel2  = 0     ! 1 = yes, 0 = no :proton density and radius in Ecoul  (neutron skin)
       coef_fs%doModel3  = 0     ! 1 = yes, 0 = no : add coul exchange  
       coef_fs%doModel4  = 1     ! 1 = yes, 0 = no : add curvature        
       coef_fs%doModel5  = 0     ! 1 = yes, 0 = no : add pairing  
       coef_fs%doModel6  = 0     ! 1 = yes, 0 = no : add  Wigner      
       coef_fs%nvar      = 5     !  number of parameters
    else if (i_aFsFlag(1).eq.4) then
       coef_fs%doModel0  = 0     ! 1 = yes, 0 = no : coulomb + surface. with nSat in r0cl 
       coef_fs%doModel1  = 1     ! 1 = yes, 0 = no : coulomb + surface. with ncl in r0cl
       coef_fs%doModel2  = 0     ! 1 = yes, 0 = no : proton density and radius in Ecoul  (neutron skin)
       coef_fs%doModel3  = 1     ! 1 = yes, 0 = no : add coul exchange  
       coef_fs%doModel4  = 1     ! 1 = yes, 0 = no : add curvature        
       coef_fs%doModel5  = 0     ! 1 = yes, 0 = no : add pairing  
       coef_fs%doModel6  = 0     ! 1 = yes, 0 = no : add  Wigner   
       coef_fs%nvar      = 5     !  number of parameters
    else if (i_aFsFlag(1).eq.5) then
       coef_fs%doModel0  = 0     ! 1 = yes, 0 = no : coulomb + surface. with nSat in r0cl
       coef_fs%doModel1  = 1     ! 1 = yes, 0 = no : coulomb + surface. with ncl in r0cl
       coef_fs%doModel2  = 0     ! 1 = yes, 0 = no : proton density and radius in Ecoul  (neutron skin)
       coef_fs%doModel3  = 1     ! 1 = yes, 0 = no : add coul exchange
       coef_fs%doModel4  = 1     ! 1 = yes, 0 = no : add curvature
       coef_fs%doModel5  = 1     ! 1 = yes, 0 = no : add pairing
       coef_fs%doModel6  = 0     ! 1 = yes, 0 = no : add  Wigner
       coef_fs%nvar      = 7     !  number of parameters
    else
       write(*,*)"Finite size model unknown",i_aFsFlag(1)
       write(*,*)"stop"
       stop
    endif
    !
    !
    if (coef_fs%nvar.gt.nucleusCLDM_Param) then
       write(*,*)'nucleusCLDM_setup_coef: increase nucleusCLDM_Param',coef_fs%nvar,nucleusCLDM_Param
       stop
    endif
     ! FS model, FS 1,2,3 or 4
    coef_fs%par_model = i_aFsFlag(1)
    ! fit procedure, 1= fit to Etot, 2 = E/A, or 0 if no fit and use standard values
    coef_fs%par_fit   = i_aFsFlag(2)
    ! solve Pcl = 0, i_FS(3) = 0 = yes, solve it; i_FS(3) = 1 = do not solve
    coef_fs%par_solve = i_aFsFlag(3)
    !
    if (lverb_nuc) write(*,*)'Finite size parameters'
    if (lverb_nuc) write(*,*)'c(:) = ',coef_fs%Ccoul, coef_fs%Csurf, coef_fs%CsigI, coef_fs%Ccurv, &
            & coef_fs%Cbeta, coef_fs%Cpair, coef_fs%Cpairsym,coef_fs%Cwig
    if (lverb_nuc) write(*,*)'asurf = ',asurf
    !
  end subroutine nucleusCLDM_setup_coef
  !
  !
end module nucleusCLDMCoef
