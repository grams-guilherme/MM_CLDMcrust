! =============================================================
!
!                        MODULE  nucleusCLDfitCore
!
! =============================================================
!
!  read AME mass table
!  fit CLDM parameters to mass table
!  obtain optimized parameters
!
! -------------------------------------------------------------
! Code by Guilherme Grams and Jerome Margueron
! Date: 02-05-2021
! Latest revision - 02-05-2021
! -------------------------------------------------------------
!
MODULE nucleusCLDMFitCore
  !
  use acc; use cst; use commType;
  use nucleusCLDMCoef;
  use nucleusCLDMCore;
  use nucleusType;
  use commType;
  use matterBarT0AllType;
  !
  implicit none
  !
  ! GLOBAL VARIABLES
  !
  !TYPE (matterBarT0All_coef),     private :: GLOBAL_coef_meta
  !TYPE (nucleusCLDM_coef),        private :: GLOBAL_coef_fs
  !real (kind=pr),                 private :: GLOBAL_Zcl, GLOBAL_Acl
  !
  public &
       & nucleusCLDMFit_fit_GN, &
       & nucleusCLDMFit_setup_data
  !
  private &
       & nucleusCLDMFit_setup_Jac
  !
contains
  !
  !
  ! *************************************************************
  ! *************************************************************
  !                     PUBLIC SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  !
  subroutine nucleusCLDMFit_setup_data(AMEdata)
    !
    implicit none
    !
    ! -----------------------------------------------------------
    ! input variable
    ! -----------------------------------------------------------
    !
    TYPE (nucleus_data), intent(out)   :: AMEdata
    !
    ! -----------------------------------------------------------
    ! local variable
    ! -----------------------------------------------------------
    !
    integer :: reason
    integer :: i
    !
    ! ---------------------
    ! START ROUTINE
    ! ---------------------
    !
    if (lverb_fit) write(*,*)" - enter nucleusAME_setup_data"
    !
    ! open and read date file
    !
    open(20,file="inputs/nucleusAME2016.in")
    read(20,*)
    i = 1
    !
    do
       read(20,*,IOSTAT=reason)AMEdata%A(i),AMEdata%Z(i),AMEdata%BE(i),AMEdata%dBE(i)
       if (reason.lt.0) exit
       i = i + 1
    enddo
    !
    AMEdata%nMax = i - 1
    if (lverb_fit) write(*,*)'nMax',AMEdata%nMax
    close(20)
    !
    ! ---------------------
    ! END ROUTINE
    ! ---------------------
    !
    if (lverb_fit) write(*,*)" - Exit nucleusAME_setup_data"
    !
  endsubroutine nucleusCLDMFit_setup_data
  !
  !
  subroutine nucleusCLDMFit_remove_oems(idata, AMEdata, coef_fs, E_cl_exp)
    !
    implicit none
    !
    ! -----------------------------------------------------------
    ! input variable
    ! -----------------------------------------------------------
    !
    TYPE (nucleusCLDM_coef), intent(in)  :: coef_fs
    TYPE (nucleus_data),     intent(in)  :: AMEdata
    real (kind=pr),          intent(out) :: E_cl_exp
    integer,                 intent(in)  :: idata
    !
    ! -----------------------------------------------------------
    ! local variable
    ! -----------------------------------------------------------
    !
    real (kind=pr) :: Iexp, alpPair,E_oes
    !
    integer :: iN, iZ
    integer :: i
    !
    ! ---------------------
    ! START ROUTINE
    ! ---------------------
    !
    if (lverb_fit) write(*,*)" - enter remove odd even staggering"
    !
    i = idata
    !    do i = 1, AMEdata%nmax

    iN = AMEdata%A(i)- AMEdata%Z(i)
    iZ = AMEdata%Z(i)
    ! 
    Iexp = (real(AMEdata%A(i)) - real(AMEdata%Z(i)))/real(AMEdata%A(i))
    !
    alpPair = coef_fs%Cpair * coef_fs%aPair_scalar + coef_fs%Cpairsym * coef_fs%aPair_vector * Iexp**2
    !
    if(MOD(iN,2).ne.0.and.MOD(iZ,2).ne.0)then     ! both are odd
       !
       E_oes = alpPair * real(AMEdata%A(i))**(-1._pr/coef_fs%aPair_p)
       !
    elseif(MOD(iN,2).eq.0.and.MOD(iZ,2).eq.0)then ! both are even
       !
       E_oes = - alpPair * real(AMEdata%A(i))**(-1._pr/coef_fs%aPair_p)
       !
    else!  one odd and other even
       !
       E_oes =  0._pr
       !
    endif
    !
    E_cl_exp = E_cl_exp - E_oes
    !
    !   enddo
    !
    !
    ! ---------------------
    ! END ROUTINE
    ! ---------------------
    !
    if (lverb_fit) write(*,*)" - Exit nucleusCLDMFit_remove_oems"
    !
  endsubroutine nucleusCLDMFit_remove_oems
  !
  ! Use the Gauss-Newton (GN) algorithm to
  ! find the min of the cost function
  ! Think about possible improvement using the
  ! Levenberg-Marquardt (LM) algorithm.
  !
  subroutine nucleusCLDMFit_fit_GN(remove_oems, nvarFit, coef_meta, coef_fs, AMEdata, fs_param, chiOut, stepOut)
    !
    use matinv;
    !
    implicit none
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    character(len=common_length_1),  intent(in)  :: remove_oems
    TYPE (matterBarT0All_coef),      intent(in)  :: coef_meta
    TYPE (nucleusCLDM_coef),         intent(in)  :: coef_fs
    TYPE (nucleus_data),             intent(in)  :: AMEdata
    integer,                         intent(in)  :: nvarFit
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    real (kind=pr), dimension(nucleusCLDM_Param),  intent(out)  :: fs_param
    real (kind=pr), dimension(nucleusCLDM_Param),  intent(out)  :: stepOut
    real (kind=pr), dimension(3),                  intent(out)  :: chiOut
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    real (kind=pr), dimension(nvarFit)              :: fs_param2
    real (kind=pr), dimension(nucleusCLDM_Param_std) :: fs_param_std
    integer,        dimension(3)                    :: aFsFlag
    TYPE (nucleusCLDM_coef)                         :: coef_fs2
    real (kind=pr), dimension(AMEdata%nmax,nvarFit) :: costJ
    real (kind=pr), dimension(nvarFit,AMEdata%nmax) :: costJT
    real (kind=pr), dimension(nvarFit,nvarFit)      :: matJTJ, matInvJTJ
    real (kind=pr), dimension(AMEdata%nmax)         :: vecY
    real (kind=pr), dimension(nvarFit)              :: step
    TYPE (nucleus_output)                                :: nucleus
    real (kind=pr)                                       :: ncl_init, ncl, ncl0
    integer                                              :: i, iter
    !
    real (kind=pr) :: A_exp, Z_exp
    real (kind=pr) :: E_cl_exp, E_cl_err_exp
    real (kind=pr) :: sigE, sige2a
    real (kind=pr) :: diffE, diffe2a
    real (kind=pr) :: chiE, chie2a, chiN, chi, chi0
    real (kind=pr) :: accX, accY
    integer        :: ifail
    real (kind=pr) :: aSurf
    logical :: fFail
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb_fit) write(*,*)" - enter nucleusCLDMFit_fit_GN"
    !
    ! initialize stepout
    stepOut(:) = 1.0
    ! read asurf
    aSurf = coef_fs%asurf
    !
    ! initialize ifail
    ifail = 0
    !
    if (AMEdata%nmax.gt.nucleus_ndata) then
       write(*,*)'nucleusCLDMFit_fit_GN: increase nucleus_ndata', nucleus_ndata, AMEdata%nmax
    endif
    !
    !GLOBAL_coef_meta      = coef_meta
    !
    if (lverb_fit) write(*,*)"Enter Fit GN algorithm"
    if (lverb_fit) write(*,*)"Model 0    (nsat)       :", coef_fs%doModel0
    if (lverb_fit) write(*,*)"Model 1    (ncl)        :", coef_fs%doModel1
    if (lverb_fit) write(*,*)"Model 2 (+ neutron skin):", coef_fs%doModel2
    if (lverb_fit) write(*,*)"Model 3 (+ exchange)    :", coef_fs%doModel3
    if (lverb_fit) write(*,*)"Model 4 (+ curvature)   :", coef_fs%doModel4
    if (lverb_fit) write(*,*)"Model 5 (+ pairing)     :", coef_fs%doModel5
    if (lverb_fit) write(*,*)"Model 6 (+ Wigner)      :", coef_fs%doModel6
    if (lverb_fit) write(*,*)
    if (lverb_fit) write(*,*)" Remove oems            :  ", remove_oems
    if (lverb_fit) write(*,*)
    if (lverb_fit) write(*,*)"        FS model        :", coef_fs%par_model
    if (lverb_fit) write(*,*)"Fit:  1 = etot, 2 = e2a :", coef_fs%par_fit
    if (lverb_fit) write(*,*)"number of parameters    =", nvarFit
    if (lverb_fit) write(*,*)

    !
    ! Initialise array to minimise
    
    !
    fs_param(1) = coef_fs%Ccoul
    fs_param(2) = coef_fs%Csurf
    fs_param(3) = coef_fs%CsigI
    if(remove_oems.eq.'n')then
       fs_param(4) = coef_fs%Ccurv
       fs_param(5) = coef_fs%Cbeta
       fs_param(6) = coef_fs%Cpair
       fs_param(7) = coef_fs%Cpairsym
       fs_param(8) = coef_fs%Cwig
    elseif(remove_oems.eq.'y')then
       if(coef_fs%par_model.eq.1.or.coef_fs%par_model.eq.2)then    
          fs_param(4) = coef_fs%Cpair
          fs_param(5) = coef_fs%Cpairsym
          fs_param(6) = coef_fs%Ccurv
          fs_param(7) = coef_fs%Cbeta
          fs_param(8) = coef_fs%Cwig
       elseif(coef_fs%par_model.eq.3.or.coef_fs%par_model.eq.4)then        
          fs_param(4) = coef_fs%Ccurv
          fs_param(5) = coef_fs%Cbeta
          fs_param(6) = coef_fs%Cpair
          fs_param(7) = coef_fs%Cpairsym
          fs_param(8) = coef_fs%Cwig
       endif
    endif
    fs_param2(1:nvarFit) = fs_param(1:nvarFit)
    !
    aFsFlag(1) = coef_fs%par_model
    aFsFlag(2) = coef_fs%par_fit
    aFsFlag(3) = coef_fs%par_solve
    !
    fs_param_std(1)  = coef_fs%sigSurf
    fs_param_std(2)  = coef_fs%sigI
    fs_param_std(3)  = coef_fs%bsurf
    fs_param_std(4)  = coef_fs%pSurf
    fs_param_std(5)  = coef_fs%alphaCurv
    fs_param_std(6)  = coef_fs%betaCurv
    fs_param_std(7)  = coef_fs%sigCurv
    fs_param_std(8)  = coef_fs%aPair_scalar
    fs_param_std(9)  = coef_fs%aPair_vector
    fs_param_std(10) = coef_fs%aPair_p

    !
    write(*,*)'remove_oems :',remove_oems
    write(*,*)'fs_param(:) =',fs_param(:)
    write(*,*)'aFsFlag(:) =',aFsFlag(:)
    write(*,*)'fs_param_std(:) =',fs_param_std(:)
    !stop
    ! Start iteration
    !
    ! intial guess for ncl
    !
    ncl_init = 0.15_pr
    !
    !n: number of data
    !m: number of parameters
    !
    sigE   = 1.0_pr         !  0.1 ! in MeV
    sige2a = 1.0_pr         !  0.1 ! in MeV
    !
    chi0   = 1.d10
    iter = 1
    !
    do
       !
       if (lverb_fit) write(*,*)"Iter:",iter
      
       !
       !    IN COEF WE HAVE
       ! coef_fs%Ccurv = fs_param(4)
       ! coef_fs%Cbeta = fs_param(5)
       ! coef_fs%Cpair = fs_param(6)
       ! coef_fs%Cpairsym = fs_param(7)
       !        
       !  THEN CHANGE WHEN REMOVE OEMS
       !       
       if (remove_oems.eq.'y'.and.aFsFlag(1).eq.2)then

          fs_param(6)= fs_param(4)
          fs_param(7)= fs_param(5)

       elseif(remove_oems.eq.'n')then
          ! keep the same
       endif

       !
       call nucleusCLDM_setup_coef(aFsFlag, fs_param, fs_param_std, aSurf, coef_fs2)
       !

       if (remove_oems.eq.'y')then
          !   nvarFit = coef_fs%nvar + 2
          coef_fs2%doModel5  = 1
       else
          !  nvarFit = coef_fs%nvar
       endif
       ! construction of the vector y-f
       !
       vecY(:) = 0._pr
       !
       chiE   = 0._pr
       chie2a = 0._pr
       chiN   = 0._pr
       costJ(:,:)  = 0._pr
       costJT(:,:) = 0._pr
       !
       fFail = .false.

       do i = 1, AMEdata%nmax
          !
          A_exp        = real(AMEdata%A(i))
          Z_exp        = real(AMEdata%Z(i))
          E_cl_exp     = AMEdata%BE(i)
          E_cl_err_exp = AMEdata%dBE(i)
          !
          ! take init value for the first calculation, or previous solution for the others
          !
          if (i.eq.1) then
             ncl = ncl_init
          else
             ncl = ncl0
          endif
          !
          if (A_exp.gt.Z_exp) then
             !
             if (lverb_fit) write(*,*)
             if (lverb_fit) write(*,*) '    AME data: ', i, AMEdata%A(i), AMEdata%Z(i), AMEdata%BE(i)
             !
             ! if remove odd-even staggering
             !if(remove_oddeven_stg.eq.'yes')then
             ! 
             ! call nucleusCLDMFit_remove_odd_even_staggering(i,AMEdata,coef_fs2,E_cl_exp)
             !
             !if (lverb_fit) write(*,*)'AME odd-even stg removed: ',i, AMEdata%A(i), AMEdata%Z(i), E_cl_exp
             !
             !			 endif
             !
             call nucleusCLDM_setup_nucleus(coef_meta, coef_fs2, A_exp, Z_exp, ncl, nucleus, ifail)
             !
             if (lverb_fit) write(*,*)'  nucleus:', nucleus%E_cl, nucleus%E_bulk, nucleus%E_coul, nucleus%E_surf
             if (lverb_fit) write(*,*)'  ncl, Pcl :', nucleus%n_cl, nucleus%pre_cl
             if (lverb_fit) write(*,*)'  asurf :', asurf
             !
             if (ifail.eq.0) then
                !             
                diffE   =  ( E_cl_exp - nucleus%E_cl ) / sigE
                diffe2a =  ( E_cl_exp - nucleus%E_cl ) / real(A_exp) / sige2a
                !
                !
                !IF (A_exp.eq.50.and.Z_exp.eq.17) then
                !   write(*,*)'ener2:',A_exp, Z_exp, ncl, nucleusOut%E_cl, nucleusOut%E_coul,&
                !        & nucleusOut%E_surf
                !   write(*,*)'BE',E_cl_exp
                !   stop
                !endif
                !
                ncl0 = nucleus%n_cl
                !
                !if(A_exp.eq.50)then
                !   write(*,*)A_exp,Z_exp,E_cl_exp,thermo%E_cl
                !endif
                !
                ! setup the jacobian
                !
                call nucleusCLDMFit_setup_Jac(remove_oems, nvarFit, coef_meta, coef_fs2, AMEdata, A_exp, Z_exp, ncl0, nucleus, i, costJ, costJT)
                !
             elseif(ifail.eq.1)then

                fFail = .true.

                diffE   = 10.0e10
                diffE2a = 10.0e10
                costJ(i,:)  = 10.e5*i
                costJT(:,i) = 10.e5*i

             endif
             !
             chiE   = chiE   + diffE**2
             chie2a = chie2a + diffe2a**2
             chiN   = chiN   + 1._pr
             !
             if (coef_fs%par_fit.eq.1) vecY(i) = diffE
             if (coef_fs%par_fit.eq.2) vecY(i) = diffe2a
             !
          endif
          !
       enddo
       !
       ! compute the chi (cost function)
       !
       if (chiN.gt.nvarFit) chiN = chiN - nvarFit
       chiE   = dsqrt( chiE / chiN )
       chie2a = dsqrt( chie2a / chiN )
       chi    = dsqrt( sum( vecY(:)**2 )  / chiN )
       !
       if (lverb_fit) write(*,*)"chiN  :",chiN
       if (lverb_fit) write(*,*)"chiE  :",chiE
       if (lverb_fit) write(*,*)"chie2a:",chie2a
       if (lverb_fit) write(*,*)"chi   :",chi
       !
      !stop	
       ! reshape( source, shape[, pad][, order] )
       ! rehapes source to shape shape
       !
       if(fFail)then

          step(:) = 100.0

       else

          if (lverb_fit) write(*,*)"Build matJTJ"
          !

          matJTJ = MATMUL(costJT,costJ)
          !
	  !     if (lverb_fit) write(*,*)"costJT:",costJ
          !      if (lverb_fit) write(*,*)"matJTJ:",matJTJ
          !      if (lverb_fit) write(*,*)"dimensions :",AMEdata%nmax,nvarFit
          !stop 
          ! compute inverse of matJTJ
          !
          call inverse(matJTJ, matInvJTJ, nvarFit)
          !
          ! compute the new solution using GN algorithm

          if (lverb_fit) write(*,*)"costJT:",costJT
          if (lverb_fit) write(*,*)" costJ:",costJ
	      !if (lverb_fit) write(*,*)"matInvJTJ:",matInvJTJ

          !
          step(:) = MATMUL( matInvJTJ, MATMUL( costJT, vecY ) )
          !
		  !if (lverb_fit) write(*,*)'costJ ',costJ
		  !if (lverb_fit) write(*,*)'costJT ',costJT(7,:)
		  if (lverb_fit) write(*,*)'matJTJ ',matJTJ
		  !if (lverb_fit) write(*,*)'step(:) ',step(:)
          if (lverb_fit) write(*,*)"Iter:",iter	
          if (lverb_fit) write(*,*)"nvarFit:",nvarFit  
		  !stop
          !
          !

       endif
       !

       ! Incrementation of the parameters

       fs_param2(:) = fs_param2(:) + step(:)
       !
       fs_param(1:nvarFit) = fs_param2(1:nvarFit)

       !nucleus_param%Ccoul = nucleus_param%Ccoul + step(1)
       !nucleus_param%Csurf = nucleus_param%Csurf + step(2)
       !nucleus_param%CsigI = nucleus_param%CsigI + step(3) 
       !
       ! model4 = add curvature parameters
       !
       !if(nucleus_param%doModel4.eq.1)then
       !   nucleus_param%Ccurv = nucleus_param%Ccurv + step(4)
       !   nucleus_param%Cbeta = nucleus_param%Cbeta + step(5)
       !endif
       !
       ! model5 = add pairing parameter
       !
       !if(nucleus_param%doModel5.eq.1)then
       !   nucleus_param%Cpair = nucleus_param%Cpair + step(6)
       !endif
       !   
       ! model6 = add Wigner parameters
       !
       !if(nucleus_param%doModel6.eq.1)then
       !   nucleus_param%Cwig  = nucleus_param%Cwig  + step(7)
       !   nucleus_param%Cwig2 = nucleus_param%Cwig2 + step(8)
       !endif
       !
       accX = sum( step(:)**2 )
       accY = chi - chi0
       !
       chi0 = chi
       iter  = iter + 1
       !
       if (lverb_fit) write(*,'(a10,10f14.5)')"  Coef  :",fs_param(:)
       if (lverb_fit) write(*,'(a10,10f14.5)')"  Coef2 :",fs_param2(:)
       !
       if (lverb_fit) write(*,'(a10,10d14.5)')"  step(:):",step(:)
       if (lverb_fit) write(*,'(a26,10d14.5)')"accX  = sum(step(:)**2 ):",accX
       !
       !write(*,*)'coef:',fs_param(1:nvarFit)
       !write(*,*)'acc :',accX, accY
       if (lverb_fit) write(*,*)"  acc    :",accX, accY
       !
       !if (iter.gt.100) exit
       !if (dabs(accX).le.1.d-5)exit
       if (dabs(accY).le.1.d-5)exit
       !       if (dabs(accY).le.1.d-5)then
       !           if(dabs(step(4)).le.1.d-5)then
       !			exit
       !		endif
       !  endif

       if (iter.gt.10) exit
       !
    enddo
    !
    ! save chi output
    chiOut(1) = chie2a
    chiOut(2) = chiE
    chiOut(3) = chiN
    !
    ! save step out
    do i = 1, nvarFit
       stepOut(i) = step(i)
    enddo
    !
    if (lverb_fit) write(*,'(a12,10f14.5)')'final chi e2A :',chie2a
    if (lverb_fit) write(*,'(a12,10f14.5)')'final chi E   :',chiE
    if (lverb_fit) write(*,'(a12,10f14.5)')'final coef    :',fs_param(:)
    if (lverb_fit) write(*,'(a12,10d14.5)')'error param   :',stepOut(:)
    if (lverb_fit) write(*,'(a12,10d14.5)')'error param   :',step(:)
    !
    if (remove_oems.eq.'y') then 
       if (lverb_fit) write(*,'(a18,10f14.5)')

       if(coef_fs%par_model.eq.1.or.coef_fs%par_model.eq.2)then 
          !
          if (lverb_fit) write(*,'(a22,10f14.5)')'final Delta_pair_sat :',fs_param(4)*coef_fs%aPair_scalar 
          if (lverb_fit) write(*,'(a22,10f14.5)')'final Delta_pair_sym :',fs_param(5)*coef_fs%aPair_vector
          ! put back to one the param not used to the fit
          fs_param(6)= 1.0
          fs_param(7)= 1.0
          !
       elseif(coef_fs%par_model.eq.3.or.coef_fs%par_model.eq.4)then 
          if (lverb_fit) write(*,'(a22,10f14.5)')'final Delta_pair_sat :',fs_param(6)*coef_fs%aPair_scalar 
          if (lverb_fit) write(*,'(a22,10f14.5)')'final Delta_pair_sym :',fs_param(7)*coef_fs%aPair_vector
       endif

       if (lverb_fit) write(*,'(a18,10f14.5)')
    endif
    !
    close(16)
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
    if (lverb_fit) write(*,*)" - Exit nucleusCLDMFit_fit_GN"
    !
  end subroutine nucleusCLDMFit_fit_GN
  !
  !
  subroutine nucleusCLDMFit_setup_Jac(remove_oems,nvarFit, coef_meta, coef_fs, AMEdata, xAcl, xZcl, xncl, nucleus, i, costJ, costJT)
    !
    implicit none
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    character(len=common_length_1),  intent(in)  :: remove_oems
    TYPE (matterBarT0All_coef),    intent(in)  :: coef_meta  
    TYPE (nucleusCLDM_coef),       intent(in)  :: coef_fs
    TYPE (nucleus_data),           intent(in)  :: AMEdata
    real (kind=pr),                intent(in)  :: xAcl, xZcl, xncl
    TYPE (nucleus_output),         intent(in)  :: nucleus
    integer,                       intent(in)  :: i
    integer,                       intent(in)  :: nvarFit
    !
    ! ---------------------
    ! IN-OUTPUT VARIABLES
    ! ---------------------
    !
    real (kind=pr), dimension(AMEdata%nmax,nvarFit), intent(inout) :: costJ
    real (kind=pr), dimension(nvarFit,AMEdata%nmax), intent(inout) :: costJT
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    integer                      :: ifail
    TYPE (nucleusCLDM_coef)      :: coef_fs2
    TYPE (nucleus_output)        :: nucleus2
    real (kind=pr)               :: denom
    real (kind=pr)               :: gradE
    integer                      :: j
    real (kind=pr)               :: xh =  1.d-3
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb_fit) write(*,*)" - enter nucleusCLDMFit_setup_Jac"
    !write(*,*)coef_meta%mm_nep(0,:)
    !write(*,*)coef_meta%mm_nep(1,:)

    !
    do j = 1, nvarFit
       !
       !if (lverb) write(*,*)" - j = ",j
       !
       coef_fs2 = coef_fs
       !
       ! always present: ccoul, csurf, csigI
       if (j.eq.1) then     
          coef_fs2%Ccoul = coef_fs%Ccoul * ( 1._pr + xh ) 
          denom = coef_fs%Ccoul
       endif
       if (j.eq.2) then     
          coef_fs2%Csurf = coef_fs%Csurf * ( 1._pr + xh ) 
          denom = coef_fs%Csurf
       endif
       if (j.eq.3) then     
          coef_fs2%CsigI = coef_fs%CsigI * ( 1._pr + xh ) 
          denom = coef_fs%CsigI
       endif
       !
       ! case where we don't remove odd-even staggering
       !
       if(remove_oems.eq.'n')then
          if (j.eq.4) then
             coef_fs2%Ccurv = coef_fs%Ccurv * ( 1._pr + xh ) 
             denom = coef_fs%Ccurv
          endif
          if(j.eq.5)then
             coef_fs2%Cbeta = coef_fs%Cbeta * ( 1._pr + xh ) 
             denom = coef_fs%Cbeta
          endif
          if(j.eq.6)then
             coef_fs2%Cpair = coef_fs%Cpair * ( 1._pr + xh ) 
             denom = coef_fs%Cpair
          endif
          if (j.eq.7)then
             coef_fs2%Cpairsym = coef_fs%Cpairsym * ( 1._pr + xh )
             denom = coef_fs%Cpairsym
          endif
          if (j.eq.8)then
             coef_fs2%Cwig = coef_fs%Cwig * ( 1._pr + xh )
             denom = coef_fs%Cwig
          endif
          !
          ! if we do remove the odd-even staggering
       elseif(remove_oems.eq.'y')then
          !    depends on the FS models
          !
          ! if model 1 or 2, change the order of leptodermous expansion
          !
          if(coef_fs%par_model.eq.1.or.coef_fs%par_model.eq.2)then
             if (j.eq.4)then
                coef_fs2%Cpair = coef_fs%Cpair * ( 1._pr + xh ) 
                denom = coef_fs%Cpair
             endif
             if (j.eq.5)then
                coef_fs2%Cpairsym = coef_fs%Cpairsym * ( 1._pr + xh )
                denom = coef_fs%Cpairsym
             endif
             if (j.eq.6)then
                coef_fs2%Ccurv = coef_fs%Ccurv * ( 1._pr + xh ) 
                denom = coef_fs%Ccurv
             endif
             if (j.eq.7)then
                coef_fs2%Cbeta = coef_fs%Cbeta * ( 1._pr + xh )
                denom = coef_fs%Cbeta
             endif
             if (j.eq.8)then
                coef_fs2%Cwig = coef_fs%Cwig * ( 1._pr + xh )
                denom = coef_fs%Cwig
             endif
             !	
             ! if model 3 or 4, just add 2 new parameters to fit	
             !
          elseif(coef_fs%par_model.eq.3.or.coef_fs%par_model.eq.4)then
             if (j.eq.4) then
                coef_fs2%Ccurv = coef_fs%Ccurv * ( 1._pr + xh ) 
                denom = coef_fs%Ccurv
             endif
             if(j.eq.5)then
                coef_fs2%Cbeta = coef_fs%Cbeta * ( 1._pr + xh ) 
                denom = coef_fs%Cbeta
             endif
             if(j.eq.6)then
                coef_fs2%Cpair = coef_fs%Cpair * ( 1._pr + xh ) 
                denom = coef_fs%Cpair
             endif
             if (j.eq.7)then
                coef_fs2%Cpairsym = coef_fs%Cpairsym * ( 1._pr + xh )
                denom = coef_fs%Cpairsym
             endif
             if (j.eq.8)then
                coef_fs2%Cwig = coef_fs%Cwig * ( 1._pr + xh )
                denom = coef_fs%Cwig
             endif
          endif

       endif
       !
       !       if (lverb_fit) write(*,*)'Coul:',coef_fs%Ccoul,coef_fs2%Ccoul
       !      if (lverb_fit) write(*,*)'Surf:',coef_fs%Csurf,coef_fs2%Csurf
       !     if (lverb_fit) write(*,*)'SigI:',coef_fs%CsigI,coef_fs2%CsigI
       !    if (lverb_fit) write(*,*)'curv:',coef_fs%Ccurv,coef_fs2%Ccurv
       !   if (lverb_fit) write(*,*)'curvBeta:',coef_fs%Cbeta,coef_fs2%Cbeta
       !  if (lverb_fit) write(*,*)'pair:',coef_fs%Cpair,coef_fs2%Cpair
       ! if (lverb_fit) write(*,*)'pairsym:',coef_fs%Cbeta,coef_fs2%Cpairsym
       !       stop
       !
       call nucleusCLDM_setup_nucleus(coef_meta, coef_fs2, xAcl, xZcl, xncl, nucleus2, ifail)
       !
       if(ifail.eq.0)then

          if (coef_fs%par_fit.eq.1) gradE = ( nucleus2%E_cl - nucleus%E_cl ) / xh
          if (coef_fs%par_fit.eq.2) gradE = ( nucleus2%E_cl - nucleus%E_cl ) / ( xAcl * xh )
          !
          ! if (j.eq.2) costJ(i,j) = gradE / coef_fs%Csurf
          ! if (j.eq.3) costJ(i,j) = gradE / coef_fs%CsigI
          ! if (j.eq.4) costJ(i,j) = gradE / coef_fs%Ccurv
          ! if (j.eq.5) costJ(i,j) = gradE / coef_fs%Cbeta
          ! if (j.eq.6) costJ(i,j) = gradE / coef_fs%Cpair
          ! if (j.eq.7) costJ(i,j) = gradE / coef_fs%Cpairsym
          ! if (j.eq.8) costJ(i,j) = gradE / coef_fs%Cwig
          !
       elseif(ifail.eq.1)then

          gradE = 100.0*i*j / xh

       endif

       costJ(i,j) = gradE / denom
       costJT(j,i) = costJ(i,j)
       !
    enddo
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
    if (lverb_fit) write(*,*)" - Exit nucleusCLDMFit_setup_Jac"
    !
  endsubroutine nucleusCLDMFit_setup_Jac
  !
  ! Use simple routine to determine a_surf
  ! comparing microscopic calculation of KA_Sn100
  !
  subroutine nucleusCLDMFit_fit_aSurf(coef_meta, coef_fs, aKANucData, surfFit, ifail)
    !
    use matinv;
    !
    implicit none
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    TYPE (matterBarT0All_coef),        intent(in)  :: coef_meta
    TYPE (nucleusCLDM_coef),           intent(in)  :: coef_fs
    real (kind=pr), dimension(4),      intent(in)  :: aKANucData
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    real (kind=pr),                    intent(out)  :: surfFit
    integer,                           intent(out)  :: ifail
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    TYPE (nucleusCLDM_coef)  :: coef_fs2
    TYPE (nucleus_output)    :: nucleus
    real (kind=pr)           :: a_surf_init, eps, step, diff, diff0    
    real (kind=pr)           :: KA_Sn100_CHFB    
    real (kind=pr)           :: A, Z, ncl    
    integer                  :: i, nMax, nEps1
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb_fit) write(*,*)" - enter nucleusCLDMFit_fit_aSurf"
    !
    coef_fs2 = coef_fs
    !
    ! initial variables
    a_surf_init = coef_fs%aSurf
    eps   = 0.5
    step  = 0.05
    nEps1 = 250
    nMax  = 450
    diff  = 1000.
    diff0 = 2000.
    !   READ NUCLEI
    A     = aKANucData(1)
    Z     = aKANucData(2)
    ncl   = aKANucData(3)
    !
    ! READ K_A_Sn100 HF
    !
    KA_Sn100_CHFB = aKANucData(4)
    !
    if (lverb_fit) write(*,*)'Nucleus: A, Z =', int(A), int(Z)
    if (lverb_fit) write(*,*)'initial guess aSurf =',a_surf_init
    if (lverb_fit) write(*,*)'KA HF =',KA_Sn100_CHFB
    !
    i = 1
    do 
       !
       if (i.eq.1) coef_fs2%aSurf = a_surf_init
       !
       call nucleusCLDM_setup_nucleus(coef_meta, coef_fs2, A, Z, ncl, nucleus, ifail)
       !
       diff = KA_Sn100_CHFB - nucleus%KA_cl
       !
       if (lverb_fit) write(*,*)'iter =',i
       if (lverb_fit) write(*,*)'aSurf =',coef_fs2%aSurf
       if (lverb_fit) write(*,*)'diff   =',diff
       if (lverb_fit) write(*,*)'KA: HF, CLDM =',KA_Sn100_CHFB,nucleus%KA_cl
       if (lverb_fit) write(*,*)
       !
       if (abs(diff).lt.eps)then
          if (lverb_fit) write(*,*)'abs(diff)   =',abs(diff)
          if (lverb_fit) write(*,*)'convergence in',i,'iterations, exit.'
          exit
       endif
       !
       if (abs(diff).gt.abs(diff0)) step = - step
       !
       if (i.gt.nEps1)then 
          if (lverb_fit) write(*,*)'change eps from 0.5 to 1.0 MeV'
          eps = 1.0
       endif
       !
       if (i.gt.nMax)then
          write(*,*)'too much iteration. stop.'
          stop
       endif
       !
       coef_fs2%aSurf = coef_fs2%aSurf + step
       diff0 = diff
       i = i + 1
       !
    enddo
    !
    surfFit = coef_fs2%aSurf
    !
    if (lverb_fit) write(*,*)'Ksurf: HF, CLDM =',KA_Sn100_CHFB, nucleus%KA_cl
    if (lverb_fit) write(*,*)'aSurf =',coef_fs2%aSurf
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
    if (lverb_fit) write(*,*)" - Exit nucleusCLDMFit_fit_aSurf"
    !
  endsubroutine nucleusCLDMFit_fit_aSurf
  !
end MODULE nucleusCLDMFitCore

