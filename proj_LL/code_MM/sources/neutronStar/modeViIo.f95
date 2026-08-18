!
! =============================================================
!
!                        MODULE modeViIo
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!  Calculate the viscosity mode in NS crust.
!
!
! --------------------Public subroutines-----------------------
!
!
! -------------------------------------------------------------
! Code by Guilherme Grams, Jerome Margueron, Diane Joly
! IP2I Lyon, France
! Date: 28-05-2021
! Latest revision - 28-05-2021
! -------------------------------------------------------------
!
module modeVisIo
  !
  use acc; use cst; use commType;
  !
  implicit none
  !
  public &
       modeVi_write_mode_py, &
       modeVi_write_mode, &
       modeVi_read_inputs, &
       modeVi_setup_fname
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
  ! -------------------------------------------------------------
  ! This routine calculate the meta-model EoS for densities given
  ! in aDen.
  ! -------------------------------------------------------------
  !
  subroutine modeVi_write_mode_py(mf_model, ffg_type, mm_type, mm_eparamR, &
       & qyc_type, qyc_eparamR, pair_model, pair_type, pair_bcs, pair_eparamR, &
       & fs_param, aCoefFS, nNuc, aNuc, aOut)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_3),             intent(in)  :: mf_model
    character(len=common_length_2),             intent(in)  :: ffg_type
    character(len=common_length_4),             intent(in)  :: mm_type
    character(len=common_length_7),             intent(in)  :: qyc_type
    real (kind=pr), dimension(matterBarT0All_Param_MM),   intent(in)  :: mm_eparamR
    !    integer, dimension(matterBarT0All_Param_MM), intent(in)  :: mm_eparam
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(in)  :: qyc_eparamR
    !    integer, dimension(matterBarT0All_Param_Qyc) :: qyc_eparam
    character(len=common_length_3),             intent(in)  :: pair_model
    character(len=common_length_5),             intent(in)  :: pair_type
    character(len=common_length_3),             intent(in)  :: pair_bcs
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(in)  :: pair_eparamR
    !
    integer,        dimension(3) ,                        intent(in)  :: fs_param
    real (kind=pr), dimension(nucleusCLDM_Param),         intent(in)  :: aCoefFS
    !
    integer,                                              intent(in)  :: nNuc
    real (kind=pr), dimension(nNuc,3),                    intent(in)  :: aNuc
    !
    ! output variables
    !
    real (kind=pr), dimension(nNuc,18), intent(out) :: aOut
    !
    ! local variables
    !
    integer, dimension(matterBarT0All_Param_MM)  :: mm_param
    integer, dimension(matterBarT0All_Param_Qyc) :: qyc_param
    TYPE (matterBarT0All_coef)     :: coef_meta
    TYPE (nucleusCLDM_coef)        :: coef_fs
    TYPE (nucleus_output)          :: nucleus
    !
    integer                       :: inuc
    real (kind=pr)                :: xA, xZ, xncl
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    mm_param(:) = int( mm_eparamR(:) )
    qyc_param(:) = int( qyc_eparamR(:) )
    !
    if (lverb) write(*,*)" - enter neutronStar_write_nsEOS_py"
    !
    ! set up coefficients
    !
    call matterBarT0All_setup_coef(coef_meta, mf_model, pair_model, ffg_type=ffg_type, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_param, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_eparamR)
    !
    call nucleusCLDM_setup_coef(fs_param, aCoefFS, coef_fs)
    !
    do inuc = 1, nNuc
       !
       ! set the input array aNuc
       !

       !
    enddo
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine modeVi_write_mode_py
  !
  ! ------------------------------------------------------------------
  ! This routine calculate the nucleus binding energy for a given A,Z
  ! ------------------------------------------------------------------
  !
  subroutine modeVi_write_nsEOS(i_fs_param, i_force, i_path, i_name)
  !subroutine neutronStar_write_nsEOS(i_fs_param, i_fs_force, i_path, i_name)
    !
    implicit none
    !
    integer, dimension(3),             intent(in)  :: i_fs_param
    character (len=common_length_max), intent(in)  :: i_force
    character(len=50),                 intent(in), optional :: i_path
    character(len=20),                 intent(in), optional :: i_name
    !
    ! local variables
    !
    integer                 :: NPOINT, iDen, nDen, ndata
    real (kind=pr)          :: den_min, den_max, den_log_max
    real (kind=pr)          :: den_step_lin, den_step_core, den_step_log
    real (kind=pr)          :: nBar
    real (kind=pr),dimension(:),allocatable  :: nBVec
    character(len=common_length_3) :: mf_model
    character(len=common_length_3) :: pair_model
    character(len=common_length_2) :: ffg_type
    character(len=common_length_4) :: mm_type
    character(len=common_length_7) :: qyc_type
    character(len=common_length_5) :: pair_type
    character(len=common_length_3) :: pair_bcs
    integer, dimension(matterBarT0All_Param_MM)   :: mm_param
    integer, dimension(matterBarT0All_Param_Qyc)  :: qyc_param
    real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pair_param
    character(len=common_length_max)             :: beta_muon
    !
    real (kind=pr), dimension(nucleusCLDM_Param) :: aCoefFS
    !
    TYPE (matterBarT0All_coef)    :: coef_meta
    TYPE (matterLepT0_coef)       :: coeflep
    !TYPE (matterBarT0All_nep)     :: emp
    TYPE (nucleusCLDM_coef)        :: coef_fs
    !
    integer, parameter               :: nVar   = 4
    integer, parameter               :: nFlags = 2
    real (kind=pr), dimension(nVar)  :: aInit
    integer, dimension(nFlags)       :: flags_ns
    !
    TYPE (nucleus_output)          :: nucleusOut
   TYPE (neutronStar_eos_outputs)  :: nsEosbeta, nsEosUM
    !
    type (common_outfname)        :: fname
    !
    integer        :: inuc
    real (kind=pr) :: xA, xZ, xncl
    !
    ! character variables to name output
    character (len=1) :: cFS1 
    character (len=4) :: cFit     
    !
    write(cFS1,'(i1)') i_fs_param(1)
    !
    if(i_fs_param(2).eq.0) write(cFit,'(a3)')"std"  
    if(i_fs_param(2).eq.1) write(cFit,'(a4)')"Etot"
    if(i_fs_param(2).eq.2) write(cFit,'(a3)')"E2A"       
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (nucleus_lverb) write(*,*)" - enter neutronStar_write_nsEOS"
    !
    ! Read inputs
    !
    call matterBetaT0_read_inputs(mf_model, pair_model, ffg_type, &
       & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, &
       & pair_param, beta_muon)     
    
    !call matterBarT0All_read_inputs(mf_model, pair_model, ffg_type, &
    !     & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, pair_param)
    !
    !
    call neutronStar_read_inputs(i_fs_param, i_force, aCoefFS)
    !
    ! set up coefficients
    !
    call matterBarT0All_setup_coef(coef_meta, mf_model, pair_model, ffg_type=ffg_type, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_param, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_param)
    call matterLepT0_setup_coef(coeflep)
    !
    call nucleusCLDM_setup_coef(i_fs_param, aCoefFS, coef_fs)
    !
    ! you can use the default storage folder and name
    !
    if (present(i_path)) then
       call neutronStar_setup_fname(coef_meta, fname, i_path, i_name)
       !call neutronStar_setup_fname(coef_meta, coef_fs, fname, i_path, i_name)
    else
       call neutronStar_setup_fname(coef_meta, fname)
       !call neutronStar_setup_fname(coef_meta, coef_fs, fname)
    endif
    !
    ! binding energy to a given nucleus
    !
    !open(unit=22,file=adjustl(trim(fname%full)//"CrustBeta-"//trim(i_force)//"-FS"//trim(cFS1)//"-Fit-"//trim(cFit)//".dat",status="unknown")
    write(22,*)"#   nB(fm-3), Acl, Zcl, Icl, Itot, Ye, u, E/A_cl (MeV), E/A_bulk (MeV), E/A_coul (MeV), E/A_surf (MeV), E/A_curv (MeV)"                
    !open(70,file=adjustl(trim(fname%full)//"-eos.dat"),status="unknown")
    !write(70,'(a1,a40,f10.3)')"#",""
    !write(70,'(a6,20a14)')"# i","ncl","Acl","Zcl","E","E/A","KAnuc","E_GMR"
    !
    ! flag do fixed Z (shell), or fixed Ye
    flags_ns(1) =  0    ! 0 = don't do, 1 = do fixed Z, 2 = do fixed Ye
    !flag do crust     
    flags_ns(2) =  1    ! 0 = just uniform matter, 1 = do crust
    !
    ! set-up initial guess
    !
    aInit(1)  =  60.0   ! Acl
    aInit(2)  =  0.167  ! ncl 
    aInit(3)  =  0.4    ! Ye
    aInit(4)  =  0.0    ! ng (start on outer crust) 
    !
    ! ************************************
    !             Density array     
    ! ************************************
    !
    den_min     = 1.d-6    ! min density for the empirical eos in fm-3
    den_max     = 1.0      ! max density for the empirical eos in fm-3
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
	if (nDen.gt.neutronStar_nunif) then
		write(*,*)"Increase global parameter neutronStar_nunif",neutronStar_nunif,nDen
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
    if (nucleus_lverb) write(*,'(a4,20a12)')"inuc","ncl","A","Z","Ecl","Ecl/A","KA","KA_bulk","Egmr"
    !
    !
    call neutronStar_compute_nseos(coef_meta, beta_muon, coeflep, coef_fs, aInit, flags_ns, nBVec, nDen, nsEosBeta, nsEosUM)
    !call neutronStar_compute_nseos(coef_meta, coef_fs, aInit, flags_ns, nBar, nsOut)
    !nsUnif_compute_eos(coef_meta,nsUnif_inp,nsUnif_param, nseosUM,nseosBeta,nseosGS)
    !
    do inuc = 1, nDen
       !
       nBar = nBVec(inuc)
       !if (nucleus_lverb) write(*,'(i4,13f12.4)')inuc, nucleusOut%n_cl, xA, xZ, &
       !     & nucleusOut%E_cl, nucleusOut%e2a_cl, &
       !     & nucleusOut%KA_cl,nucleusOut%KA_bulk, nucleusOut%E_GMR
       !
       !write(22,*)GLOBAL_nBar, AclBeta, ZclBeta, crustBeta%xi, (1._pr - 2._pr *  YeBeta), &
       !     &  YeBeta, crustBeta%u, crustBeta%E_cl/AclBeta, crustBeta%e2acl_bulk, crustBeta%E_coul/AclBeta,&
       !     &  crustBeta%E_surf/AclBeta, crustBeta%E_curv/AclBeta
       !
    enddo
    !
    close(22)
    !
    deallocate(nBVec)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine modeVi_write_nsEOS
  !
  ! ======================================================
  ! ======================================================
  ! Read inputs in file or as arguments
  ! ======================================================
  ! ======================================================
  !
  !
  subroutine modeVi_read_inputs(i_force, aCoefFS)
    !
    IMPLICIT None
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    character (len=common_length_max), intent(in)  :: i_force
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    real (kind=pr), dimension(nucleusCLDM_Param), intent(out) :: aCoefFS
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    integer :: i
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb) write(*,*)" - enter modeVi_read_inputs"
    !
    if (lverb) write(*,'(T4,a22,a10)')"Nuclear Interaction = ",i_force
    !
    ! read fitted parameters
    !
    open(10,file="nsCrust-SLy4sat-ms-FS2-MR.dat")
    i = 1
    do
       read(10,*)crust%m(i),crust%R(i),crust%Rcrust
       i = i + 1
    enddo
    crust%im = i -1
    close(10)
    open(10,file="nsCrust-SLy4sat-ms-FS2-eos.dat")
    close(10)
    
    !open(10,file="../inputs/FSparameters/paramFit"//trim(cFit)//"-"//trim(i_force)//"-FS"//trim(cFS1)//".in")
    ! here you shall first check that the file exists, otherwise reply that there is no file
    read(10,*)aCoefFS(:)
    close(10)
    !
    if (lverb) write(*,*)'Finite size parameters:'
    if (lverb) write(*,*)aCoefFS(:)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine modeVi_read_inputs
  !
  !
  subroutine modeVi_setup_fname(i_coef_meta, o_fname, i_path, i_name)
  !subroutine neutronStar_setup_fname(i_coef_meta, i_coef_fs, o_fname, i_path, i_name)
    !
    use version;
    !
    implicit none
    !
    ! input variables
    TYPE (matterBarT0All_coef),  intent(in)           :: i_coef_meta
    !TYPE (neutronStar_coef),      intent(in)           :: i_coef_fs
    character(len=50),           intent(in), optional :: i_path
    character(len=20),           intent(in), optional :: i_name
    ! output variables
    type (common_outfname),  intent(out) :: o_fname
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (nucleus_lverb) write(*,*)" - enter neutronStar_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"../res-"//vers//"/neutronStar/"
    endif
    !
    if (nucleus_lverb) write(*,*)"   fname_path:",trim(o_fname%path),"."
    !
    ! Create output storage folder
    !
    call system("mkdir -p "//o_fname%path)
    !
    ! Set-up the output file name:
    !
    if (present(i_path)) then
       write(o_fname%name,*)trim(adjustl(i_name))
    else
       if (trim(adjustl(i_coef_meta%pair_model)).eq."no".or.trim(adjustl(i_coef_meta%pair_model)).eq."NO") then
          write(o_fname%name,*)trim(adjustl(i_coef_meta%mm_type))
       elseif (trim(adjustl(i_coef_meta%mf_model)).eq."no".or.trim(adjustl(i_coef_meta%mf_model)).eq."NO") then
          write(o_fname%name,*)trim(adjustl(i_coef_meta%pair_type)),"-",trim(adjustl(i_coef_meta%pair_bcs))
       else
          write(o_fname%name,*)trim(adjustl(i_coef_meta%mm_type)),"-",trim(adjustl(i_coef_meta%pair_type)),"-",trim(adjustl(i_coef_meta%pair_bcs))
       endif
    endif
    !
    if (nucleus_lverb) write(*,*)"   fname_name:",adjustl(trim(o_fname%name)),"."
    !
    write(o_fname%full,*)trim(adjustl(o_fname%path))//trim(adjustl(o_fname%name))
    !
    if (nucleus_lverb) write(*,*)"   fname_full:",trim(o_fname%full),"."
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine modeVi_setup_fname
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  !
end module modeVisIo
