!
! =============================================================
!
!                        MODULE nucleusCLDMIo
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!  Calculate the meta equation of state
! !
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
module nucleusCLDMIo
  !
  use acc; use cst; use commType;
  use matterBarT0AllCoef;
  use matterBarT0AllIo;
  use matterBarT0AllType;
  !use nucleusAMECore;
  use nucleusCLDMCore
  use nucleusCLDMCoef
  use nucleusType
  !
  implicit none
  !
  public &
       nucleusCLDM_write_nuc_py, &
       nucleusCLDM_write_nuc, &
       nucleusCLDM_read_inputs, &
       nucleusCLDM_setup_fname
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
  subroutine nucleusCLDM_write_nuc_py(mfModel, ffgtype, mm_type, mm_paramR, &
       & qyc_type, qyc_paramR, pair_model, pair_type, pair_bcs, pair_paramR, &
       & aFsFlag, fs_param, fs_param_std, asurf, nNuc, aNuc, aOut)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_3),             intent(in)  :: mfModel
    character(len=common_length_2),             intent(in)  :: ffgtype
    character(len=common_length_4),             intent(in)  :: mm_type
    character(len=common_length_7),             intent(in)  :: qyc_type
    real (kind=pr), dimension(matterBarT0All_Param_MM),   intent(in)  :: mm_paramR
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(in)  :: qyc_paramR
    character(len=common_length_3),             intent(in)  :: pair_model
    character(len=common_length_5),             intent(in)  :: pair_type
    character(len=common_length_3),             intent(in)  :: pair_bcs
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(in)  :: pair_paramR
    !
    integer,        dimension(3) ,                intent(in)  :: aFsFlag
    real (kind=pr), dimension(nucleusCLDM_Param), intent(in)  :: fs_param
    real (kind=pr), dimension(nucleusCLDM_Param_std), intent(in) :: fs_param_std
    real (kind=pr),                               intent(in)  :: asurf
    !
    integer,                                      intent(in)  :: nNuc
    real (kind=pr), dimension(nNuc,3),            intent(in)  :: aNuc
    !
    ! output variables
    !
    real (kind=pr), dimension(nNuc,19), intent(out) :: aOut
    !
    ! local variables
    integer        :: ifail
    !
    integer, dimension(matterBarT0All_Param_MM)  :: mm_param
    !integer, dimension(matterBarT0All_Param_Qyc) :: qyc_param
    TYPE (matterBarT0All_coef)     :: coef_meta
    TYPE (nucleusCLDM_coef)        :: coef_fs
    TYPE (nucleus_output)          :: nucleus
    !
    integer                        :: inuc
    real (kind=pr)                 :: xA, xZ, xncl
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter nucleusCLDM_write_nuc_py"
    !
    !write(*,*)'nNuc:',nNuc
    !write(*,*)'aNuc:',aNuc
    !stop
    call matterBarT0All_convert_MM(mm_paramR, mm_param)
    !mm_param(:) = int( mm_eparamR(:) )
    !qyc_param(:) = int( qyc_paramR(:) )
    !
    ! set up coefficients:
    !
    ! coef_meta:
    !
    call matterBarT0All_setup_coef(coef_meta, mfModel, pair_model, ffgtype=ffgtype, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_paramR, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_paramR)
    !
    ! coef_fs:
    !
    call nucleusCLDM_setup_coef(aFsFlag, fs_param, fs_param_std, asurf, coef_fs)
    !
    ! loop over input array:
    !
    do inuc = 1, nNuc
       !
       ! read the input array aNuc:
       !
       xA   = aNuc(iNuc,1)
       xZ   = aNuc(iNuc,2)
       xncl = aNuc(iNuc,3)
       !
       ! call nucleus routine:
       !
       call nucleusCLDM_setup_nucleus(coef_meta, coef_fs, xA, xZ, xncl, nucleus, ifail)
       !
       ! store results in output array:
       !
       aOut(inuc,1)   = xA
       aOut(inuc,2)   = xZ
       aOut(inuc,3)   = xncl
       aOut(inuc,4)   = nucleus%n_cl
       aOut(inuc,5)   = nucleus%E_cl
       aOut(inuc,6)   = nucleus%e2a_cl
       aOut(inuc,7)   = nucleus%e2a_bulk
       aOut(inuc,8)   = nucleus%E_coul
       aOut(inuc,9)   = nucleus%E_surf
       aOut(inuc,10)  = nucleus%E_curv
       aOut(inuc,11)  = nucleus%E_Wig
       aOut(inuc,12)  = nucleus%E_pair
       aOut(inuc,13)  = nucleus%E_CoM
       !
       aOut(inuc,14)  = nucleus%KA_cl
       aOut(inuc,15)  = nucleus%KA_bulk
       aOut(inuc,16)  = nucleus%K_surf
       aOut(inuc,17)  = nucleus%K_coul_dir
       aOut(inuc,18)  = nucleus%E_GMR
       !
       ! flag raised =1 when pcl=0 does not converged
       if (lverb_nuc) write(*,*)'ifail = ', ifail, real(ifail)
       aOut(inuc,19)  = real(ifail)

    enddo
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb_nuc) write(*,*)" - exit nucleusCLDM_write_nuc_py"
    !
  end subroutine nucleusCLDM_write_nuc_py
  !
  ! ------------------------------------------------------------------
  ! This routine calculate the nucleus binding energy for a given A,Z
  ! ------------------------------------------------------------------
  !
  subroutine nucleusCLDM_write_nuc(fs_param_std, i_path, i_name)
    !
    implicit none
    !
!    integer, dimension(3),             intent(in)  :: i_aFsFlag
!    character (len=common_length_max), intent(in)  :: i_fs_force
    character(len=50),                 intent(in), optional :: i_path
    character(len=20),                 intent(in), optional :: i_name
    real (kind=pr), dimension(nucleusCLDM_Param_std), intent(in) :: fs_param_std
    !
    ! local variables
    !
    integer, dimension(3)              :: aFsFlag
    character (len=common_length_max)  :: fs_force
    character(len=common_length_3) :: mfModel
    character(len=common_length_3) :: pair_model
    character(len=common_length_2) :: ffgtype
    character(len=common_length_4) :: mm_type
    character(len=common_length_7) :: qyc_type
    character(len=common_length_5) :: pair_type
    character(len=common_length_3) :: pair_bcs
    integer, dimension(matterBarT0All_Param_MM)          :: mm_param
    real (kind=pr), dimension(matterBarT0All_Param_Qyc)  :: qyc_param
    real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pair_param
    !
    real (kind=pr), dimension(nucleusCLDM_Param) :: fs_param
    !
    TYPE (matterBarT0All_coef)     :: coef_meta
    TYPE (nucleusCLDM_coef)        :: coef_fs
    !
    !TYPE (nucleus_data)            :: AMEdata
    !
    integer, parameter               :: nNuc = 7
    integer, dimension(nNuc)         :: aA
    integer, dimension(nNuc)         :: aZ
    real (kind=pr), dimension(nNuc)  :: ancl
    !
    TYPE (nucleus_output)          :: nucleusOut
    !
    type (common_outfname)        :: fname
    !
    integer        :: ifail
    integer        :: inuc, i
    integer        :: minA, minZ
    real (kind=pr) :: xA, xZ, xncl
    real (kind=pr) :: prev_ncl
    real (kind=pr) :: minBE
    real (kind=pr) :: asurf
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb_nuc) write(*,*)" - enter nucleus_write_nuc"
    !
    ! Read inputs
    !
    call matterBarT0All_read_inputs(mfModel, pair_model, ffgtype, &
         & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, pair_param)
    ! 
    call nucleusCLDM_read_inputs(aFsFlag, fs_force, fs_param, asurf)
    !
    ! set up coefficients
    !
    call matterBarT0All_setup_coef(coef_meta, mfModel, pair_model, ffgtype=ffgtype, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_param, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_param)
    !
    call nucleusCLDM_setup_coef(aFsFlag, fs_param, fs_param_std, asurf,coef_fs)
    !
    ! you can use the default storage folder and name
    !
    if (present(i_path)) then
       call nucleusCLDM_setup_fname(coef_meta, fname, i_path, i_name)
       !call nucleusCLDM_setup_fname(coef_meta, coef_fs, fname, i_path, i_name)
    else
       call nucleusCLDM_setup_fname(coef_meta, fname)
       !call nucleusCLDM_setup_fname(coef_meta, coef_fs, fname)
    endif
    !
    ! 
    if (lverb_nuc) write(*,*)"   fname%full           :", fname%full
    if (lverb_nuc) write(*,*)"        Force           :", fs_force
    ! binding energy to a given nucleus
    !
    !open(71,file=adjustl(trim(fname%full)//"-Knuc-FS2fit1-SLy5-tab-sigX.tex"),status="unknown")
     open(70,file=adjustl(trim(fname%full)//"-KAplot-"//trim(fs_force)//".dat"),status="unknown")
    open(15,file=adjustl(trim(fname%full)//"-Kcoeff-"//trim(fs_force)//".dat"),status="unknown")
    ! write(70,'(a1,a40,f10.3)')"#","Binding energy"
    ! write(70,'(a6,20a14)')"# i","ncl","Acl","Zcl","E","E/A","KAnuc","E_GMR"
    ! write(70,'(a6,20a14)')"#Acl","Zcl","ncl","K_b_Blzt","K_b_MM","K_coul","K_surf","KA_cl","E_GMR"
    !
    ! set-up the nucleus to calculate
    !
    aA   = (/ 100, 106, 114, 120, 180, 200, 208/)
    aZ   = (/50, 50, 50, 50, 82,  82, 82 /)
!    aA   = (/ 12, 40, 56, 120, 18{0, 200, 208/)
 !   aZ   = (/6, 20, 26, 50, 82,  82, 82 /)
    ancl = (/0.15, 0.15, 0.15, 0.15, 0.15, 0.15, 0.15 /)
    !
    !if (lverb_nuc_nuc) write(*,'(a4,20a12)')"inuc","ncl","A","Z","Ecl","Ecl/A","KA","Kcoul","Ksurf","KA_bulk","Egmr"
    write(15,'(a2,19a10)')"#","A,","Z,","ncl,","r0cl,","rcl,","KA_nuc, ","E_GMR, ","pBulk, ","pCoul, ","pSurf "
    !if (lverb_nuc_nuc) write(15,'(a2,19a12)')"#","A,","Z,","E/A_bulk_SM"
    !
    xncl = coef_meta%mm_nep(0,1)  !ancl(inuc)   
    prev_ncl = 0.2
    do inuc = 1, nNuc   
    !do inuc = 96, 164, 2
    !do inuc = 172, 260, 2
    !xncl = 0.5*coef_meta%mm_nep(0,1)  !ancl(inuc)
    !do
       !
       xZ   = real(aZ(inuc))
       xA   = real(aA(inuc))
       !xA   = real(inuc)
       !xZ   = 82._pr !real(inuc)
       !xA   = 2.0*real(inuc)
       !xncl = 0.15 !coef_meta%mm_nep(0,1)  !ancl(inuc)
       !if(prev_ncl.lt.coef_meta%mm_nep(0,1)) xncl = prev_ncl !coef_meta%mm_nep(0,1)  !ancl(inuc)
       call nucleusCLDM_setup_nucleus(coef_meta, coef_fs, xA, xZ, xncl, nucleusOut, ifail)
       !
       prev_ncl = nucleusOut%n_cl
       !
  !     if (lverb_nuc_nuc) write(*,'(2i4,13f12.4)') int(xA),int(xZ), nucleusOut%n_cl, nucleusOut%a_surf, &
  !          & nucleusOut%E_cl, nucleusOut%e2a_cl, &
  !          & nucleusOut%KA_cl,nucleusOut%K_coul_dir,nucleusOut%K_surf, &
  !          & nucleusOut%KA_bulk, nucleusOut%E_GMR 

      if (lverb_nuc) write(*,'(2i6,20f12.4)') int(xA),int(xZ), nucleusOut%n_cl, nucleusOut%e2a_cl,nucleusOut%KA_cl
      write(15,'(2i6,20f12.4)') int(xA),int(xZ), nucleusOut%n_cl, nucleusOut%r0cl, &
		 	 & nucleusOut%rcl, nucleusOut%KA_cl, nucleusOut%E_GMR, & !
		 	 & nucleusOut%pre_bulk, nucleusOut%pre_coul, nucleusOut%pre_surf
!		 	 & (nucleusOut%n_cl-coef_meta%mm_nep(0,1))/coef_meta%mm_nep(0,1)/3.0, &!
       
      write(70,'(2i6,20f12.4)') int(xA),int(xZ), nucleusOut%n_cl, &
            & nucleusOut%KA_cl,  nucleusOut%K_tau, &
            & nucleusOut%KA_bulk, nucleusOut%K_bulk, nucleusOut%K_coul_dir, nucleusOut%K_surf,&
            & nucleusOut%Ksigmadot, nucleusOut%Ksigma2dots, nucleusOut%Ksurf_new, nucleusOut%KsurfCLDM,&
            & nucleusOut%K_surf/coef_meta%mm_nep(0,2),nucleusOut%KA_eTerm,nucleusOut%E_GMR,nucleusOut%sigma
     !

!     write(71,'(i6,a2,i6,a2,F8.3,a2,F8.2,a2,F8.1,a2,F8.1,a2,F8.1,a2,F8.1,a2,F8.1,a2,F8.1)') int(xA),'&',int(xZ), &
!           & '&',  nucleusOut%n_cl , '&', nucleusOut%e2a_cl , '&', nucleusOut%K_surf/coef_meta%mm_nep(0,2),'&',nucleusOut%KA_cl,'&',&
!           & nucleusOut%K_surf, '&',nucleusOut%K_coul_dir,  &
!           & '&',nucleusOut%E_GMR
   !  write(*,'(i6,a2,i6,a2,F8.2,a2,F8.2,a2,F8.2,a2,F8.2,a2,F8.2,a2,F8.2,a2,F8.3,a2,F8.2)') int(xA),'&',int(xZ), '&', &
   !        !& nucleusOut%a_surf, '&', nucleusOut%K_surf/coef_meta%mm_nep(0,2),'&', nucleusOut%KA_surf/nucleusOut%KA_SM,'&',nucleusOut%KA_cl,'&',&
   !        & nucleusOut%a_surf, '&', nucleusOut%K_surf/coef_meta%mm_nep(0,2),'&',nucleusOut%KA_cl,'&',&
   !        & nucleusOut%K_surf, '&',nucleusOut%K_coul_dir,  &
 
        !xncl = xncl + 0.01
       !if(xncl.gt.0.21) exit
       !
    enddo
    !
    close(70)
    close(15)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine nucleusCLDM_write_nuc
  !
  ! ======================================================
  ! ======================================================
  ! Read inputs in file or as arguments
  ! ======================================================
  ! ======================================================
  !
  !
  subroutine  nucleusCLDM_read_inputs(aFsFlag, fs_force, fs_param, asurf)
    !
    IMPLICIT None 
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    integer, dimension(3),             intent(out)  :: aFsFlag
    character (len=common_length_max), intent(out)  :: fs_force
    real (kind=pr), dimension(nucleusCLDM_Param), intent(out) :: fs_param
    real (kind=pr),  intent(out) :: asurf
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    character (len=common_length_3) :: model
    character (len=common_length_3) :: fit
    character (len=common_length_1) :: solve, eCLDM
    character (len=common_length_5) :: force
    character (len=1) :: cFS1
    character (len=4) :: cFit
    !
    namelist /nml_finiteSize/model, fit, solve, eCLDM, force
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb_nuc) write(*,*)" - enter nucleusCLDM_read_inputs"
    !
    open(11,file="inputs/nucleusCLDM.in")
       read( unit = 11, nml = nml_finiteSize )
    close(11)   
    !  define parameters for crust model within CLDM
    !
    fs_force = force
    !
    select case(model)
       !
    case("FS1")
       aFsFlag(1) = 1 
    case("FS2")
       aFsFlag(1) = 2
    case("FS3")
       aFsFlag(1) = 3 
    case("FS4")
       aFsFlag(1) = 4 
       !
    case default
       write(*,*)'In nucleusCLDM.in, "model" not well defined'
       stop
       !
    end select
    !
    select case(fit)
       !
    case("std")
       aFsFlag(2) = 0 
    case("Ett")
       aFsFlag(2) = 1
    case("E2A")
       aFsFlag(2) = 2 
       !
    case default
       write(*,*)'In nucleusCLDM.in, "fit" not well defined:',fit
       stop
       !
    end select
    !
    select case(solve)
       !
    case("y")
       aFsFlag(3) = 0 
    case("n")
       aFsFlag(3) = 1
       !
    case default
       write(*,*)'In nucleusCLDM.in, "solve" not well defined'
       stop
       !
    end select
        
    if (lverb_nuc) write(*,'(T4,a20,a10)')"Nuclear Interaction = ",fs_force
    if (lverb_nuc) write(*,'(T4,a20,i5)') "Define FS model     = ",aFsFlag(1)
    if (lverb_nuc) write(*,'(T4,a20,i5)') "Define fit          = ",aFsFlag(2)
    if (lverb_nuc) write(*,'(T4,a20,i5)') "Define solve        = ",aFsFlag(3)
    !
    write(cFS1,'(i1)') aFsFlag(1)
    !
    if(aFsFlag(2).eq.0) write(cFit,'(a3)')"std"  
    if(aFsFlag(2).eq.1) write(cFit,'(a4)')"Etot"
    if(aFsFlag(2).eq.2) write(cFit,'(a3)')"E2A"  
    !
    
    select case(eCLDM)
    !
    case("y")
       open(10,file="inputs/FSparameters/paramFit"//trim(cFit)//"-"//trim(fs_force)//"-FS"//trim(cFS1)//".in")
			! here you shall first check that the file exists, otherwise reply that there is no file
			read(10,*)
			read(10,*)asurf
	   close(10)
    case("n")
	   !	
       asurf = 0.0_pr
       !
    case default
       write(*,*)'In nucleusCLDM.in, "eCLDM" not well defined'
       stop     
    end select
    ! read fitted parameters
    !
    if(aFsFlag(2).ne.0)then
       !
       open(11,file="inputs/FSparameters/paramFit"//trim(cFit)//"-"//trim(fs_force)//"-FS"//trim(cFS1)//".in")
			! here you shall first check that the file exists, otherwise reply that there is no file
			read(11,*)fs_param(:)
			!
       close(11)
       !
    elseif(aFsFlag(2).eq.0)then
       !
       fs_param(:) = 1.0_pr
       !
    else
       !
       write(*,*)'Error in input. fit = ',aFsFlag(2)
       write(*,*)'Possible answers are: fit = 0, 1 or 2'
       write(*,*)'Stop.'
       stop
       !
    endif
    !
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine nucleusCLDM_read_inputs
  !
  !
  subroutine nucleusCLDM_setup_fname(i_coef_meta, o_fname, i_path, i_name)
  !subroutine nucleusCLDM_setup_fname(i_coef_meta, i_coef_fs, o_fname, i_path, i_name)
    !
    use version;
    !
    implicit none
    !
    ! input variables
    TYPE (matterBarT0All_coef),  intent(in)           :: i_coef_meta
    !TYPE (nucleusCLDM_coef),      intent(in)           :: i_coef_fs
    character(len=50),           intent(in), optional :: i_path
    character(len=20),           intent(in), optional :: i_name
    ! output variables
    type (common_outfname),  intent(out) :: o_fname
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb_nuc) write(*,*)" - enter nucleusCLDM_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/nucleusCLDM/"
    endif
    !
    if (lverb_nuc) write(*,*)"   fname_path:",trim(o_fname%path),"."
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
       if (trim(adjustl(i_coef_meta%pair_model)).eq."no_".or.trim(adjustl(i_coef_meta%pair_model)).eq."NO_") then
          write(o_fname%name,*)trim(adjustl(i_coef_meta%mm_type))
       elseif (trim(adjustl(i_coef_meta%mfModel)).eq."no_".or.trim(adjustl(i_coef_meta%mfModel)).eq."NO_") then
          write(o_fname%name,*)trim(adjustl(i_coef_meta%pair_type)),"-",trim(adjustl(i_coef_meta%pair_bcs))
       else
          write(o_fname%name,*)trim(adjustl(i_coef_meta%mm_type)),"-",trim(adjustl(i_coef_meta%pair_type)),"-",trim(adjustl(i_coef_meta%pair_bcs))
       endif
    endif
    !
    if (lverb_nuc) write(*,*)"   fname_name:",adjustl(trim(o_fname%name)),"."
    !
    write(o_fname%full,*)trim(adjustl(o_fname%path))//trim(adjustl(o_fname%name))
    !
    if (lverb_nuc) write(*,*)"   fname_full:",trim(o_fname%full),"."
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb_nuc) write(*,*)" - exit nucleusCLDM_setup_fname"
    !
  end subroutine nucleusCLDM_setup_fname
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  !
end module nucleusCLDMIo
