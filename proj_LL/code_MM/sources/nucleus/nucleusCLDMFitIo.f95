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
module nucleusCLDMFitIo
  !
  use acc; use cst;  use commType;
  use matterBarT0AllCoef;
  use matterBarT0AllIo;
  use matterBarT0AllType;
  !use nucleusAMECore;
  use nucleusCLDMCoef;
  use nucleusCLDMCore;
  use nucleusCLDMFitCore
  use nucleusType
  use nucleusCLDMIo
  !
  implicit none
  !
  public &
       & nucleusCLDMFit_setup_coef_FS_py, &
       & nucleusCLDMFit_setup_coef_FS, &
       & nucleusCLDMFit_setup_coef_aSurf_py, &
       & nucleusCLDMFit_setup_coef_aSurf
  !
  private &
       & nucleusCLDMFit_write_FSfile, &
       & nucleusCLDMFit_write_aSurfFile
  !
contains
  !
  ! *************************************************************
  ! *************************************************************
  !                     PUBLIC SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  subroutine nucleusCLDMFit_setup_coef_FS_py(mfModel, ffgtype, mm_type, mm_paramR, &
       & qyc_type, qyc_paramR, pair_model, pair_type, pair_bcs, pair_paramR, &
       & remove_oems, aFsFlag, fs_param, fs_param_std, aSurf, nGsNucData, aGsNucData, &
       fs_paramOut, chiOut, stepOut)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_1),             intent(in)  :: remove_oems
    character(len=common_length_3),             intent(in)  :: mfModel
    character(len=common_length_2),             intent(in)  :: ffgtype
    character(len=common_length_4),             intent(in)  :: mm_type
    character(len=common_length_7),             intent(in)  :: qyc_type
    real (kind=pr), dimension(matterBarT0All_Param_MM),   intent(in) :: mm_paramR
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(in) :: qyc_paramR
    character(len=common_length_3),             intent(in) :: pair_model
    character(len=common_length_5),             intent(in) :: pair_type
    character(len=common_length_3),             intent(in) :: pair_bcs
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(in) :: pair_paramR
    !
    integer,        dimension(3) ,                intent(in)  :: aFsFlag
    real (kind=pr), dimension(nucleusCLDM_Param), intent(in)  :: fs_param
    real (kind=pr),                               intent(in)  :: aSurf
    real (kind=pr), dimension(nucleusCLDM_Param_std), intent(in) :: fs_param_std
    !
    integer,                                      intent(in)  :: nGsNucData
    real (kind=pr), dimension(4,nucleus_ndata),   intent(in)  :: aGsNucData
    !
    ! output variables
    !
    real (kind=pr), dimension(nucleusCLDM_Param), intent(out)  :: fs_paramOut
    real (kind=pr), dimension(nucleusCLDM_Param), intent(out)  :: stepOut
    real (kind=pr), dimension(3),                 intent(out)  :: chiOut
    !
    ! local variables
    !

    integer                                      :: nvarFit
    integer                                      :: i
    TYPE (nucleus_data)                          :: GsNucData
    !
    integer, dimension(matterBarT0All_Param_MM)  :: mm_param
    !integer, dimension(matterBarT0All_Param_Qyc) :: qyc_param
    TYPE (matterBarT0All_coef)                   :: coef_meta
    TYPE (nucleusCLDM_coef)                      :: coef_fs
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter nucleusCLDMFit_setup_coefFS_py"
    !
    call matterBarT0All_convert_MM(mm_paramR, mm_param)
    !mm_param(:) = int( mm_eparamR(:) )
    !qyc_param(:) = int( qyc_paramR(:) )
    !
    ! set up coefficients
    !
    !coef_meta:
    !
    call matterBarT0All_setup_coef(coef_meta, mfModel, pair_model, ffgtype=ffgtype, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_paramR, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_paramR)
    !
    ! coef_fs:
    !
    call nucleusCLDM_setup_coef(aFsFlag, fs_param, fs_param_std, aSurf, coef_fs)
    !
    ! create mass table from the array aGsNucData as a typed object GsNucData%
    !
    GsNucData%nMax = nGsNucData
    do i = 1, nGsNucData
        GsNucData%A(i)   = aGsNucData(1,i)
        GsNucData%Z(i)   = aGsNucData(2,i)
        GsNucData%BE(i)  = aGsNucData(3,i)
        GsNucData%dBE(i) = aGsNucData(4,i)
    enddo
    !
    ! fit FS parameters to the nuclear masses:
    !
    if (remove_oems.eq.'y') then
       nvarFit = coef_fs%nvar + 2 
       coef_fs%doModel5  = 1
    else
       nvarFit = coef_fs%nvar
    endif
    !
    if (lverb_fit) write(*,*)" cof_nvar = ", coef_fs%nvar
    if (lverb_fit) write(*,*)"  nvarFit = ",nvarFit
    !
    call nucleusCLDMFit_fit_GN(remove_oems, nvarFit, coef_meta, coef_fs, GsNucData, fs_paramOut, chiOut, stepOut)
    !   
    ! ======================================================
    ! End routine
    ! ======================================================
    !

    if (lverb) write(*,*)" - Exit nucleusCLDMFit_setup_coefFS_py"
    !
  end subroutine nucleusCLDMFit_setup_coef_FS_py
  !
  ! ------------------------------------------------------------------
  ! This routine calculate the nucleus binding energy for a given A,Z
  ! ------------------------------------------------------------------
  !
  subroutine nucleusCLDMFit_setup_coef_FS(remove_oems, fs_param_std,i_path, i_name)
    !
    implicit none
    !
    character(len=common_length_1) ,intent(in)          :: remove_oems

    character(len=50),                 intent(in), optional :: i_path
    character(len=20),                 intent(in), optional :: i_name
    real (kind=pr), dimension(nucleusCLDM_Param_std), intent(in)  :: fs_param_std
    !
    ! local variables
    !
    integer, dimension(3)               :: aFsFlag
    character (len=common_length_max)   :: fs_force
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
    real (kind=pr), dimension(nucleusCLDM_Param) :: stepOut
    real (kind=pr), dimension(3)                 :: chiOut
    !
    TYPE (matterBarT0All_coef)     :: coef_meta
    TYPE (nucleusCLDM_coef)        :: coef_fs
    !
    TYPE (nucleus_data)            :: GsNucData
    real (kind=pr)                 :: aSurf
    integer                        :: nvarFit
    !
    type (common_outfname)         :: fname
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb_nuc) write(*,*)" - enter nucleusCLDMFit_setup_coefFS"
    !
    ! Read inputs
    !
    call matterBarT0All_read_inputs(mfModel, pair_model, ffgtype, &
         & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, pair_param)
    !
    call nucleusCLDM_read_inputs(aFsFlag, fs_force, fs_param,aSurf)
    !
    call nucleusCLDMFit_read_inputs(fs_param, aSurf)
    !
    ! set up coefficients
    !
    call matterBarT0All_setup_coef(coef_meta, mfModel, pair_model, ffgtype=ffgtype, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_param, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_param)
    !
    call nucleusCLDM_setup_coef(aFsFlag, fs_param, fs_param_std, aSurf, coef_fs)
    !
    ! read mass table
    !
    call nucleusCLDMFit_setup_data(GsNucData)
    !
    ! you can use the default storage folder and name
    !
    if (present(i_path)) then
       call nucleusCLDMFit_setup_fname(coef_meta, fname, i_path, i_name)
       !call nucleusCLDMFit_setup_fname(coef_meta, coef_fs, fname, i_path, i_name)
    else
       call nucleusCLDMFit_setup_fname(coef_meta, fname)
       !call nucleusCLDMFit_setup_fname(coef_meta, coef_fs, fname)
    endif
    !
    ! fit to the nuclear masses
    !
    if (remove_oems.eq.'y') then
       nvarFit = coef_fs%nvar + 2
       coef_fs%doModel5  = 1
    else
       nvarFit = coef_fs%nvar
    endif
    !
    call nucleusCLDMFit_fit_GN(remove_oems, nvarFit, coef_meta, coef_fs, GsNucData, fs_param, chiOut, stepOut)
    !
    ! write new coefficients into file
    !
    call nucleusCLDMFit_write_FSfile(coef_fs, fs_force, fname, fs_param)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine nucleusCLDMFit_setup_coef_FS
  !
  ! ------------------------------------------------------------------
  ! This routine calculate the a_surf parameter to sigma_surf(Icl,xcl)
  ! ------------------------------------------------------------------
  !
  subroutine nucleusCLDMFit_setup_coef_aSurf_py(mfModel, ffgtype, mm_type, mm_paramR, &
       & qyc_type, qyc_paramR, pair_model, pair_type, pair_bcs, pair_paramR, &
       & aFsFlag, fs_param, fs_param_std, aSurf, aKANucData, aSurfOut)
    !
    implicit none
    !
    character(len=common_length_3),             intent(in)  :: mfModel
    character(len=common_length_2),             intent(in)  :: ffgtype
    character(len=common_length_4),             intent(in)  :: mm_type
    character(len=common_length_7),             intent(in)  :: qyc_type
    real (kind=pr), dimension(matterBarT0All_Param_MM),   intent(in) :: mm_paramR
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(in) :: qyc_paramR
    character(len=common_length_3),             intent(in)  :: pair_model
    character(len=common_length_5),             intent(in)  :: pair_type
    character(len=common_length_3),             intent(in)  :: pair_bcs
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(in) :: pair_paramR
    !
    real (kind=pr), dimension(nucleusCLDM_Param), intent(in)  :: fs_param
    integer,        dimension(3) ,                intent(in)  :: aFsFlag
    !
    real (kind=pr),                               intent(in)  :: aSurf
    real (kind=pr), dimension(4),                 intent(in)  :: aKANucData
    real (kind=pr), dimension(nucleusCLDM_Param_std), intent(in)  :: fs_param_std
    !
    ! output variables
    !
    real (kind=pr), dimension(1),                 intent(out) :: aSurfOut
    !
    ! local variables
    !
    integer    :: ifail
    integer, dimension(matterBarT0All_Param_MM)          :: mm_param
    !integer, dimension(matterBarT0All_Param_Qyc)         :: qyc_param
    real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pair_param
    real (kind=pr)                                       :: chiE
    real (kind=pr)                                       :: surfOut
    !
    TYPE (nucleus_data)                                  :: GsNucData
    !
    TYPE (matterBarT0All_coef)      :: coef_meta
    TYPE (nucleusCLDM_coef)         :: coef_fs
    !
    type (common_outfname)          :: fname
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb_nuc) write(*,*)" - enter nucleusCLDMFit_setup_coef_aSurf"
    !
    call matterBarT0All_convert_MM(mm_paramR, mm_param)
    !mm_param(:) = int( mm_eparamR(:) )
    !qyc_param(:) = int( qyc_paramR(:) )
    !
    ! set up coefficients
    !
    ! coef_meta:
    !
    call matterBarT0All_setup_coef(coef_meta, mfModel, pair_model, ffgtype=ffgtype, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_paramR, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_param)
    !
    ! coef_fs:
    !
    call nucleusCLDM_setup_coef(aFsFlag, fs_param, fs_param_std, asurf, coef_fs)
    !
    ! fit to the K_A given by the CHF microscopic approach
    !
    call nucleusCLDMFit_fit_aSurf(coef_meta, coef_fs, aKANucData, surfOut, ifail)
    !
    aSurfOut(1) = surfOut
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb_nuc) write(*,*)" - exit nucleusCLDMFit_setup_coef_aSurf"
    !
  end subroutine nucleusCLDMFit_setup_coef_aSurf_py
  !
  ! ------------------------------------------------------------------
  ! This routine calculate the a_surf parameter to sigma_surf(Icl,xcl)
  ! ------------------------------------------------------------------
  !
  subroutine nucleusCLDMFit_setup_coef_aSurf(fs_param_std, i_path, i_name)
    !
    implicit none
    !
    character(len=50),                 intent(in), optional :: i_path
    character(len=20),                 intent(in), optional :: i_name
    real (kind=pr), dimension(nucleusCLDM_Param_std), intent(in)  :: fs_param_std
    !
    ! local variables
    !
    integer    :: ifail
    integer, dimension(3)			  :: aFsFlag
    character (len=common_length_max) :: fs_force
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
    TYPE (matterBarT0All_coef)       :: coef_meta
    TYPE (nucleusCLDM_coef)          :: coef_fs
    !
    real (kind=pr)                   :: asurf
    real (kind=pr)                   :: asurffit
    real (kind=pr), dimension(4)     :: aKANucData
    !
    real (kind=pr)                   :: chiE
    !
    type (common_outfname)           :: fname
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter nucleusCLDMFit_setup_aSurf"
    !
    ! Read inputs
    !
    call matterBarT0All_read_inputs(mfModel, pair_model, ffgtype, &
         & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, pair_param)
    !
    call nucleusCLDM_read_inputs(aFsFlag, fs_force, fs_param, asurf)
    !
    call nucleusCLDMFit_read_inputs(fs_param, aSurf)
    !
    ! set up coefficients
    !
    call matterBarT0All_setup_coef(coef_meta, mfModel, pair_model, ffgtype=ffgtype, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_param, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_param)
    !
    call nucleusCLDM_setup_coef(aFsFlag, fs_param, fs_param_std, asurf, coef_fs)
    !
    !
    ! you can use the default storage folder and name
    !
    if (present(i_path)) then
       call nucleusCLDMFit_setup_fname(coef_meta, fname, i_path, i_name)
       !call nucleusCLDMFit_setup_fname(coef_meta, coef_fs, fname, i_path, i_name)
    else
       call nucleusCLDMFit_setup_fname(coef_meta, fname)
       !call nucleusCLDMFit_setup_fname(coef_meta, coef_fs, fname)
    endif
    !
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
    if (lverb_nuc) write(*,*)' nucleus of reference to asurf fit'
    if (lverb_nuc) write(*,*)'A       = aKANucData(1) =',aKANucData(1)
    if (lverb_nuc) write(*,*)'Z       = aKANucData(2) =',aKANucData(2)
    if (lverb_nuc) write(*,*)'nclInit = aKANucData(3) =',aKANucData(3)
    if (lverb_nuc) write(*,*)'KA_ref  = aKANucData(4) =',aKANucData(4)
    ! fit to the nuclear masses
    !
    call nucleusCLDMFit_fit_aSurf(coef_meta, coef_fs, aKANucData, aSurfFit, ifail)
    !
    ! write new aSurf into file
    !
    call nucleusCLDMFit_write_aSurfFile(coef_fs, fs_force, fname, aSurfFit)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine nucleusCLDMFit_setup_coef_aSurf
  !
  !
  ! -------------------------------------------------------------
  ! This routine calculate the meta-model EoS for densities given
  ! in aDen.
  ! -------------------------------------------------------------
  !
  !
  subroutine  nucleusCLDMFit_read_inputs(fs_param, asurf)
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
    real (kind=pr), dimension(nucleusCLDM_Param), intent(out) :: fs_param
    real (kind=pr),  intent(out) :: asurf
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    character (len=common_length_3) :: model
    character (len=common_length_3) :: fit
    character (len=common_length_1) :: solve,eCLDM
    character (len=common_length_5) :: force
    character (len=1) :: cFS1
    character (len=4) :: cFit
    !
    namelist /nml_finiteSize/model, fit, solve, eCLDM, force
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb_nuc) write(*,*)" - enter nucleusCLDMFit_read_inputs"
    !
    !
    open(11,file="inputs/nucleusCLDM.in")
    read( unit = 11, nml = nml_finiteSize )
    close(11)   

    select case(eCLDM)
       !
    case("y")
       !	
       asurf = -19.0_pr
       !
    case("n")
       !	
       asurf = 0.0_pr
       !
    case default
       write(*,*)'In nucleusCLDM.in, "eCLDM" not well defined'
       stop     
    end select
    !
    ! Initialize fitted parameters to = 1 before the fit
    !
    fs_param(:) = 1.0_pr
    !
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine nucleusCLDMFit_read_inputs
  !
  !subroutine nucleusCLDMFit_setup_fname(i_coef_meta, i_coef_fs, o_fname, i_path, i_name)
  subroutine nucleusCLDMFit_setup_fname(i_coef_meta, o_fname, i_path, i_name)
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
    if (lverb) write(*,*)" - enter nucleusCLDMFit_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/nucleusCLDMFit/"
    endif
    !
    if (lverb) write(*,*)"   fname_path:",trim(o_fname%path),"."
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
    if (lverb) write(*,*)"   fname_name:",adjustl(trim(o_fname%name)),"."
    !
    write(o_fname%full,*)trim(adjustl(o_fname%path))//trim(adjustl(o_fname%name))
    !
    if (lverb) write(*,*)"   fname_full:",trim(o_fname%full),"."
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - exit nucleusCLDMFit_setup_fname"
    !
  end subroutine nucleusCLDMFit_setup_fname
  !
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  !
  ! ======================================================
  subroutine nucleusCLDMFit_write_FSfile(coef_fs, fs_force, fname, fs_param)
    !
    implicit none
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    TYPE (nucleusCLDM_coef),                      intent(in)  :: coef_fs
    character (len=common_length_max),            intent(in)  :: fs_force
    type (common_outfname),                       intent(in)  :: fname
    real (kind=pr), dimension(nucleusCLDM_Param), intent(in)  :: fs_param
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    character (len=1)                :: cFS
    character (len=5)                :: cEP 
    character (len=4)                :: cFit
    !
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb_nuc) write(*,*)" Enter nucleusCLDMFit_write_FSfile"
    !
    ! define character to name output
    !
    write(cFS,'(i1)')  coef_fs%par_model
    write(cEP,'(a5)')  fs_force
    if (lverb) then
       if (coef_fs%par_fit.eq.1) write(cFit,'(a4)')"Etot"
       if (coef_fs%par_fit.eq.2) write(cFit,'(a3)')"E2A"
    endif
    !
    if (lverb_nuc) write(*,*)"   fname%full           :", fname%full
    if (lverb_nuc) write(*,*)"        Force           :", cEP
    if (lverb_nuc) write(*,*)"        model  FS       :", cFS
    if (lverb_nuc) write(*,*)"        fit             :", cFit
    if (lverb_nuc) write(*,*)"        fs_param(:)     :", fs_param(:)
    !
    open(unit=16,file=adjustl(trim(fname%full))//"-paramFit"//trim(cFit)//"-"//trim(cEP)//"-FS"//trim(cFS)//".dat",status="unknown")
    write(16,'(10F10.5)')fs_param(:)
    close(16)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb_nuc) write(*,*)" Exit nucleusCLDMFit_write_FSfile"
    !
  end subroutine nucleusCLDMFit_write_FSfile
  !
  !
  subroutine nucleusCLDMFit_write_aSurfFile(coef_fs, fs_force, fname, aSurfFit)
    !
    implicit none
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    TYPE (nucleusCLDM_coef),              intent(in)  :: coef_fs
    character (len=common_length_max),    intent(in)  :: fs_force
    type (common_outfname),               intent(in)  :: fname
    real (kind=pr),                       intent(in)  :: aSurfFit
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    character (len=1)                :: cFS
    character (len=5)                :: cEP 
    character (len=4)                :: cFit
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb_nuc) write(*,*)" - enter nucleusCLDMFit_write_aSurfFile"
    !
    ! define character to name output
    !
    write(cFS,'(i1)')  coef_fs%par_model
    write(cEP,'(a5)')  fs_force
    if (lverb_nuc) then
       if (coef_fs%par_fit.eq.1) write(cFit,'(a4)')"Etot"
       if (coef_fs%par_fit.eq.2) write(cFit,'(a3)')"E2A"
    endif
    !
    if (lverb_nuc) write(*,*)"        Force           :", cEP
    !
    open(unit=16,file=adjustl(trim(fname%full))//"-aSurfFit-"//trim(cFit)//"-"//trim(cEP)//"-FS"//trim(cFS)//".dat",status="unknown")
    write(16,*)'# aSurf fitted to HF calculations with the : ',cEP,'nuclear force'
    write(16,'(10F10.2)')aSurfFit
    close(16)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb_nuc) write(*,*)" - exit nucleusCLDMFit_write_aSurfFile"
    !
  end subroutine nucleusCLDMFit_write_aSurfFile
  !
  !
end module NucleusCLDMFitIo
