!
! =============================================================
!
!                        MODULE crustIo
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
module crustIo
  !
  use acc; use cst; use commType;
  !use matterBarT0AllCoef;
  use matterBarT0AllIo;
  use matterBarT0AllType;
  use matterTotT0Type;
  use matterTotT0Coef;
  use matterTotT0Io;
  use crustCore;
  use nucleusCLDMCoef;
  use nucleusType
  !
  implicit none
  !
  public &
       crust_write_nsEOS_ipy, &
       crust_write_nsEOS_py, &
       crust_write_nsEOS, &
       crust_read_inputs
  !       crust_setup_fname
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
  subroutine crust_write_nsEOS_ipy(ns_massRef, imfmodel, iffgtype, immtype, &
       & mm_paramR, iqyctype, qyc_paramR, ipairmodel, ipairtype, ipairbcs, &
       & pair_paramR, ifmuon, ifneutrino, ifbnuc, ifblep, ns_param, aInit, &
       & flags_ns, fs_std_param,aCoefFS, ns_ioutFileFormat, nDen, nBVec, aOut, aPT)
    !  subroutine crust_write_nsEOS_py(ns_massRef, mf_model, ffgtype, mm_type, &
    !       & mm_eparamR, qyc_type, qyc_eparamR, pair_model, pair_type, pair_bcs, &
    !       & pair_eparamR, fmuon, fneutrino, fbnuc, fblep, ns_param, force, aInit, &
    !       & flags_ns, nBVec, nDen, aCoefFS,ns_outFileFormat, aOut, PT)
    !
    implicit none
    !
    ! input variables
    !
    !character(len=50):: i_path ! should we add the path for NS as well?
    !character(len=20) :: i_name
    !
    !character(len=common_length_max),             intent(in)  :: mf_model
    !character(len=common_length_2),             intent(in)  :: ffgtype
    !character(len=common_length_max),             intent(in)  :: mm_type
    !character(len=common_length_max),             intent(in)  :: qyc_type
    integer,                                            intent(in)  :: imfmodel, iffgtype, immtype, iqyctype
    real (kind=pr), dimension(matterBarT0All_Param_MM),   intent(in)  :: mm_paramR
    !    integer, dimension(matterBarT0All_Param_MM), intent(in)  :: mm_eparam
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(in)  :: qyc_paramR
    !    integer, dimension(matterBarT0All_Param_Qyc) :: qyc_eparam
    !character(len=common_length_max),             intent(in)  :: pair_model
    !character(len=common_length_max),             intent(in)  :: pair_type
    !character(len=common_length_max),             intent(in)  :: pair_bcs
    integer,                                            intent(in)  :: ipairmodel, ipairtype, ipairbcs    
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(in)  :: pair_paramR
    !character(len=common_length_1),             intent(in)  :: fmuon
    !character(len=common_length_1),             intent(in)  :: fneutrino
    !character(len=common_length_1),             intent(in)  :: fbnuc
    !character(len=common_length_1),             intent(in)  :: fblep
    integer,                                            intent(in)  :: ifmuon, ifneutrino, ifbnuc, ifblep
    !
    real (kind=pr), dimension(nucleusCLDM_Param_std),intent(in) :: fs_std_param

    integer,        dimension(3) ,                        intent(in)  :: ns_param
    !character (len=common_length_max),                    intent(in)  :: force
    real (kind=pr), dimension(4),                         intent(in)  :: aInit
    integer, dimension(2),                                intent(in)  :: flags_ns
    !
    real (kind=pr), dimension(nucleusCLDM_Param) ,        intent(in)  :: aCoefFS
    real (kind=pr), dimension(3) ,                        intent(in)  :: ns_massRef
    !character (len=1), dimension(4),                      intent(in)  :: ns_outFileFormat
    integer, dimension(4),                                intent(in)  :: ns_ioutFileFormat
    !
    integer,                                              intent(in)  :: nDen
    real (kind=pr), dimension(nDen),                      intent(in)  :: nBVec
    !
    ! output variables
    !
    real (kind=pr), dimension(nDen,22),                  intent(out) :: aOut
    real (kind=pr), dimension(9),                        intent(out) :: aPT
    !
    ! local variables
    !
    character(len=common_length_3)        :: mfModel
    character(len=common_length_2)        :: ffgtype
    character(len=common_length_4)        :: mm_type
    character(len=common_length_7)        :: qyc_type
    character(len=common_length_3)        :: pair_model
    character(len=common_length_5)        :: pair_type
    character(len=common_length_3)        :: pair_bcs
    character(len=common_length_1)          :: fmuon, fneutrino, fbnuc, fblep
    integer, dimension(matterBarT0All_Param_MM)  :: mm_param
    integer, dimension(matterBarT0All_Param_Qyc) :: qyc_param
    !
    character (len=1), dimension(4)   :: ns_outFileFormat
    character (len=common_length_max) :: force
    !
    TYPE (matterBarT0All_coef)     :: coefbar
    TYPE (matterLepT0_coef)        :: coeflep
    TYPE (nucleusCLDM_coef)        :: coef_fs
    TYPE (nucleus_output)          :: nucleus
    !
    TYPE (crust_UnifiedEoS)  :: uMEosBeta, uMEosUM
    type (common_outfname)         :: fname
    !
    integer                        :: i_ns
    real (kind=pr)                 :: xA, xZ, xncl
    !
    real (kind=pr)                 :: asurf

    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter crust_write_nsEOS_py"
    ! 
    call matterBarT0All_convert_MM(mm_paramR, mm_param)
    !mm_param(:) = int( mm_paramR(:) )
    qyc_param(:) = int( qyc_paramR(:) )
    !
    ! set up parameters
    !
    if (imfmodel.eq.1) mfModel = "FFG"
    if (imfmodel.eq.2) mfModel = "MM_"
    if (imfmodel.eq.3) mfModel = "QYC"
    if (imfmodel.eq.4) mfModel = "SKY"
    if (imfmodel.eq.5) mfModel = "HEB"
    !
    if (iffgtype.eq.0) ffgtype = "NR"
    if (iffgtype.eq.1) ffgtype = "RL"
    if (iffgtype.eq.2) ffgtype = "UR"
    !
    if (immtype.eq.0) mm_type = "MMPO"
    if (immtype.eq.1) mm_type = "MMNR"
    if (immtype.eq.2) mm_type = "MMRL"
    !
    if (iqyctype.eq.1) qyc_type = "QYCSM__"
    if (iqyctype.eq.2) qyc_type = "QYCNM__"
    if (iqyctype.eq.3) qyc_type = "QYCIS__"
    if (iqyctype.eq.4) qyc_type = "QYCNCIS"
    if (iqyctype.eq.5) qyc_type = "QYCCIS_"
    !
    if (ipairmodel.eq.0) pair_model = "no_"
    if (ipairmodel.eq.1) pair_model = "fit"
    !
    if (ipairtype.eq.1) pair_type = "pair1"
    if (ipairtype.eq.2) pair_type = "pair2"
    !
    if (ipairbcs.eq.1) pair_bcs = "BCS"
    if (ipairbcs.eq.2) pair_bcs = "POL"
    !
    if (ifmuon.eq.0) fmuon = "n"
    if (ifmuon.eq.1) fmuon = "y"
    if (ifneutrino.eq.0) fneutrino = "n"
    if (ifneutrino.eq.1) fneutrino = "y"
    if (ifbnuc.eq.0) fbnuc = "n"
    if (ifbnuc.eq.1) fbnuc = "y"
    if (ifblep.eq.0) fblep = "n"
    if (ifblep.eq.1) fblep = "y"
    !
    force = "new"
    !
    if (ns_ioutFileFormat(1).eq.0) ns_outFileFormat(1) = "n"
    if (ns_ioutFileFormat(1).eq.1) ns_outFileFormat(1) = "y"
    if (ns_ioutFileFormat(2).eq.0) ns_outFileFormat(2) = "n"
    if (ns_ioutFileFormat(2).eq.1) ns_outFileFormat(2) = "y"
    if (ns_ioutFileFormat(3).eq.0) ns_outFileFormat(3) = "n"
    if (ns_ioutFileFormat(3).eq.1) ns_outFileFormat(3) = "y"
    if (ns_ioutFileFormat(4).eq.0) ns_outFileFormat(4) = "n"
    if (ns_ioutFileFormat(4).eq.1) ns_outFileFormat(4) = "y"
    !
    ! set up coefficients
    !
    call matterTotT0_setup_coef(coefbar, coeflep, mfmodel, pair_model, ffg_type=ffgtype, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_paramR, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_paramR)
    !call matterLepT0_setup_coef(coeflep)
    !
    !call crust_read_inputs(ns_param, force, aCoefFS, aInit,flags_ns)   
    call nucleusCLDM_setup_coef(ns_param, aCoefFS,fs_std_param,asurf, coef_fs)
    !
    ! you can use the default storage folder and name
    ! this routine is needed for the output names in : Lorene, tov, compose,...
    !if (present(i_path)) then
    !  call crust_setup_fname(coef_meta, fname,ns_param, force, i_path, i_name)
    !call crust_setup_fname(coef_meta, coef_fs, fname, i_path, i_name)
    !else
    call crust_setup_fname(coefbar, fname,ns_param, force)
    !call crust_setup_fname(coef_meta, coef_fs, fname)
    !endif
    ! -------------------------------------
    !  Compute Crust & Core Unified EOS
    ! -------------------------------------
    !
    call crust_compute_nseos(ns_massRef, coefbar, fmuon, fneutrino, &
         & fbnuc, fblep, coeflep, coef_fs, aInit, flags_ns, nBVec, nDen, &
         & uMEosUM, uMEosBeta)
    !
    do i_ns = 1, nDen
       !
       ! write output array aOut
       !
       ! save eos
       aOut(i_ns,1) =   uMEosBeta%eos(1,i_ns)   ! nb (fm-3)
       aOut(i_ns,2) =   uMEosBeta%eos(2,i_ns)   ! rho(g/cm3)
       aOut(i_ns,3) =   uMEosBeta%eos(3,i_ns)   ! p (dyn/cm2)
       aOut(i_ns,4) =   uMEosBeta%eos(4,i_ns)   ! sound speed: vsc^2 = dPress/dRho
       aOut(i_ns,5) =   uMEosBeta%eos(5,i_ns)   ! enthalpy (MeV)
       !
       ! save crust
       aOut(i_ns,6)  =   uMEosBeta%crust(1,i_ns)    ! Acl
       aOut(i_ns,7)  =   uMEosBeta%crust(2,i_ns)    ! ncl (fm-3)
       aOut(i_ns,8)  =   uMEosBeta%crust(3,i_ns)    ! Ye
       aOut(i_ns,9)  =   uMEosBeta%crust(4,i_ns)    ! n_gas (fm-3)
       aOut(i_ns,10) =   uMEosBeta%crust(5,i_ns)    ! Zcl
       aOut(i_ns,11) =   uMEosBeta%crust(6,i_ns)    ! Icl
       aOut(i_ns,12) =   uMEosBeta%crust(7,i_ns)    ! e2a_crust (MeV)
       aOut(i_ns,13) =   uMEosBeta%crust(8,i_ns)    ! e2a_cl (MeV)
       aOut(i_ns,14) =   uMEosBeta%crust(9,i_ns)    ! e2a_bulk_cl (MeV)
       aOut(i_ns,15) =   uMEosBeta%crust(10,i_ns)   ! e2a_coul (MeV)
       aOut(i_ns,16) =   uMEosBeta%crust(11,i_ns)   ! e2a_surf (MeV)
       aOut(i_ns,17) =   uMEosBeta%crust(12,i_ns)   ! e2a_curv (MeV)
       aOut(i_ns,18) =   uMEosBeta%crust(13,i_ns)   ! e2a_gas (MeV)
       aOut(i_ns,19) =   uMEosBeta%crust(14,i_ns)   ! V_WS   (fm^3)
       !
       aOut(i_ns,20) =   uMEosBeta%crust(15,i_ns)   ! mu_n_cl (MeV)
       aOut(i_ns,21) =   uMEosBeta%crust(16,i_ns)   ! mu_p_cl (MeV)
       aOut(i_ns,22) =   uMEosBeta%crust(17,i_ns)   ! volume fraction: u=Vcl/Vcell
       !
       ! save phase transition quantities
       aPT(1) = uMEosBeta%nb_drip
       aPT(2) = uMEosBeta%nb_cc
       aPT(3) = uMEosBeta%nb_max
       aPT(4) = uMEosBeta%rho_drip
       aPT(5) = uMEosBeta%rho_cc
       aPT(6) = uMEosBeta%rho_max
       aPT(7) = real(uMEosBeta%i_drip)
       aPT(8) = real(uMEosBeta%i_cc)
       aPT(9) = real(uMEosBeta%ndata)
       !
    enddo
    !
    ! -------------------------------------
    !    Write EoS file in Lorene format
    ! -------------------------------------
    !
    if (ns_outFileFormat(1).eq.'y') &
         & call crust_write_EOS_Lorene(ns_param, fname, force, ns_massRef, uMEosBeta)
    !
    ! -------------------------------------
    !    Write EoS file in stellar Collapse format
    ! -------------------------------------
    !
    if (ns_outFileFormat(2).eq.'y') &
         & call crust_write_EOS_Omni_stellarColapse(uMEosBeta)
    !
    ! -------------------------------------
    !    Write EoS file in CompOSE format
    ! -------------------------------------
    !
    if (ns_outFileFormat(3).eq.'y') &
         & call crust_write_EOS_Compose(ns_param, fname, force, uMEosBeta)
    !
    ! -------------------------------------
    !    Write EoS file in the TOV-SOLVER format
    ! -------------------------------------
    !
    if (ns_outFileFormat(4).eq.'y') &
         & call crust_write_EOS_tovSolver(ns_param, fname, force, ns_massRef, uMEosBeta)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine crust_write_nsEOS_ipy
  !
  !
  subroutine crust_write_nsEOS_py(ns_massRef, mfModel, ffgType, mmType, &
       & mmParamR, qycType, qycParamR, pairModel, pairType, pairBcs, &
       & pairParamR, fmuon, fneutrino, fbnuc, fblep, ns_param, aInit, &
       & flags_ns, fs_std_param,aCoefFS, ns_outFileFormat, nDen, nBVec, aOut, aPT)
    !
    implicit none
    !
    ! input variables
    !
    !character(len=50):: i_path ! should we add the path for NS as well?
    !character(len=20) :: i_name
    !
    character(len=common_length_3),             intent(in)  :: mfModel
    character(len=common_length_2),             intent(in)  :: ffgType
    character(len=common_length_4),             intent(in)  :: mmType
    character(len=common_length_7),             intent(in)  :: qycType
    !integer,                                            intent(in)  :: imfmodel, iffgtype, immtype, iqyctype
    real (kind=pr), dimension(matterBarT0All_Param_MM),   intent(in)  :: mmParamR
    !    integer, dimension(matterBarT0All_Param_MM), intent(in)  :: mm_eparam
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(in)  :: qycParamR
    !    integer, dimension(matterBarT0All_Param_Qyc) :: qyc_eparam
    character(len=common_length_3),             intent(in)  :: pairModel
    character(len=common_length_5),             intent(in)  :: pairType
    character(len=common_length_3),             intent(in)  :: pairBcs
    !integer,                                            intent(in)  :: ipairmodel, ipairtype, ipairbcs    
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(in)  :: pairParamR
    character(len=common_length_1),             intent(in)  :: fmuon
    character(len=common_length_1),             intent(in)  :: fneutrino
    character(len=common_length_1),             intent(in)  :: fbnuc
    character(len=common_length_1),             intent(in)  :: fblep
    !integer,                                            intent(in)  :: ifmuon, ifneutrino, ifbnuc, ifblep
    real (kind=pr), dimension(nucleusCLDM_Param_std),intent(in) :: fs_std_param

    !
    integer,        dimension(3) ,                        intent(in)  :: ns_param
    !character (len=common_length_max),                    intent(in)  :: force
    real (kind=pr), dimension(4),                         intent(in)  :: aInit
    integer, dimension(2),                                intent(in)  :: flags_ns
    !
    real (kind=pr), dimension(nucleusCLDM_Param) ,        intent(in)  :: aCoefFS
    real (kind=pr), dimension(3) ,                        intent(in)  :: ns_massRef
    character (len=1), dimension(4),                      intent(in)  :: ns_outFileFormat
    !integer, dimension(4),                                intent(in)  :: ns_ioutFileFormat
    !
    integer,                                              intent(in)  :: nDen
    real (kind=pr), dimension(nDen),                      intent(in)  :: nBVec
    !
    ! output variables
    !
    real (kind=pr), dimension(nDen,22),                  intent(out) :: aOut
    real (kind=pr), dimension(9),                        intent(out) :: aPT
    !
    ! local variables
    !
    integer, dimension(matterBarT0All_Param_MM)  :: mmParam
    !integer, dimension(matterBarT0All_Param_Qyc) :: qycParam
    character (len=common_length_max) :: force
    !
    TYPE (matterBarT0All_coef)     :: coefbar
    TYPE (matterLepT0_coef)        :: coeflep
    TYPE (nucleusCLDM_coef)        :: coef_fs
    TYPE (nucleus_output)          :: nucleus
    !
    TYPE (crust_UnifiedEoS)  :: uMEosBeta, uMEosUM
    type (common_outfname)         :: fname
    !
    integer                        :: i_ns
    real (kind=pr)                 :: xA, xZ, xncl
    real (kind=pr)                 :: asurf

    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter crust_write_nsEOS_py"
    ! 
    call matterBarT0All_convert_MM(mmParamR, mmParam)
    !mm_param(:) = int( mm_paramR(:) )
    !qycParam(:) = int( qycParamR(:) )
    !
    ! set up coefficients
    !
    force = "new"
    call matterTotT0_setup_coef(coefbar, coeflep, mfModel, pairModel, ffg_type=ffgType, &
         & mm_type=mmType, mm_param=mmParam, qyc_type=qycType, qyc_param=qycParamR, &
         & pair_type=pairType, pair_bcs=pairBcs, pair_param=pairParamR)
    !
    call nucleusCLDM_setup_coef(ns_param, aCoefFS,fs_std_param , asurf,coef_fs)
    !
    ! you can use the default storage folder and name
    ! this routine is needed for the output names in : Lorene, tov, compose,...
    !if (present(i_path)) then
    !  call crust_setup_fname(coef_meta, fname,ns_param, force, i_path, i_name)
    !call crust_setup_fname(coef_meta, coef_fs, fname, i_path, i_name)
    !else
    call crust_setup_fname(coefbar, fname,ns_param, force)
    !call crust_setup_fname(coef_meta, coef_fs, fname)
    !endif
    ! -------------------------------------
    !  Compute Crust & Core Unified EOS
    ! -------------------------------------
    !
    call crust_compute_nseos(ns_massRef, coefbar, fmuon, fneutrino, &
         & fbnuc, fblep, coeflep, coef_fs, aInit, flags_ns, nBVec, nDen, &
         & uMEosUM, uMEosBeta)
    !
    do i_ns = 1, nDen
       !
       ! write output array aOut
       !
       ! save eos
       aOut(i_ns,1) =   uMEosBeta%eos(1,i_ns)   ! nb (fm-3)
       aOut(i_ns,2) =   uMEosBeta%eos(2,i_ns)   ! rho(g/cm3)
       aOut(i_ns,3) =   uMEosBeta%eos(3,i_ns)   ! p (dyn/cm2)
       aOut(i_ns,4) =   uMEosBeta%eos(4,i_ns)   ! sound speed: vsc^2 = dPress/dRho
       aOut(i_ns,5) =   uMEosBeta%eos(5,i_ns)   ! enthalpy (MeV)
       !
       ! save crust
       aOut(i_ns,6)  =   uMEosBeta%crust(1,i_ns)    ! Acl
       aOut(i_ns,7)  =   uMEosBeta%crust(2,i_ns)    ! ncl (fm-3)
       aOut(i_ns,8)  =   uMEosBeta%crust(3,i_ns)    ! Ye
       aOut(i_ns,9)  =   uMEosBeta%crust(4,i_ns)    ! n_gas (fm-3)
       aOut(i_ns,10) =   uMEosBeta%crust(5,i_ns)    ! Zcl
       aOut(i_ns,11) =   uMEosBeta%crust(6,i_ns)    ! Icl
       aOut(i_ns,12) =   uMEosBeta%crust(7,i_ns)    ! e2a_crust (MeV)
       aOut(i_ns,13) =   uMEosBeta%crust(8,i_ns)    ! e2a_cl (MeV)
       aOut(i_ns,14) =   uMEosBeta%crust(9,i_ns)    ! e2a_bulk_cl (MeV)
       aOut(i_ns,15) =   uMEosBeta%crust(10,i_ns)   ! e2a_coul (MeV)
       aOut(i_ns,16) =   uMEosBeta%crust(11,i_ns)   ! e2a_surf (MeV)
       aOut(i_ns,17) =   uMEosBeta%crust(12,i_ns)   ! e2a_curv (MeV)
       aOut(i_ns,18) =   uMEosBeta%crust(13,i_ns)   ! e2a_gas (MeV)
       aOut(i_ns,19) =   uMEosBeta%crust(14,i_ns)   ! V_WS   (fm^3)
       !
       aOut(i_ns,20) =   uMEosBeta%crust(15,i_ns)   ! mu_n_cl (MeV)
       aOut(i_ns,21) =   uMEosBeta%crust(16,i_ns)   ! mu_p_cl (MeV)
       aOut(i_ns,22) =   uMEosBeta%crust(17,i_ns)   ! volume fraction: u=Vcl/Vcell
       !
       ! save phase transition quantities
       aPT(1) = uMEosBeta%nb_drip
       aPT(2) = uMEosBeta%nb_cc
       aPT(3) = uMEosBeta%nb_max
       aPT(4) = uMEosBeta%rho_drip
       aPT(5) = uMEosBeta%rho_cc
       aPT(6) = uMEosBeta%rho_max
       aPT(7) = real(uMEosBeta%i_drip)
       aPT(8) = real(uMEosBeta%i_cc)
       aPT(9) = real(uMEosBeta%ndata)
       !
    enddo
    !
    ! -------------------------------------
    !    Write EoS file in Lorene format
    ! -------------------------------------
    !
    if (ns_outFileFormat(1).eq.'y') &
         & call crust_write_EOS_Lorene(ns_param, fname, force, ns_massRef, uMEosBeta)
    !
    ! -------------------------------------
    !    Write EoS file in stellar Collapse format
    ! -------------------------------------
    !
    if (ns_outFileFormat(2).eq.'y') &
         & call crust_write_EOS_Omni_stellarColapse(uMEosBeta)
    !
    ! -------------------------------------
    !    Write EoS file in CompOSE format
    ! -------------------------------------
    !
    if (ns_outFileFormat(3).eq.'y') &
         & call crust_write_EOS_Compose(ns_param, fname, force, uMEosBeta)
    !
    ! -------------------------------------
    !    Write EoS file in the TOV-SOLVER format
    ! -------------------------------------
    !
    if (ns_outFileFormat(4).eq.'y') &
         & call crust_write_EOS_tovSolver(ns_param, fname, force, ns_massRef, uMEosBeta)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine crust_write_nsEOS_py
  !
  ! ------------------------------------------------------------------
  ! This routine calculate the nucleus binding energy for a given A,Z
  ! ------------------------------------------------------------------
  !
  subroutine crust_write_nsEOS(fs_std_param,i_path, i_name)
    !subroutine crust_write_nsEOS(i_ns_param, i_fs_force, i_path, i_name)
    !
    implicit none
    !
    character(len=50),                 intent(in), optional :: i_path
    character(len=20),                 intent(in), optional :: i_name
    real (kind=pr), dimension(nucleusCLDM_Param_std),intent(in) :: fs_std_param
    !
    ! local variables
    !
    real (kind=pr), dimension(crust_nVar)  :: aInit
    integer, dimension(crust_nFlags)       :: flags_ns
    integer, dimension(3)               :: ns_param
    real (kind=pr), dimension(3)        :: ns_massRef
    character (len=common_length_max)   :: force
    integer                 :: NPOINT, iDen, nDen, ndata
    real (kind=pr)          :: den_min, den_max, den_log_max
    real (kind=pr)          :: den_step_lin, den_step_core, den_step_log
    real (kind=pr)          :: nBar
    real (kind=pr),dimension(:),allocatable  :: nBVec
    character(len=common_length_3) :: mfModel
    character(len=common_length_3) :: pair_model
    character(len=common_length_2) :: ffgtype
    character(len=common_length_4) :: mm_type
    character(len=common_length_7) :: qyc_type
    character(len=common_length_5) :: pair_type
    character(len=common_length_3) :: pair_bcs
    integer, dimension(matterBarT0All_Param_MM)   :: mm_param
    real (kind=pr), dimension(matterBarT0All_Param_Qyc)  :: qyc_param
    real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pair_param
    character(len=common_length_1)             :: fmuon
    character(len=common_length_1)             :: fneutrino
    character(len=common_length_1)             :: fbnuc
    character(len=common_length_1)             :: fblep
    !

    real (kind=pr), dimension(nucleusCLDM_Param) :: aCoefFS
    character (len=1), dimension(4)			:: ns_out
    !
    TYPE (matterBarT0All_coef)    :: coefbar
    TYPE (matterLepT0_coef)       :: coeflep
    !TYPE (matterBarT0All_nep)     :: emp
    TYPE (nucleusCLDM_coef)        :: coef_fs
    !
    real (kind=pr)                 :: asurf

    !
    TYPE (nucleus_output)           :: nucleusOut
    TYPE (crust_UnifiedEoS)   :: uMEosBeta, uMEosUM
    TYPE (crust_eos_outputs)  :: nsEosbeta, nsEosUM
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
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter crust_write_nsEOS"
    !
    ! ********* Read inputs *****************************************
    ! 
    call crust_read_inputs(ns_param, force, aCoefFS, aInit,flags_ns, ns_massRef, ns_out)
    !
    write(cFS1,'(i1)') ns_param(1)
    !
    if (ns_param(2).eq.0) write(cFit,'(a3)')"std"  
    if (ns_param(2).eq.1) write(cFit,'(a4)')"Etot"
    if (ns_param(2).eq.2) write(cFit,'(a3)')"E2A"   
    !
    call matterTotT0_read_inputs(mfModel, pair_model, ffgtype, &
         & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, &
         & pair_param, fmuon, fneutrino, fbnuc, fblep)     
    !call matterBarT0All_read_inputs(mf_model, pair_model, ffg_type, &
    !     & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, pair_param)
    !
    ! set up coefficients
    !
    call matterTotT0_setup_coef(coefbar, coeflep, mfModel, pair_model, ffg_type=ffgtype, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_param, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_param)
    !call matterLepT0_setup_coef(coeflep)
    !
    call nucleusCLDM_setup_coef(ns_param, aCoefFS,fs_std_param, asurf,coef_fs)
    !
    ! you can use the default storage folder and name
    !
    if (present(i_path)) then
       call crust_setup_fname(coefbar, fname,ns_param, force, i_path, i_name)
       !call crust_setup_fname(coef_meta, coef_fs, fname, i_path, i_name)
    else
       call crust_setup_fname(coefbar, fname,ns_param, force)
       !call crust_setup_fname(coef_meta, coef_fs, fname)
    endif
    !
    !  Write outputs in file
    !
    open(unit=22,file=adjustl(trim(fname%full)//"-Crust-"//trim(force)//"-FS"//trim(cFS1)//"-Fit-"//trim(cFit)//".dat"),status="unknown")
    ! 
    open(unit=20,file=adjustl(trim(fname%full)//"-eos.out"),status="unknown")
    !
    ! ************************************
    !             Density array     
    ! ************************************
    !
    den_min     = 1.d-6    ! min density for the empirical eos in fm-3
    den_max     = 0.2!1.2      ! max density for the empirical eos in fm-3
    !
    den_log_max = 1.01d-3  ! end of the log scale in the crust
    !den_GS      = 1.0d-2   !1.0d-5 ! ! start of the fixed Z solution (shells)     
    !
    NPOINT = 300           ! number of points in log scale
    den_step_lin  = 0.0001 
    den_step_core = 0.01    
    !
    !
    den_step_log = (log10(den_log_max) - log10(den_min))/(NPOINT-1)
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
    ! -------------------------------------
    !  Compute Crust & Core Unified EOS
    ! -------------------------------------
    !
    call crust_compute_nseos(ns_massRef, coefbar, fmuon, fneutrino, fbnuc, fblep, coeflep, coef_fs, aInit, flags_ns, nBVec, nDen, uMEosUM, uMEosBeta)
    !
    ! convert object to interface with TOV solver
    ! 
    if (lverb) write(*,*)"Convert EoS to TOV solver"
    call crust_convert_tov(uMEosBeta,nsEosbeta)   
    !
    if (lverb) write(*,*)'# EOS unified to TOV: '
    if (lverb) write(*,*)'# i, nB(fm-3), rho (g/cm^3), press (Dyn/cm^2), vs/c**2, h (MeV) '
    do inuc = 1,nsEosbeta%ndata
       !
       !  write EoS 
       if (lverb.and.inuc.eq.nsEosbeta%i_cc) write(*,*)'crust core transition'
       if (lverb) write(*,'(i6,5e15.5)')inuc,10**nsEosbeta%EosLog(1,inuc),10**nsEosbeta%EosLog(2,inuc),&
            & 10**nsEosbeta%EosLog(3,inuc),nsEosbeta%EosLog(4,inuc),10**nsEosbeta%EosLog(5,inuc) 
       ! 
    enddo
    !
    ! -------------------------------------
    !         Write in file
    ! -------------------------------------
    !
    write(22,*)"# Outer-Inner Crust Transition :"
    write(22,*)"# nB_inner =", nBVec(uMEosBeta%i_drip),"fm-3,"," rho =",uMEosBeta%eos2(2,uMEosBeta%i_drip),"MeV/fm3,"&
         & ," p =",uMEosBeta%eos2(3,uMEosBeta%i_drip),"MeV/fm3, " ," mu_cl_n =",uMEosBeta%eos2(1,uMEosBeta%i_drip),"MeV"
    write(22,*)
    write(22,*)"# Crust-Core Transition:	"
    write(22,*)"# nB_cc =", uMEosBeta%nb_cc,"fm-3."," rho =",uMEosBeta%eos2(2,uMEosBeta%i_cc),"MeV/fm3,",  &
         & " p =",uMEosBeta%eos2(3,uMEosBeta%i_cc),"MeV/fm3, "," mu_cl_n_ =",uMEosBeta%eos2(1,uMEosBeta%i_cc),"MeV"
    write(22,*)
    write(22,*)"#   nB(fm-3), Acl, Zcl, Icl, ncl (fm-3), Ye, ng (fm-3), V_WS (fm^3) ,E/A_cl (MeV), E/A_bulk (MeV), E/A_coul (MeV), E/A_surf (MeV)"                
    !
    write(20,*)"# Neutron drip density          = ",uMEosBeta%rho_drip,"g/cm3"
    write(20,*)"# Core-crust transition density = ",uMEosBeta%rho_cc,"g/cm3"
    write(20,*)"# Max value of baryon-density   = ",uMEosBeta%nb_max,"fm-3"
    write(20,*)"# Max value of baryon-density   = ",uMEosBeta%rho_max,"g/cm3"
    write(20,*)"# Number of data                = ",uMEosBeta%ndata
    !    write(20,*)"# i, den (fm-3), rho (g/cm^3), press (Dyn/cm^2), vs/c**2, h (MeV)"    
    write(20,*)"# i, den (fm-3), rho (MeV/fm^3), press (MeV/fm^3), vs/c**2, h (MeV)"    
    !
    do inuc = 1, nDen
       !
       !nBar = nBVec(inuc)
       !    
       !if (lverb) write(*,*)nBVec(inuc), uMEosBeta%crust(1,inuc), uMEosBeta%crust(5,inuc), uMEosBeta%crust(6,inuc), uMEosBeta%crust(2,inuc), &
       !     &  uMEosBeta%crust(3,inuc), uMEosBeta%crust(4,inuc), uMEosBeta%crust(8,inuc), uMEosBeta%crust(9,inuc), &
       !     &  uMEosBeta%crust(10,inuc), uMEosBeta%crust(11,inuc)
       !
       !
       !  write EoS 
       !write(20,'(i6,5e15.5)')inuc,uMEosUM%eos(1,inuc),uMEosUM%eos(2,inuc),uMEosUM%eos(3,inuc),uMEosUM%eos(4,inuc),uMEosUM%eos(5,inuc)
       write(20,'(i6,5e15.5)')inuc,uMEosBeta%eos(1,inuc),uMEosBeta%eos(2,inuc),uMEosBeta%eos(3,inuc),&
            & uMEosBeta%eos(4,inuc),uMEosBeta%eos(5,inuc)      
       !
       !    write crust properties
       !if(inuc.le.uMEosBeta%i_cc) write(22,'(1e15.4,2i6,10e15.4)')nBVec(inuc), int(uMEosBeta%crust(1,inuc)), int(uMEosBeta%crust(5,inuc)), uMEosBeta%crust(6,inuc), uMEosBeta%crust(2,inuc), &
       if (inuc.le.uMEosBeta%i_cc) write(22,'(1e15.4,12e15.4)')nBVec(inuc), (uMEosBeta%crust(1,inuc)), (uMEosBeta%crust(5,inuc)), uMEosBeta%crust(6,inuc), uMEosBeta%crust(2,inuc), &
            &  uMEosBeta%crust(3,inuc), uMEosBeta%crust(4,inuc), uMEosBeta%crust(14,inuc), uMEosBeta%crust(8,inuc), uMEosBeta%crust(9,inuc), &
            &  uMEosBeta%crust(10,inuc), uMEosBeta%crust(11,inuc)
       !
    enddo
    !
    close(20);close(22)
    !
    deallocate(nBVec)
    !
    ! -------------------------------------
    !    Write EoS file in Lorene format
    ! -------------------------------------
    !
    if(ns_out(1).eq.'y') &
         & call crust_write_EOS_Lorene(ns_param, fname, force, ns_massRef, uMEosBeta)
    !
    ! -------------------------------------
    !    Write EoS file in stellar Collapse format
    ! -------------------------------------
    !
    if(ns_out(2).eq.'y') &
         & call crust_write_EOS_Omni_stellarColapse(uMEosBeta)
    !
    ! -------------------------------------
    !    Write EoS file in CompOSE format
    ! -------------------------------------
    !
    if(ns_out(3).eq.'y') &
         & call crust_write_EOS_Compose(ns_param, fname, force, uMEosBeta)
    !
    ! -------------------------------------
    !    Write EoS file in the TOV-SOLVER format
    ! -------------------------------------
    !
    if(ns_out(4).eq.'y') &
         & call crust_write_EOS_tovSolver(ns_param, fname, force, ns_massRef, uMEosBeta)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine crust_write_nsEOS
  !
  ! ======================================================
  ! ======================================================
  ! Read inputs in file or as arguments
  ! ======================================================
  ! ======================================================
  !
  !
  subroutine  crust_read_inputs(ns_param, ns_force, aCoefFS, aInit, &
       & flags_ns, ns_massRef, ns_out)
    !
    IMPLICIT None
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    character (len=1), dimension(4),   intent(out)	:: ns_out
    integer, dimension(3),             intent(out)  :: ns_param
    real (kind=pr), dimension(3),      intent(out)  :: ns_massRef
    character (len=common_length_max), intent(out)  :: ns_force
    real (kind=pr), dimension(nucleusCLDM_Param), intent(out) :: aCoefFS
    real (kind=pr), dimension(crust_nVar) , intent(out) :: aInit
    integer, dimension(crust_nFlags)      , intent(out) :: flags_ns
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------

    character (len=1) :: LORENE, OMNI, COMPOSE, TOV
    character (len=1) :: cFS1
    character (len=4) :: cFit
    !
    character (len=common_length_max) :: model, fit, solve, force
    integer                    :: flag_doCrust, flag_dofixedZ
    real (kind=pr)             :: init_Acl,init_ncl, init_Ye, init_ng
    namelist /nml_finiteSize/model, fit, solve, force
    namelist /nml_crust/flag_doCrust, flag_dofixedZ, init_Acl, &
         & init_ncl, init_Ye, init_ng
    namelist /nml_output/LORENE, OMNI, COMPOSE, TOV
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb) write(*,*)" - enter crust_read_inputs"
    !
    ! ***************************************************************
    !    read inputs from file
    ! ***************************************************************
    !
    open(10,file="inputs/crust.in")
    read( unit = 10, nml = nml_finiteSize )
    read( unit = 10, nml = nml_crust )
    read( unit = 10, nml = nml_output )
    ! 
    close(10)
    !
    ns_out(1) = LORENE
    ns_out(2) = OMNI
    ns_out(3) = COMPOSE
    ns_out(4) = TOV
    !  define parameters for crust model within CLDM
    select case(trim(model))
       !
    case("FS1")
       ns_param(1) = 1 
    case("FS2")
       ns_param(1) = 2
    case("FS3")
       ns_param(1) = 3 
    case("FS4")
       ns_param(1) = 4 
       !
    case default
       write(*,*)'In crust.in, "model" not well defined'
       stop
       !
    end select
    !
    select case(trim(fit))
       !
    case("std")
       ns_param(2) = 0 
    case("Etot")
       ns_param(2) = 1
    case("E2A")
       ns_param(2) = 2 
       !
    case default
       write(*,*)'In crust.in, "fit" not well defined'
       stop
       !
    end select
    !
    select case(trim(solve))
       !
    case("yes")
       ns_param(3) = 0 
    case("no")
       ns_param(3) = 1
       !
    case default
       write(*,*)'In crust.in, "solve" not well defined'
       stop
       !
    end select

    !ns_param(1) = 2 ! FS model, FS 1,2,3 or 4
    !ns_param(2) = 1 ! fit procedure, 1= fit to Etot, 2 = E/A, or 0 if no fit and use standard values
    !ns_param(3) = 0 ! solve Pcl = 0, i_FS(3) = 0 = yes, solve it; i_FS(3) = 1 = do not solve
    !
    ! define Finite Size model and parameters
    !fs_force = "SLy4Sat"
    ns_force = force
    !        
    ! flag do fixed Z (shell), or fixed Ye
    flags_ns(1) =  flag_dofixedZ    ! 0 = don't do, 1 = do fixed Z, 2 = do fixed Ye
    !flag do crust     
    flags_ns(2) =  flag_doCrust    ! 0 = just uniform matter, 1 = do crust
    !
    ! set-up initial guess
    !
    aInit(1)  =  init_Acl   ! Acl
    aInit(2)  =  init_ncl  ! ncl 
    aInit(3)  =  init_Ye    ! Ye
    aInit(4)  =  init_ng    ! ng (start on outer crust) 
    !
    if (lverb) write(*,'(T4,a22,a10)')"Nuclear Interaction = ",ns_force
    if (lverb) write(*,'(T4,a22,i5)') "Define FS model     = ",ns_param(1)
    if (lverb) write(*,'(T4,a22,i5)') "Define fit          = ",ns_param(2)
    if (lverb) write(*,'(T4,a22,i5)') "Define solve        = ",ns_param(3)
    !
    write(cFS1,'(i1)') ns_param(1)
    !
    if(ns_param(2).eq.0) write(cFit,'(a3)')"std"  
    if(ns_param(2).eq.1) write(cFit,'(a4)')"Etot"
    if(ns_param(2).eq.2) write(cFit,'(a3)')"E2A"  
    !
    ! read fitted parameters
    !
    if(ns_param(2).ne.0)then
       !
       open(10,file="inputs/FSparameters/paramFit"//trim(cFit)//"-"//trim(ns_force)//"-FS"//trim(cFS1)//".in")
       ! here you shall first check that the file exists, otherwise reply that there is no file
       read(10,*)aCoefFS(:)
       close(10)
       !
    elseif(ns_param(2).eq.0)then
       !
       aCoefFS(:) = 1.0_pr
       !
    else
       !
       write(*,*)'Error in input. fit = ',ns_param(2)
       write(*,*)'Possible answers are: fit = 0, 1 or 2'
       write(*,*)'Stop.'
       stop
       !
    endif
    !
    if (lverb) write(*,*)'Finite size parameters:'
    if (lverb) write(*,*)aCoefFS(:)
    !
    ! Read mass shift used to keep internal energy > 0 
    ! it uses the low binding energy computed for a given model
    ! if the given model has no pre-calculate binding energy uses Iron56    
    ! IF(EXISTS)
    open(20,file="inputs/LowestBindingEnergy/nucBE-"//trim(ns_force)//".in")
    ! here you shall first check that the file exists, otherwise reply that there is no file
    ! read: BE (MeV), A, Z 
    read(20,*)ns_massRef(:)
    close(20)
    ! ELSE
    ! MASSREF = IRON56
    ! ENDIF   	
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine crust_read_inputs
  !
  !
  !  subroutine crust_setup_fname(i_coef_meta, o_fname, i_path, i_name)
  subroutine crust_setup_fname(i_coefbar, o_fname, i_ns_param, i_force, i_path, i_name)
    !subroutine crust_setup_fname(i_coef_meta, i_coef_fs, o_fname, i_path, i_name)
    !
    use version;
    !
    implicit none
    !
    ! input variables
    TYPE (matterBarT0All_coef),  intent(in)           :: i_coefbar
    !TYPE (crust_coef),      intent(in)           :: i_coef_fs
    integer, dimension(3),             	intent(in) 		:: i_ns_param
    character (len=common_length_max), 	intent(in) 		:: i_force
    character(len=50),           intent(in), optional :: i_path
    character(len=20),           intent(in), optional :: i_name
    ! output variables
    type (common_outfname),  intent(out) :: o_fname
    !
    !local variable
    character(len=3) :: FSmodel
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter crust_setup_fname"
    !
    if(i_ns_param(1).eq.1)then
       FSmodel = "FS1"
    elseif(i_ns_param(1).eq.2)then
       FSmodel = "FS2"
    elseif(i_ns_param(1).eq.3)then
       FSmodel = "FS3"
    elseif(i_ns_param(1).eq.4)then
       FSmodel = "FS4"
    else
       write(*,*)'crust model not defined'		
       FSmodel = "FS0"
    endif
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/crust/"
       write(o_fname%pathLORENE,*)"res-"//vers//"/crust/LORENE/"
       write(o_fname%pathCOMPOSE,*)"res-"//vers//"/crust/COMPOSE/"
       write(o_fname%pathTOV,*)"res-"//vers//"/crust/TOV/"
    endif
    !
    if (lverb) write(*,*)"   fname_path:",trim(o_fname%path),"."
    !
    ! Create output storage folder
    !
    call system("mkdir -p "//o_fname%path)
    call system("mkdir -p "//o_fname%pathLORENE)
    call system("mkdir -p "//o_fname%pathCOMPOSE)
    call system("mkdir -p "//o_fname%pathTOV)
    !    call system("mkdir -p ../res/Compose/SLy4/")
    !
    ! Set-up the output file name:
    !
    if (present(i_path)) then
       write(o_fname%name,*)trim(adjustl(i_name))
    else
       if (trim(adjustl(i_coefbar%pair_model)).eq."no_".or.trim(adjustl(i_coefbar%pair_model)).eq."NO_") then
          write(o_fname%name,*)trim(adjustl(i_coefbar%mm_type))
       elseif (trim(adjustl(i_coefbar%mfModel)).eq."no_".or.trim(adjustl(i_coefbar%mfModel)).eq."NO_") then
          write(o_fname%name,*)trim(adjustl(i_coefbar%pair_type)),"-",trim(adjustl(i_coefbar%pair_bcs))
       else
          write(o_fname%name,*)trim(adjustl(i_coefbar%mm_type)),"-",trim(adjustl(i_coefbar%pair_type)),"-",trim(adjustl(i_coefbar%pair_bcs))
       endif
    endif
    !
    if (lverb) write(*,*)"   fname_name:",adjustl(trim(o_fname%name)),"."
    !
    write(o_fname%full,*)trim(adjustl(o_fname%path))//trim(adjustl(o_fname%name))
    write(o_fname%fullLORENE,*)trim(adjustl(o_fname%pathLORENE))//trim(adjustl(o_fname%name))
    write(o_fname%fullCOMPOSE,*)trim(adjustl(o_fname%pathCOMPOSE))//trim(adjustl(o_fname%name))//"-"//trim(adjustl(i_force))//"-"//trim(FSmodel)//"/"
    write(o_fname%fullTOV,*)trim(adjustl(o_fname%pathTOV))//trim(adjustl(o_fname%name))
    !
    if (lverb) write(*,*)"   fname_full:",trim(o_fname%full),"."
    !
    call system("mkdir -p "//o_fname%fullCOMPOSE)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine crust_setup_fname
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  !
end module crustIo
