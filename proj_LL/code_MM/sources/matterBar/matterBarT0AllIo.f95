!
! =============================================================
!
!                        MODULE matterBarT0AllIo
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
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 27-03-2021
! Latest revision - 06-04-2021
! -------------------------------------------------------------
!
module matterBarT0AllIo
  !
  use acc; use cst;
  use commType;
  use matterBarT0AllCore;
  use matterBarT0AllType;
  use matterBarT0AllCoef;
  use matterBarT0FFGIo;
  use matterBarT0MMIo;
  use matterBarT0QycIo;
  use matterBarT0PairIo;
  !
  implicit none
  !
  public &
       matterBarT0All_write_AM_py, &
       matterBarT0All_write_AM, &
       matterBarT0All_read_inputs, &
       matterBarT0All_setup_fname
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
  subroutine matterBarT0All_write_AM_py(mf_model, ffgtype, mm_type, mm_paramR, &
       & qyc_type, qyc_paramR, pair_model, pair_type, pair_bcs, pair_paramR, &
       & nDen, aDen, aOut, aOutP)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_3),               intent(in)  :: mf_model
    character(len=common_length_2),               intent(in)  :: ffgtype
    character(len=common_length_4),               intent(in)  :: mm_type
    character(len=common_length_7),               intent(in)  :: qyc_type
    real (kind=pr), dimension(matterBarT0All_Param_MM),   intent(in) :: mm_paramR
!    integer, dimension(matterBarT0All_Param_MM), intent(in)  :: mm_param
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(in) :: qyc_paramR
    character(len=common_length_3),             intent(in) :: pair_model
    character(len=common_length_5),             intent(in) :: pair_type
    character(len=common_length_3),             intent(in) :: pair_bcs
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(in) :: pair_paramR
    integer,                                              intent(in)  :: nDen
    real (kind=pr), dimension(nDen,2),                    intent(in)  :: aDen
    !
    ! output variables
    !
    real (kind=pr), dimension(nDen,70), intent(out) :: aOut
    real (kind=pr), dimension(nDen,16), intent(out) :: aOutP
    !
    ! local variables
    !
    integer, dimension(matterBarT0All_Param_MM)  :: mm_param
    !integer, dimension(matterBarT0All_Param_Qyc) :: qyc_param
    TYPE (matterBarT0All_coef)   :: coef
    TYPE (matterBarT0All_den)    :: den
    TYPE (matterBarT0All_thermo)  :: mattmf
    TYPE (matterBarT0All_thermo)  :: mattpair
    TYPE (matterBarT0All_thermo)  :: mattall
    !
    real (kind=pr) :: n_nuc, d_nuc, x_muon
    integer        :: iden
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0All_write_AM_py"
    !
    call matterBarT0All_convert_MM(mm_paramR, mm_param)
    !mm_param(:) = int( mm_paramR(:) )
    !qyc_param(:) = int( qyc_paramR(:) )
    !
    ! set up coefficients
    !
    call matterBarT0All_setup_coef(coef, mf_model, pair_model, ffgtype=ffgtype, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_paramR, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_paramR)
    !
    ! Calculate EOS
    !
    if (lverb) write(*,*)"nDen:",nDen
    !
    if (lverb) write(*,*)"   Asymmetric matter"
    ! The header for the output here :
    !if (matterBarT0All_lverb) write(*,'(a4,22a12)')"iden", "n_nuc", "d_nuc", "kF_nuc", &
    !     & "n_n", "n_p", "kF_n", "kF_p", "rho_nuc", "E/A_nuc", "Esym_nuc", "Esym2_nuc", &
    !     & "mu_n", "mu_p", "mu_np", "P_nuc", "K_nuc", "u_n", "u_p", "cs^2_nuc", "h_nuc"
    !
    ! The header for the output here :
    if (lverb) write(*,'(a4,22a12)')"iden", "n_nuc", "d_nuc", "kF_nuc", &
         & "n_n", "n_p", "kF_n", "kF_p", "rho_nuc", "E/A_nuc", "Esym_nuc", "Esym2_nuc", &
         & "mu_n", "mu_p", "mu_np", "P_nuc", "K_nuc", "u_n", "u_p", "h_nuc", "cs^2_nuc"
    !
    do iden = 1, nDen
       !
       ! set the densities from the input array aDen
       !
       n_nuc  = aDen(iden,1)
       d_nuc  = aDen(iden,2)
       !
       call matterBarT0All_setup_matter(n_nuc, d_nuc, .false., coef, den, mattmf, mattpair, mattall)
       !
       !if (matterBarT0All_lverb) write(*,'(i4,13f14.4)')iden, den%n_b, mattall%e2a_b, &
       !     & mattall%pre_b, mattall%cs2_b, mattall%esym_b, mattall%esym2_b, mattall%K_b, &
       !     & mattall%mu_n, mattall%mu_p, mattall%umf_n
       !
       if (lverb) write(*,'(i4,20f12.4)')iden, den%n_nuc, den%d_nuc, den%kF_nuc, &
            & den%n_n, den%n_p, den%kF_n, den%kF_p, &
            & mattall%rho_nuc, mattall%e2a_nuc, mattall%esym_nuc, mattall%esym2_nuc,  &
            & mattall%mu_n, mattall%mu_p, mattall%mu_np, mattall%pre_nuc, mattall%k_nuc, &
            & mattall%umf_n, mattall%umf_p, mattall%h_nuc, mattall%cs2_nuc
       !
       aOut(iden,1)  = den%n_sat
       aOut(iden,2)  = den%n_nuc
       aOut(iden,3)  = den%d_nuc
       aOut(iden,4)  = den%kF_nuc
       aOut(iden,5)  = den%n_n
       aOut(iden,6)  = den%n_p
       aOut(iden,7)  = den%kF_n
       aOut(iden,8)  = den%kF_p
       aOut(iden,9)  = den%EF_n
       aOut(iden,10) = den%EF_p
       aOut(iden,11) = den%gF_n
       aOut(iden,12) = den%gF_p
       aOut(iden,13) = den%delta
       aOut(iden,14) = den%n_q
       aOut(iden,15) = den%d_q
       aOut(iden,16) = den%n_u
       aOut(iden,17) = den%n_d
       aOut(iden,18) = den%n_s
       aOut(iden,19) = den%kF_u
       aOut(iden,20) = den%kF_d
       aOut(iden,21) = den%kF_s
       aOut(iden,22) = den%n_b
       aOut(iden,23) = den%d_b
       aOut(iden,24) = mattall%ms_n
       aOut(iden,25) = mattall%ms_p
       aOut(iden,26) = mattall%umf_n
       aOut(iden,27) = mattall%umf_p
       aOut(iden,28) = mattall%mu_n
       aOut(iden,29) = mattall%mu_p
       aOut(iden,30) = mattall%mu_np
       aOut(iden,31) = mattall%mu_u
       aOut(iden,32) = mattall%mu_d
       aOut(iden,33) = mattall%mu_s
       aOut(iden,34) = mattall%nu_n
       aOut(iden,35) = mattall%nu_p
       aOut(iden,36) = mattall%nu_np
       aOut(iden,37) = mattall%nu_u
       aOut(iden,38) = mattall%nu_d
       aOut(iden,39) = mattall%nu_s
       aOut(iden,40) = mattall%gap_n
       aOut(iden,41) = mattall%gap_p
       aOut(iden,42) = mattall%gap_lowd_n
       aOut(iden,43) = mattall%gap_lowd_p
       aOut(iden,44) = mattall%rho_nuc
       aOut(iden,45) = mattall%rho_b
       aOut(iden,46) = mattall%rho_q
       aOut(iden,47) = mattall%e2a_nuc
       aOut(iden,48) = mattall%e2a_b
       aOut(iden,49) = mattall%e2a_q
       aOut(iden,50) = mattall%e2v_nuc
       aOut(iden,51) = mattall%e2v_b
       aOut(iden,52) = mattall%e2v_q
       aOut(iden,53) = mattall%esym_nuc
       aOut(iden,54) = mattall%esym2_nuc
       aOut(iden,55) = mattall%esym_b
       aOut(iden,56) = mattall%esym2_b
       aOut(iden,57) = mattall%esym_q
       aOut(iden,58) = mattall%esym2_q
       aOut(iden,59) = mattall%pre_nuc
       aOut(iden,60) = mattall%pre_b
       aOut(iden,61) = mattall%pre_q
       aOut(iden,62) = mattall%h_nuc
       aOut(iden,63) = mattall%h_b
       aOut(iden,64) = mattall%h_q
       aOut(iden,65) = mattall%k_nuc
       aOut(iden,66) = mattall%k_b
       aOut(iden,67) = mattall%k_q
       aOut(iden,68) = mattall%cs2_nuc
       aOut(iden,69) = mattall%cs2_b
       aOut(iden,70) = mattall%cs2_q
       !
       ! define array with pairing info
   ! energy per particle:
       aOutP(iden,1) = mattpair%e2v_n   
       aOutP(iden,2) = mattpair%e2v_p
       aOutP(iden,3) = mattpair%e2v_nuc
       aOutP(iden,4) = mattpair%e2v_b
       aOutP(iden,5) = mattpair%e2a_nuc
       aOutP(iden,6) = mattpair%e2a_b
! pressure
       aOutP(iden,7) = mattpair%pre_nuc
       aOutP(iden,8) = mattpair%pre_b
! enthalpy:
       aOutP(iden,9) = mattpair%h_nuc
       aOutP(iden,10) = mattpair%h_b 
! neutron mean-field u_n = d1_e2v_dnn
       aOutP(iden,11) = mattpair%umf_n
       aOutP(iden,12) = mattpair%umf_p
! incompressibility
       aOutP(iden,13) = mattpair%k_nuc
       aOutP(iden,14) = mattpair%k_b
       aOutP(iden,15) = mattpair%cs2_nuc
       aOutP(iden,16) = mattpair%cs2_b
       !
    enddo
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0All_write_AM_py
  !
  ! -------------------------------------------------------------
  ! This routine calculate the EoS by looping over the
  ! density.
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0All_write_AM(i_d_nuc, i_path, i_name)
    !
    real (kind=pr),    intent(in)                 :: i_d_nuc
    character(len=50), intent(in), optional       :: i_path
    character(len=20), intent(in), optional       :: i_name
    !
    ! local variables
    !
    character(len=common_length_max) :: mfModel
    character(len=common_length_3) :: pair_model
    character(len=common_length_2) :: ffgtype
    character(len=common_length_4) :: mm_type
    character(len=common_length_7) :: qyc_type
    character(len=common_length_5) :: pair_type
    character(len=common_length_3) :: pair_bcs
    integer, dimension(matterBarT0All_Param_MM)   :: mm_param
    real (kind=pr), dimension(matterBarT0All_Param_Qyc)  :: qyc_param
    real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pair_param
    !
    TYPE (matterBarT0All_coef)      :: coef
    !TYPE (matterBarT0All_nep)       :: emp
    !
    type (matterBarT0All_outfname) :: fname
    TYPE (matterBarT0All_den)      :: den
    TYPE (matterBarT0All_thermo)   :: mattmf
    TYPE (matterBarT0All_thermo)   :: mattpair
    TYPE (matterBarT0All_thermo)   :: mattall
    !
    real (kind=pr) :: n_nuc
    real (kind=pr) :: n_step
    integer        :: id, iden
    real (kind=pr) :: ptest
    !
    character (len=50) :: cbase
    character (len=1) :: cid1
    character (len=2) :: cid2
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0All_write_AM"
    !
    ! Read inputs
    call matterBarT0All_read_inputs(mfModel, pair_model, ffgtype, &
       & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, pair_param)
    !
    ! set up coefficients
    !
    call matterBarT0All_setup_coef(coef, mfModel, pair_model, ffgtype=ffgtype, &
         & mm_type=mm_type, mm_param=mm_param, qyc_type=qyc_type, qyc_param=qyc_param, &
         & pair_type=pair_type, pair_bcs=pair_bcs, pair_param=pair_param)
    !
    ! you can use the default storage folder and name
    !
    if (present(i_path)) then
       call matterBarT0All_setup_fname(coef, fname, i_path, i_name)
    else
       call matterBarT0All_setup_fname(coef, fname)
    endif
    !
    ! set-up the asymmetry parameter
    !
    id = nint( i_d_nuc * 10.0 )
    if (id.lt.10.and.id.gt.(-10)) then
       write(cid1,'(i1)')id
       write(cbase,*)trim(adjustl(fname%full)),"-dn0",cid1
    else
       write(cid2,'(i2)')id
       write(cbase,*)trim(adjustl(fname%full)),"-dn",cid2
    endif
    if (lverb) write(*,*)" - cbase:",trim(adjustl(cbase)),"."
    !
    write(*,*)"   Asymmetric matter with deltaN=",i_d_nuc
    write(*,'(a4,12a14)')"iden","density","E/A","P","P_test","cs^2","Esym","Esym2","K","mun",&
         & "mup","u_n"
    !
    ! densities
    !
    open(70,file=adjustl(trim(cbase)//"-den-bar.dat"),status="unknown")
    write(70,'(a1,a40,f10.3)')"#","Asymmetric quarkyonic matter with deltaN=",i_d_nuc
    write(70,'(a6,20a14)')"# iden","n_B","d_nuc","kFnuc","n_nuc","n_n","n_p","n_e","n_muon","n_q","n_qu","n_qd"
    !
    ! thermodynamical properties
    !
    open(80,file=adjustl(trim(cbase)//"-thermo-bar-.dat"),status="unknown")
    write(80,'(a1,a40,f10.3)')"#","Asymmetric nucleonic matter with deltaN=",i_d_nuc
    write(80,'(a6,20a14)')"# iden","n_B","d_nuc","rho_B","E/A","mu_n",&
         & "mu_np","P_B","K_B","(vs/c)^2"
    !
    ! density step
    n_step = 0.1 !CST_nsat / 5._pr
    iden = 0
    !
    do 
       !
       iden = iden + 1
       if (iden.gt.common_nden) then
          write(*,*)"iden:",iden
          write(*,*)"common_nden",common_nden
          stop ("code interrupted: increase common_nden")
       endif
       n_nuc = iden * n_step
       !
       call matterBarT0All_setup_matter(n_nuc, i_d_nuc, .false., coef, den, mattmf, mattpair, mattall)
       !
       ptest = -den%n_b*mattall%e2a_b + den%n_n * mattall%mu_n + den%n_p * mattall%mu_p
       !
       if (lverb) write(*,'(i4,13f14.4)')iden, den%n_b, mattall%e2a_b, &
            & mattall%pre_b, ptest, mattall%cs2_b, mattall%esym_b, mattall%esym2_b, mattall%K_b, &
            & mattall%mu_n, mattall%mu_p, mattall%umf_n
       !
       write(70,'(i6,20f14.3)')iden,den%n_b, den%d_nuc, den%kF_nuc, den%n_nuc, &
            & den%n_n, den%n_p
       !
       write(80,'(i6,20f14.3)')iden,den%n_b, den%d_nuc, &
            & mattall%rho_b, mattall%e2a_b, mattall%mu_n, mattall%mu_p, mattall%pre_b, &
            & mattall%K_b, mattall%cs2_b
       !
       !if (den%n_b.gt.0.2.and.(mattall%cs2_b.gt.1.0.or.mattall%cs2_b.le.0.0)) exit
       !
       if (den%n_b.gt.2.0) exit
       !
    enddo
    !
    close(70); close(80);
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0All_write_AM
  !
  ! ======================================================
  ! ======================================================
  ! Read inputs in file or as arguments
  ! ======================================================
  ! ======================================================
  !
  subroutine matterBarT0All_read_inputs(mfModel, pairModel, ffgtype, &
       & mm_type, mm_param, qyc_type, qyc_param, pair_type, pair_bcs, pair_param)
    !
    implicit none
    !
    ! ------------------------------
    ! Output variables
    ! ------------------------------
    !
    character(len=common_length_3),             intent(out)  :: mfModel
    character(len=common_length_3),             intent(out)  :: pairModel
    character(len=common_length_2),             intent(out)  :: ffgtype
    character(len=common_length_4),             intent(out)  :: mm_type
    character(len=common_length_7),             intent(out)  :: qyc_type
    character(len=common_length_5),             intent(out)  :: pair_type
    character(len=common_length_3),             intent(out)  :: pair_bcs
!    real (kind=pr), dimension(matterBarT0All_Param_FFG),  intent(out)  :: ffg_param
    integer, dimension(matterBarT0All_Param_MM),          intent(out)  :: mm_param
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(out)  :: qyc_param
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(out)  :: pair_param
    !
    ! ------------------------------
    ! Local variables
    ! ------------------------------
    !
    ! .....................
    ! get argument
    ! .....................
    !
    integer :: num_args, ix
    character(len=20), dimension(:), allocatable :: args
    !
    ! .....................
    ! read input file
    ! .....................
    !
    character (len=common_length_max) :: mf_model, pair_model
    namelist /nml_matterBarT0All/mf_model, pair_model
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0All_read_inputs"
    !
    ! count the number of arguments passed to the code
    !
    num_args = command_argument_count()
    !
    ! check that matterBarT0AllParamMax (the parameter defining the
    ! maximum number of input parameters is larger than the
    ! number of parameters passed to the code

    if (num_args.gt.matterBarT0All_ArgMax) then
       !
       write(*,*)" code : matterBarT0AllIo.f95"
       write(*,*)" issue: number of parameters given to the code"
       write(*,*)
       write(*,*)" reason:"
       write(*,*)"    The number of parameters given as argument"
       write(*,*)"    exceed the maximum number of parameters."
       write(*,*)
       write(*,*)" solution:"
       write(*,*)"    Go to matterBarT0AllType.f95 and increase the"
       write(*,*)"    value of the parameter matterBarT0All_ArgMax"
       write(*,*)
       write(*,*)" Code stopped"
       stop
       !
    endif

    if (num_args.eq.0) then
       !
       if (lverb) &
            & write(*,*)"  read args from input file: inputs/matterBarT0All.in"
       !
       open(unit=10, file="inputs/matterBarT0All.in", status="old")
       read( unit = 10, nml = nml_matterBarT0All )
       mfModel = mf_model
       pairModel = pair_model
       close(10)
       !
       ! ======================================================
       ! Coefficients of the Mean-field
       ! ======================================================
       !
       select case (trim(adjustl(mfModel)))
          !
       case ("no_", "NO_")
          ! do nothing
       case ("ffg", "FFG")
          !
          call matterBarT0FFG_read_inputs(ffgtype)
          !
       case ("mm_", "MM_")
          !
          call matterBarT0MM_read_inputs(mm_type, mm_param)
          !
       case ("SKY")
          !
          !
       case ("HEB")
          !
          !
       case ("qyc", "QYC")
          !
          call matterBarT0Qyc_read_inputs(mm_type, mm_param, qyc_type, qyc_param)
          !
       case default
          !
          stop "matterBarT0AllIo.f95: model unrekognized"
          !
       end select
       !
       ! ======================================================
       ! Coefficients of the pairing
       ! ======================================================
       !
       select case (trim(adjustl(pair_model)))
          !
       case ("no_", "NO_")
          ! do nothing
       case ("fit", "FIT")
          !
          call matterBarT0PairFit_read_inputs(pair_type, pair_bcs, pair_param)
          !
       case ("micro", "MICRO")
          !
       end select
       !
    end if
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - exit of matterBarT0All_read_inputs"
    !
  end subroutine matterBarT0All_read_inputs
  !
  !
  subroutine matterBarT0All_setup_fname(i_coef, o_fname, i_path, i_name)
    !
    use version;
    !
    implicit none
    !
    ! input variables
    TYPE (matterBarT0All_coef),  intent(in)           :: i_coef
    character(len=50),           intent(in), optional :: i_path
    character(len=20),           intent(in), optional :: i_name
    ! output variables
    type (matterBarT0All_outfname),  intent(out) :: o_fname
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0All_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/matterBarT0All/"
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
       if (trim(adjustl(i_coef%pair_model)).eq."no_".or.trim(adjustl(i_coef%pair_model)).eq."NO_") then
          write(o_fname%name,*)trim(adjustl(i_coef%mm_type))
       elseif (trim(adjustl(i_coef%mfModel)).eq."no_".or.trim(adjustl(i_coef%mfModel)).eq."NO_") then
          write(o_fname%name,*)trim(adjustl(i_coef%pair_type)),"-",trim(adjustl(i_coef%pair_bcs))
       else
          write(o_fname%name,*)trim(adjustl(i_coef%mm_type)),"-",trim(adjustl(i_coef%pair_type)),"-",trim(adjustl(i_coef%pair_bcs))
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
    if (lverb) write(*,*)" - exit matterBarT0All_setup_fname"
    !
  end subroutine matterBarT0All_setup_fname
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  !
end module matterBarT0AllIo
