!
! =============================================================
!
!                        MODULE EOST0BARQYCIO
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!  Calculate the equation of state for the Quarkyonic model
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
module matterBarT0QycIo
  !
  use acc; use cst;
  use commType;
  use matterBarT0QycCore;
  use matterBarT0MMCore;
  use matterBarT0AllCoef;
  use matterBarT0AllType;
  !
  implicit none
  !
  public &
       matterBarT0Qyc_write_AM_py, &
       matterBarT0Qyc_write_AM, &
       matterBarT0Qyc_read_inputs
  !
  private &
       matterBarT0Qyc_setup_fname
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
  ! This routine calculate the Qyc EoS for densities given
  ! in aDen.
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0Qyc_write_AM_py(mm_type, mm_paramR, qyc_type,chempot_version, qyc_paramR, nDen, aDen, aOut)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_4),            intent(in) :: mm_type
    character(len=common_length_7),            intent(in) :: qyc_type  
    character (len=common_length_7),           intent(in) :: chempot_version
    real (kind=pr), dimension(matterBarT0All_Param_MM),  intent(in) :: mm_paramR
    real (kind=pr), dimension(matterBarT0All_Param_Qyc), intent(in) :: qyc_paramR
    integer,                                             intent(in) :: nDen
    real (kind=pr), dimension(nDen,2),                   intent(in) :: aDen
    !
    ! output variables
    !
    real (kind=pr), dimension(nDen,70), intent(out) :: aOut
    !
    ! local variables
    !
    character(len=common_length_3)        :: mf_model
    character(len=common_length_3)        :: pair_model
    integer, dimension(matterBarT0All_Param_MM)  :: mm_param
    integer, dimension(matterBarT0All_Param_Qyc) :: qyc_param
    TYPE (matterBarT0All_coef)                      :: coef
    !
    TYPE (matterBarT0All_den)        :: den
    !
    TYPE (matterBarT0All_thermo)   :: mattqyc
    !
    real (kind=pr) :: n_nuc, d_nuc
    integer        :: iden
    real (kind=pr) :: ptest
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0Qyc_write_AM_py"
    !
    call matterBarT0All_convert_MM(mm_paramR, mm_param)
    !mm_param(:) = int( mm_paramR(:) )
    !qyc_param(:) = int( qyc_paramR(:) )
    !
    ! set up parameters
    !
    mf_model="qyc"
    pair_model="no_"
    !
    ! set up coefficients
    !
    call matterBarT0All_setup_coef(coef,mf_model,pair_model,mm_type=mm_type,mm_param=mm_param,&
         & qyc_type=qyc_type,chempot_version = chempot_version,qyc_param=qyc_paramR)
    !
    ! Calculate EOS
    !
    if (lverb) write(*,*)"nDen:",nDen
    !
    if (lverb) write(*,*)"   Asymmetric matter"
    !
    ! The header for the output here :
    !
    !if (lverb) write(*,'(a4,22a12)')"iden", "n_nuc", "e2a_b", "pre_b", &
    !     & "cs2_b", "esym_b", "esym2_b", "K_b", "mu_n", "mu_p", "umf_n"
    !
    do iden = 1, nDen
       !
       ! set the densities from the input array aDen
       !
       n_nuc = aDen(iden,1)
       d_nuc = aDen(iden,2)
       !
       call matterbarT0Qyc_setup_matter(n_nuc,d_nuc,.false.,coef,den,mattqyc)
       !
       !if (lverb) write(*,'(i4,13f14.4)')iden, den%n_b, mattqyc%e2a_b, &
       !     & mattqyc%pre_b, mattqyc%cs2_b, mattqyc%esym_b, mattqyc%esym2_b, mattqyc%K_b, &
       !     & mattqyc%mu_n, mattqyc%mu_p, mattqyc%umf_n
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
       aOut(iden,24) = mattqyc%ms_n
       aOut(iden,25) = mattqyc%ms_p
       aOut(iden,26) = mattqyc%umf_n
       aOut(iden,27) = mattqyc%umf_p
       aOut(iden,28) = mattqyc%mu_n
       aOut(iden,29) = mattqyc%mu_p
       aOut(iden,30) = mattqyc%mu_np
       aOut(iden,31) = mattqyc%mu_u
       aOut(iden,32) = mattqyc%mu_d
       aOut(iden,33) = mattqyc%mu_s
       aOut(iden,34) = mattqyc%nu_n
       aOut(iden,35) = mattqyc%nu_p
       aOut(iden,36) = mattqyc%nu_np
       aOut(iden,37) = mattqyc%nu_u
       aOut(iden,38) = mattqyc%nu_d
       aOut(iden,39) = mattqyc%nu_s
       aOut(iden,40) = mattqyc%gap_n
       aOut(iden,41) = mattqyc%gap_p
       aOut(iden,42) = mattqyc%gap_lowd_n
       aOut(iden,43) = mattqyc%gap_lowd_p
       aOut(iden,44) = mattqyc%rho_nuc
       aOut(iden,45) = mattqyc%rho_b
       aOut(iden,46) = mattqyc%rho_q
       aOut(iden,47) = mattqyc%e2a_nuc
       aOut(iden,48) = mattqyc%e2a_b
       aOut(iden,49) = mattqyc%e2a_q
       aOut(iden,50) = mattqyc%e2v_nuc
       aOut(iden,51) = mattqyc%e2v_b
       aOut(iden,52) = mattqyc%e2v_q
       aOut(iden,53) = mattqyc%esym_nuc
       aOut(iden,54) = mattqyc%esym2_nuc
       aOut(iden,55) = mattqyc%esym_b
       aOut(iden,56) = mattqyc%esym2_b
       aOut(iden,57) = mattqyc%esym_q
       aOut(iden,58) = mattqyc%esym2_q
       aOut(iden,59) = mattqyc%pre_nuc
       aOut(iden,60) = mattqyc%pre_b
       aOut(iden,61) = mattqyc%pre_q
       aOut(iden,62) = mattqyc%h_nuc
       aOut(iden,63) = mattqyc%h_b
       aOut(iden,64) = mattqyc%h_q
       aOut(iden,65) = mattqyc%k_nuc
       aOut(iden,66) = mattqyc%k_b
       aOut(iden,67) = mattqyc%k_q
       aOut(iden,68) = mattqyc%cs2_nuc
       aOut(iden,69) = mattqyc%cs2_b
       aOut(iden,70) = mattqyc%cs2_q
       !
       !if (den%n_b.gt.0.2.and.(mattqyc%cs2_b.gt.1.0.or.mattqyc%cs2_b.le.0.0)) exit
       !
       !if (den%n_b.gt.2.0) exit
       !
    enddo
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0Qyc_write_AM_py

  !
  !
  subroutine matterBarT0Qyc_write_AM(i_d_nuc,i_path,i_name)
    !
    real (kind=pr),    intent(in)                 :: i_d_nuc
    character(len=50), intent(in), optional       :: i_path
    character(len=20), intent(in), optional       :: i_name
    !
    ! local variables
    !
    character(len=common_length_4)     :: mm_type
    character(len=common_length_7)     :: qyc_type
    character (len=common_length_7)    :: chempot_version
    integer, dimension(matterBarT0All_Param_MM)  :: mm_param
    !integer, dimension(matterBarT0All_Param_Qyc) :: qyc_param
    real (kind=pr), dimension(matterBarT0All_Param_Qyc) :: qyc_paramR
    character(len=common_length_3)     :: mf_model
    character(len=common_length_3)     :: pair_model
    !
    TYPE (matterBarT0All_coef)       :: coef
    type (matterBarT0All_outfname)  :: fname
    !
    TYPE (matterBarT0All_den)      :: den
    TYPE (matterBarT0All_thermo)   :: mattqyc
    !
    real (kind=pr) :: n_step
    !
    real (kind=pr) :: n_nuc
    integer        :: id, iden, iden2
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
    !
    !
    !
    if (lverb) write(*,*)" - enter matterBarT0Qyc_write_AM"
    !
    ! Read inputs
    !
    call matterBarT0Qyc_read_inputs(mm_type,mm_param,qyc_type,qyc_paramR)
    !
    ! set up parameters
    !
    mf_model="qyc"
    pair_model="no_"
    chempot_version = "thermo_"
    !
    call matterBarT0All_setup_coef(coef,mf_model,pair_model,mm_type=mm_type,mm_param=mm_param,&
         & qyc_type=qyc_type,qyc_param=qyc_paramR)
    !
    ! you can use the default storage folder and name
    !
    if (present(i_path)) then
       call matterBarT0Qyc_setup_fname(coef,fname,i_path,i_name)
    else
       call matterBarT0Qyc_setup_fname(coef,fname)
    endif
    !
    ! set-up the asymmetry parameter
    !
    id = nint( i_d_nuc * 10.0 )
    !
    if (id.lt.10.and.id.gt.(-10)) then
       write(cid1,'(i1)')id
       write(cbase,*)trim(adjustl(fname%full)),"-dn0",cid1
    else
       write(cid2,'(i2)')id
       write(cbase,*)trim(adjustl(fname%full)),"-dn",cid2
    endif
    if (lverb) write(*,*)" - cbase:",trim(adjustl(cbase)),"."
    !
    if (lverb) write(*,*)"   Asymmetric matter with deltaN=",i_d_nuc
    if (lverb) write(*,'(a4,12a14)')"iden","n_nuc","E/A","P","cs^2", &
         & "Esym","Esym2","K","mun","mup","u_n"
    !
    ! densities (nucleonic)
    !
    open(70,file=adjustl(trim(cbase)//"-den-nuc.dat"),status="unknown")
    write(70,'(a1,a40,f10.3)')"#","Asymmetric quarkyonic matter with deltaN=",i_d_nuc
    write(70,'(a6,20a14)')"# iden","n_nuc","d_nuc","kFnuc","n_nuc","n_n","n_p","n_e","n_muon","dq","n_q","n_u","n_d"
    !
    ! densities (quarkyonic)
    !
    open(71,file=adjustl(trim(cbase)//"-den-qyc.dat"),status="unknown")
    write(71,'(a1,a40,f10.3)')"#","Asymmetric quarkyonic matter with deltaN=",i_d_nuc
    write(71,'(a6,20a14)')"# iden","n_B","dq","kFq","n_q","n_u","n_d"
    !
    ! thermodynamical properties (quarkyonic)
    !
    open(80,file=adjustl(trim(fname%full)//"-thm-qyc.dat"),status="unknown")
    write(80,'(a1,a40,f10.3)')"#","Asymmetric quarkyonic matter with deltaN=",i_d_nuc
    write(80,'(a6,20a14)')"# iden","n_b","d_nuc","rho_b","E/A","mu_n",&
            & "mu_np","pre_b","K_b","(vs/c)^2"
    !
    ! density step
    n_step = 0.1 !CST_nsat / 5._pr
    iden = 0
    !
    do 
       !
       iden = iden + 1
       if (iden.gt.matterBarT0All_nden) then
          write(*,*)"iden:",iden
          write(*,*)"matterBarT0All_nden",matterBarT0All_nden
          stop ("code interrupted: increase matterBarT0All_nden")
       endif
       n_nuc = iden * n_step
       !
       call matterBarT0Qyc_setup_matter(n_nuc,i_d_nuc,.false.,coef,den,mattqyc)
       !
       if (lverb) write(*,'(i4,13f14.4)')iden, den%n_b, mattqyc%e2a_b, &
            & mattqyc%pre_b, mattqyc%cs2_b, mattqyc%esym_b, mattqyc%esym2_b, mattqyc%K_b, &
            & mattqyc%mu_n, mattqyc%mu_p, mattqyc%umf_n
       !
       write(70,'(i6,20f14.3)')iden,den%n_nuc, den%d_nuc, den%kf_nuc, den%n_nuc, &
            & den%n_n, den%n_p
       !
       write(71,'(i6,20f14.3)')iden,den%n_b, den%d_q, den%kf_q, den%n_q, &
            & den%n_u, den%n_d
       !
       write(80,'(i6,20f14.3)')iden,den%n_b, den%d_nuc, &
            & mattqyc%rho_b, mattqyc%e2a_b, mattqyc%mu_n, mattqyc%mu_p, mattqyc%pre_b, &
            & mattqyc%K_b, mattqyc%cs2_b
       !
       !if (den%n_b.gt.0.2.and.(mattqyc%cs2_b.gt.1.0.or.mattqyc%cs2_b.le.0.0)) exit
       !
       if (den%n_b.gt.2.0) exit
       !
    enddo
    !
    close(70); close(71); close(80);
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0Qyc_write_AM
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  ! ======================================================
  ! ======================================================
  ! Read inputs in file or as arguments
  !
  ! ======================================================
  ! ======================================================
  !
  subroutine matterBarT0Qyc_read_inputs(mm_type,mm_param,qyc_type,qyc_param)
    !
    implicit none
    !
    ! ------------------------------
    ! Output variables
    ! ------------------------------
    !
    character(len=common_length_4),      intent(out) :: mm_type
    character(len=common_length_7),      intent(out) :: qyc_type
    integer, dimension(matterBarT0All_Param_MM),   intent(out) :: mm_param
    real (kind=pr), dimension(matterBarT0All_Param_Qyc),  intent(out) :: qyc_param
    !
    ! ------------------------------
    ! Local variables
    ! ------------------------------
    ! *********************************************
    ! WARNING : chempot_version not supported. Should be updated
    ! *********************************************
    !
    ! .....................
    ! get argument
    ! .....................
    !
    integer :: num_args, ix
    character(len=20), dimension(:), allocatable :: args
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0Qyc_read_inputs"
    !
    ! count the number of arguments passed to the code
    !
    num_args = command_argument_count()
    !
    ! check that matterBarT0_param_max (the parameter defining the
    ! maximum number of input parameters is larger than the
    ! number of parameters passed to the code
    !
    if (num_args.gt.matterBarT0All_ArgMax_Qyc) then
       !
       write(*,*)" code : matterBarT0QycIo.f95"
       write(*,*)" issue: number of parameters given to the code"
       write(*,*)
       write(*,*)" reason:"
       write(*,*)"    The number of parameters given as argument"
       write(*,*)"    exceed the maximum number of parameters."
       write(*,*)
       write(*,*)" solution:"
       write(*,*)"    Go to matterBarT0AllType.f95 and increase the"
       write(*,*)"    value of the parameter matterBarT0All_Param_Qyc"
       write(*,*)
       write(*,*)" Code stopped"
       stop
       !
    endif
    !
    if (num_args.eq.0) then
       !
       if (lverb) &
            & write(*,*)"  read args from input file: inputs/matterBarT0Qyc.in"
       !
       open(unit=10, file="inputs/matterBarT0Qyc.in", status="old")
       read(10,*)qyc_type,qyc_param(:)
       close(10)
       write(*,*)qyc_type
       write(*,*)qyc_param(:)
       !
       if (lverb) &
            & write(*,*)"  read args from input file: ../inputs/matterBarT0MM.in"
       !
       open(unit=10, file="../inputs/matterBarT0MM.in", status="old")
       read(10,*)mm_type,mm_param(:)
       close(10)
       write(*,*)mm_type
       write(*,*)mm_param(:)
       !
    else if (num_args.eq.matterBarT0All_ArgMax_Qyc) then
       !
       if (lverb) write(*,*)"  read args from prompt"
       !
       allocate(args(num_args))
       !
       do ix = 1, num_args
          call get_command_argument(ix,args(ix))
       end do
       if (lverb) write(*,*)"  args():",args(:)
       !
       read(args(1),'(a5)')qyc_type
       read(args(2),'(a4)')mm_type
       do ix = 1, matterBarT0All_Param_MM
          read(args(ix+2),'(i8)')mm_param(ix)
       enddo
       do ix = 1, matterBarT0All_Param_Qyc
          read(args(ix+2+matterBarT0All_Param_MM),'(i8)')qyc_param(ix)
       enddo
       !
       deallocate(args)
       !
    else
       !
       write(*,*)" code : matterBarT0AllType.f95"
       write(*,*)" issue: number of parameters given to the code"
       write(*,*)"        does not match with 0 or matterBarT0All_ParamQyc"
       write(*,*)
       write(*,*)" reason:"
       write(*,*)"    Mismatch"
       write(*,*)
       write(*,*)" solution:"
       write(*,*)"    - check the input list"
       write(*,*)
       write(*,*)" Code stopped"
       stop
       !
    endif
    !
    ! write on the screen the values of the input parameters
    !
    if (lverb_inp) write(*,*)"   Input parameters (matterBarT0QycIo.f95):"
    if (lverb_inp) write(*,*)"     qyc_type:",qyc_type
    if (lverb_inp) write(*,*)"     mm_type :",mm_type
    if (lverb_inp) write(*,'("     qyc_param():",15i8)')qyc_param(1:2)
    if (lverb_inp) write(*,'("     mm_param():",15i8)')mm_param(1:5)
    if (lverb_inp) write(*,'("     mm_param():",15i8)')mm_param(6:10)
    if (lverb_inp) write(*,'("     mm_param():",15i8)')mm_param(11:12)
    if (lverb_inp) write(*,'("     mm_param():",15i8)')mm_param(13:17)
    if (lverb_inp) write(*,'("     mm_param():",15i8)')mm_param(18:19)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0Qyc_read_inputs
  !
  ! -------------------------------------------------------------
  ! This routine set up the file name
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0Qyc_setup_fname(i_coef, o_fname, i_path, i_name)
    !
    use version;
    !
    implicit none
    !
    ! input variables
    type (matterBarT0All_coef),    intent(in)    :: i_coef
    character(len=50), intent(in), optional      :: i_path
    character(len=20), intent(in), optional      :: i_name
    ! output variables
    type (matterBarT0All_outfname),  intent(out) :: o_fname
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0Qyc_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/matterBarT0Qyc/"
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
    if (lverb) write(*,*)'Qyc type:',i_coef%qyc_type
    if (present(i_path)) then
       write(o_fname%name,*)trim(adjustl(i_name))
    else
       write(o_fname%name,*)trim(adjustl(i_coef%mm_type)),"-",trim(adjustl(i_coef%qyc_type))
!       select case (trim(adjustl(i_coef%mm_type)))
!       case("mmpo","MMPO")
!          write(o_fname%name,*)i_coef%qyc_type,"-mm-po"
!       case("mmnr","MMNR")
!          write(o_fname%name,*)i_coef%qyc_type,"-mm-nr"
!       case("mmrl","MMRL")
!          write(o_fname%name,*)i_coef%qyc_type,"-mm-rl"
!       end select
    endif
    !
    if (lverb) write(*,*)"   fname_type:",trim(o_fname%name),"."
    !
    write(o_fname%full,*)trim(adjustl(o_fname%path))//trim(adjustl(o_fname%name))
    !
    if (lverb) write(*,*)"   fname_full:",trim(o_fname%full),"."
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0Qyc_setup_fname
  !
  !
end module matterBarT0QycIo
