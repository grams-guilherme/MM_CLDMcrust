!
! =============================================================
!
!                        MODULE matterBarT0MMIo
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
! Latest revision - 27-03-2021
! -------------------------------------------------------------
!
module matterBarT0MMIo
  !
  use acc; use cst;
  use commType;
  use matterBarT0MMCore;
  use matterBarT0AllType;
  use matterBarT0AllCoef;
  !
  implicit none
  !
  public &
       matterBarT0MM_write_AM_py, &
       matterBarT0MM_write_AM, &
       matterBarT0MM_read_inputs
  !
  private &
       matterBarT0MM_setup_fname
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
  subroutine matterBarT0MM_write_AM_py(mm_type, mm_paramR, nDen, aDen, aOut)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_4),                     intent(in)  :: mm_type
    real (kind=pr), dimension(matterBarT0All_Param_MM), intent(in)  :: mm_paramR
    integer,                                            intent(in)  :: nDen
    real (kind=pr), dimension(nDen,2),                  intent(in)  :: aDen
    !
    ! output variables
    !
    real (kind=pr), dimension(nDen,70), intent(out) :: aOut
    !
    ! local variables
    !
    character(len=common_length_3) :: mf_model
    character(len=common_length_3) :: pair_model
    integer, dimension(matterBarT0All_Param_MM) :: mm_param
    TYPE (matterBarT0All_coef)                  :: coef
    !
    TYPE (matterBarT0All_den)                   :: den
    TYPE (matterBarT0All_thermo)                :: mattmm
    TYPE (matterBarT0All_thermo2)               :: mattmm2
    !
    real (kind=pr) :: n_nuc, d_nuc
    integer        :: iden
    real (kind=pr) :: ptest
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0All_write_AM_py"
    if (lverb) write(*,*)"mm_type:",mm_type
    !
    if (lverb) write(*,*)" - call matterBarT0All_convert_MM"
    call matterBarT0All_convert_MM(mm_paramR, mm_param)
!    mm_param(:) = int( mm_paramR(:) )
    !
    if (lverb) write(*,*)" - enter matterBarT0MM_write_AM_py"
    !
    ! set up parameters
    !
    mf_model="mm_"
    pair_model="no_"
    !
    call matterBarT0All_setup_coef(coef, mf_model, pair_model, mm_type=mm_type, mm_param=mm_param)
    !
    if (lverb) write(*,*)"nDen:",nDen
    !
    if (lverb) write(*,*)"   Asymmetric matter"
    ! The header for the output here :
    if (lverb) write(*,'(a4,22a12)')"iden", "n_nuc", "d_nuc", "kF_nuc", &
         & "n_n", "n_p", "kF_n", "kF_p", "rho_nuc", "E/A_nuc", "Esym_nuc", "Esym2_nuc", &
         & "mu_n", "mu_p", "mu_np", "P_nuc", "K_nuc", "u_n", "u_p", "cs^2_nuc", "h_nuc"
    !
    aOut(:,:) = 0.0_pr
    !
    do iden = 1, nDen
       !
       ! set the densities from the input array aDen
       !
       n_nuc = aDen(iden,1)
       d_nuc = aDen(iden,2)
       !
       call matterBarT0MM_setup_matter(n_nuc, d_nuc, .false., coef, den, mattmm, mattmm2)
       !
       if (lverb) write(*,'(i4,20f12.4)')iden, den%n_nuc, den%d_nuc, &
            & den%kF_nuc, den%n_n, den%n_p, den%kF_n, den%kF_p, &
            & mattmm%rho_nuc, mattmm%e2a_nuc, mattmm%esym_nuc, mattmm%esym2_nuc,  &
            & mattmm%mu_n, mattmm%mu_p, mattmm%mu_np, mattmm%pre_nuc, mattmm%K_nuc, &
            & mattmm%umf_n, mattmm%umf_p, mattmm%cs2_nuc, mattmm%h_nuc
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
       aOut(iden,24) = mattmm%ms_n
       aOut(iden,25) = mattmm%ms_p
       aOut(iden,26) = mattmm%umf_n
       aOut(iden,27) = mattmm%umf_p
       aOut(iden,28) = mattmm%mu_n
       aOut(iden,29) = mattmm%mu_p
       aOut(iden,30) = mattmm%mu_np
       aOut(iden,31) = mattmm%mu_u
       aOut(iden,32) = mattmm%mu_d
       aOut(iden,33) = mattmm%mu_s
       aOut(iden,34) = mattmm%nu_n
       aOut(iden,35) = mattmm%nu_p
       aOut(iden,36) = mattmm%nu_np
       aOut(iden,37) = mattmm%nu_u
       aOut(iden,38) = mattmm%nu_d
       aOut(iden,39) = mattmm%nu_s
       aOut(iden,40) = mattmm%gap_n
       aOut(iden,41) = mattmm%gap_p
       aOut(iden,42) = mattmm%gap_lowd_n
       aOut(iden,43) = mattmm%gap_lowd_p
       aOut(iden,44) = mattmm%rho_nuc
       aOut(iden,45) = mattmm%rho_b
       aOut(iden,46) = mattmm%rho_q
       aOut(iden,47) = mattmm%e2a_nuc
       aOut(iden,48) = mattmm%e2a_b
       aOut(iden,49) = mattmm%e2a_q
       aOut(iden,50) = mattmm%e2v_nuc
       aOut(iden,51) = mattmm%e2v_b
       aOut(iden,52) = mattmm%e2v_q
       aOut(iden,53) = mattmm%esym_nuc
       aOut(iden,54) = mattmm%esym2_nuc
       aOut(iden,55) = mattmm%esym_b
       aOut(iden,56) = mattmm%esym2_b
       aOut(iden,57) = mattmm%esym_q
       aOut(iden,58) = mattmm%esym2_q
       aOut(iden,59) = mattmm%pre_nuc
       aOut(iden,60) = mattmm%pre_b
       aOut(iden,61) = mattmm%pre_q
       aOut(iden,62) = mattmm%h_nuc
       aOut(iden,63) = mattmm%h_b
       aOut(iden,64) = mattmm%h_q
       aOut(iden,65) = mattmm%k_nuc
       aOut(iden,66) = mattmm%k_b
       aOut(iden,67) = mattmm%k_q
       aOut(iden,68) = mattmm%cs2_nuc
       aOut(iden,69) = mattmm%cs2_b
       aOut(iden,70) = mattmm%cs2_q
       !
       !if (den%n_nuc.gt.0.2.and.(mattmm%cs2_nuc.gt.1.0.or.mattmm%cs2_nuc.le.0.0)) exit
       !
       !if (den%n_nuc.gt.2.0) exit
       !
    enddo
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0MM_write_AM_py

  !
  ! -------------------------------------------------------------
  ! This routine calculate the meta-model EoS by looping over the
  ! density.
  ! -------------------------------------------------------------
  !  
  subroutine matterBarT0MM_write_AM(i_d_nuc,i_path,i_name)
    !
    real (kind=pr),                intent(in)  :: i_d_nuc
    character(len=50), intent(in), optional    :: i_path
    character(len=20), intent(in), optional    :: i_name
    !
    ! local variables
    !
    character(len=common_length_4)    :: mm_type
    integer, dimension(matterBarT0All_Param_MM) :: mm_param
    character(len=common_length_3)    :: mf_model
    character(len=common_length_3)    :: pair_model
    !    
    TYPE (matterBarT0All_coef)      :: coef
    !TYPE (matterBarT0MM_nep)       :: emp
    type (matterBarT0All_outfname)  :: fname

    TYPE (matterBarT0All_den)     :: den
    TYPE (matterBarT0All_thermo)  :: mattmm
    TYPE (matterBarT0All_thermo2) :: mattmm2
    !
    real (kind=pr) :: n_step
    real (kind=pr) :: nsat
    !
    real (kind=pr) :: n_nuc, ptest
    integer        :: id, iden
    !
    character (len=50) :: cbase
    character (len=1) :: cid1
    character (len=2) :: cid2
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0MM_write_AM"
    !
    ! Read inputs
    !
    call matterBarT0MM_read_inputs(mm_type,mm_param)
    !
    ! set up parameters
    !
    mf_model="mm_"
    pair_model="no_"
    !
    call matterBarT0All_setup_coef(coef,mf_model,pair_model,mm_type=mm_type,mm_param=mm_param)
    !
    ! or you can use the default storage folder and name
    !
    if (present(i_path)) then
       call matterBarT0MM_setup_fname(coef,fname,i_path,i_name)
    else
       call matterBarT0MM_setup_fname(coef,fname)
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
    open(70,file=adjustl(trim(cbase)//"-den-nuc.dat"),status="unknown")
    write(70,'(a1,a40,f10.3)')"#","Asymmetric matter with deltaN=",i_d_nuc
    write(70,'(a6,20a14)')"# iden","n_nuc","d_nuc","kFnuc","n_nuc","n_n","n_p"
    !
    ! thermodynamical properties (Baryons)
    !
    open(80,file=adjustl(trim(cbase)//"-thermo-nuc-ord3.dat"),status="unknown")
    write(80,'(a1,a40,f10.3)')"#","Asymmetric nucleonic matter with deltaN=",i_d_nuc
    write(80,'(a6,20a14)')"# iden","n/nsat","n_nuc","d_nuc","rho_B","E/A","nu_n", &
         & "nu_p","P_B","K_B","(vs/c)^2"
    !
    ! density step
    !n_step = CST_nsat / 5._pr
!    n_step = 0.01
    ! to be compatible with Odilon 
    nsat = 0.1550_pr
    n_step = nsat / 100._pr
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
       call matterBarT0MM_setup_matter(n_nuc,i_d_nuc,.false.,coef,den,mattmm,mattmm2)
       !
       ptest = -den%n_nuc*mattmm%e2a_nuc + den%n_n * mattmm%nu_n + den%n_p * mattmm%nu_p
       !
       if (lverb) write(*,'(i4,13f14.4)')iden, den%n_nuc, mattmm%e2a_nuc, &
            & mattmm%pre_nuc, ptest, mattmm%cs2_nuc, mattmm%esym_nuc, mattmm%esym2_nuc, &
            & mattmm%K_nuc, mattmm%mu_n, mattmm%mu_p, mattmm%umf_n
       !
       write(70,'(i6,20f14.3)')iden,den%n_nuc, den%d_nuc, den%kF_nuc, den%n_nuc, &
            & den%n_n, den%n_p
       write(80,'(i6,20f14.5)')iden,den%n_nuc/nsat, den%n_nuc, den%d_nuc, &
            & mattmm%rho_nuc, mattmm%e2a_nuc, mattmm%nu_n, mattmm%nu_p, mattmm%pre_nuc, &
            & mattmm%K_nuc, mattmm%cs2_nuc
       !
       !if (den%n_nuc.gt.0.2.and.(mattmm%cs2_nuc.gt.1.0.or.mattmm%cs2_nuc.le.0.0)) exit
       !
       !if (den%n_nuc.gt.0.62) exit
       if (den%n_nuc.gt.1.5) exit
       !if (den%n_nuc.gt.2.0) exit
       !
    enddo
    !
    close(70); close(80);
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0MM_write_AM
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
  subroutine matterBarT0MM_read_inputs(mm_type,mm_eparam)
    !
    implicit none
    !
    ! ------------------------------
    ! Output variables
    ! ------------------------------
    !
    character(len=common_length_4),    intent(out) :: mm_type
    integer, dimension(matterBarT0All_Param_MM), intent(out) :: mm_eparam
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
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0MM_read_inputs"
    !
    ! count the number of arguments passed to the code
    !
    num_args = command_argument_count()
    !
    ! check that matterBarT0_param_max (the parameter defining the
    ! maximum number of input parameters is larger than the
    ! number of parameters passed to the code
    !
    if (num_args.gt.matterBarT0All_ArgMax_MM) then
       !
       write(*,*)" code : matterBarT0MMIo.f95"
       write(*,*)" issue: number of parameters given to the code"
       write(*,*)
       write(*,*)" reason:"
       write(*,*)"    The number of parameters given as argument"
       write(*,*)"    exceed the maximum number of parameters."
       write(*,*)
       write(*,*)" solution:"
       write(*,*)"    Go to matterBarT0AllType.f95 and increase the"
       write(*,*)"    value of the parameter matterBarT0All_ArgMax_MM"
       write(*,*)
       write(*,*)" Code stopped"
       stop
       !
    endif
    !
    if (num_args.eq.0) then
       !
       if (lverb) &
            & write(*,*)"  read args from input file: inputs/matterBarT0MM.in"
       !
       open(unit=10, file="inputs/matterBarT0MM.in", status="old")
       read(10,*)mm_type,mm_eparam(:)
       close(10)
       !
    else if (num_args.eq.matterBarT0All_ArgMax_MM) then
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
       read(args(1),'(a4)')mm_type
       do ix = 1, matterBarT0All_Param_MM
          read(args(ix+1),'(i8)')mm_eparam(ix)
       enddo
       !
       deallocate(args)
       !
    else
       !
       write(*,*)" code : matterBarT0MMIo.f95"
       write(*,*)" issue: number of parameters given to the code"
       write(*,*)"        does not match with 0 or matterBarT0All_Param_MM"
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
    if (lverb_inp) write(*,*)"   Input parameters (matterBarT0MMIo.f05):"
    if (lverb_inp) write(*,*)"     mm_type:",mm_type
    if (lverb_inp) write(*,'("     mm_eparam():",15i8)')mm_eparam(1:5)
    if (lverb_inp) write(*,'("     mm_eparam():",15i8)')mm_eparam(6:10)
    if (lverb_inp) write(*,'("     mm_eparam():",15i8)')mm_eparam(11:12)
    if (lverb_inp) write(*,'("     mm_eparam():",15i8)')mm_eparam(13:17)
    if (lverb_inp) write(*,'("     mm_eparam():",15i8)')mm_eparam(18:19)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - exit matterBarT0MM_read_inputs"
    !
  end subroutine matterBarT0MM_read_inputs
  !
  ! -------------------------------------------------------------
  ! This routine set up the file name
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0MM_setup_fname(i_coef, o_fname, i_path, i_name)
    !
    use version;
    !
    implicit none
    !
    ! input variables
    type (matterBarT0All_coef), intent(in)  :: i_coef
    character(len=50), intent(in), optional :: i_path
    character(len=20), intent(in), optional :: i_name
    ! output variables
    type (matterBarT0All_outfname),  intent(out) :: o_fname
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0MM_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/matterBarT0MM/"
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
    if (lverb) write(*,*)'mm_type:',i_coef%mm_type
    if (present(i_path)) then
       write(o_fname%name,*)trim(adjustl(i_name))
    else
       write(o_fname%name,*)trim(adjustl(i_coef%mm_type))
!       if (i_coef%type.eq."mmpo".or.i_coef%type.eq."MMPO") write(o_fname%name,*)"nuc-mm-po"
!       if (i_coef%type.eq."mmnr".or.i_coef%type.eq."MMNR") write(o_fname%name,*)"nuc-mm-nr"
!       if (i_coef%type.eq."mmrl".or.i_coef%type.eq."MMRL") write(o_fname%name,*)"nuc-mm-rl"
    endif
    !
    if (lverb) write(*,*)"   fname_name: ",trim(o_fname%name),"."
    !
    !write(o_fname%full,'(a28,a9)')o_fname%path,o_fname%name
    write(o_fname%full,*)trim(adjustl(o_fname%path))//trim(adjustl(o_fname%name))
    !
    if (lverb) write(*,*)"   fname_full:",trim(o_fname%full),"."
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0MM_setup_fname
  !
  !
end module matterBarT0MMIo
