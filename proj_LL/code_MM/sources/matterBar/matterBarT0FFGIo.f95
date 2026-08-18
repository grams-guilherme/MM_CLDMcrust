! =============================================================
!
!                        MODULE EOST0BARFFGIO
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!  Compute the free Fermi gas (FFG) equation of state.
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

module matterBarT0FFGIo

  use acc; use cst;
  use commType;
  use matterBarT0FFGCore;
  use matterFFGT0Type;
  use matterBarT0AllCoef;
  use matterBarT0AllType;

  implicit none

  public &
       matterBarT0FFG_write_AM_py, &
       matterBarT0FFG_write_AM, &
       matterBarT0FFG_read_inputs

  private &
       matterBarT0FFG_setup_fname

contains
  !
  ! *************************************************************
  ! *************************************************************
  !                     PUBLIC SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  ! -------------------------------------------------------------
  ! This routine calculate the FFG EoS for densities given
  ! in aDen.
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0FFG_write_AM_py(ffgtype, nDen, aDen, aOut)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_2),    intent(in)  :: ffgtype
    integer,                           intent(in)  :: nDen
    real (kind=pr), dimension(nDen,2), intent(in)  :: aDen
    !
    ! output variables
    !
    real (kind=pr), dimension(nDen,70), intent(out) :: aOut
    !
    ! local variables
    !
    character(len=common_length_3) :: mf_model
    character(len=common_length_3) :: pair_model
    type (matterBarT0All_coef)     :: coef
    TYPE (matterBarT0All_den)      :: den
    TYPE (matterBarT0All_thermo)   :: mattffg
    !
    real (kind=pr) :: n_step, den2
    !
    real (kind=pr) :: n_nuc, d_nuc
    integer        :: iden
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0FFG_write_AM_py"
    !write(*,*)"ffgtype:",ffgtype
    !
    ! set up parameters
    !
    mf_model="ffg"
    pair_model="no_"
    !
    call matterBarT0All_setup_coef(coef, mf_model, pair_model, ffgtype=ffgtype)
    !
    if (lverb) write(*,*)"nDen:",nDen
    !
    if (lverb) write(*,*)"   Asymmetric matter"
    ! The header for the output here :
    if (lverb) write(*,'(a4,22a12)')"iden", "n_nuc", "d_nuc", "kF_nuc", &
         & "n_n", "n_p", "kF_n", "kF_p", "rho_nuc", "E/A_nuc", "Esym_nuc", "Esym2_nuc", &
         & "mu_n", "mu_p", "mu_np", "P_nuc", "K_nuc", "u_n", "u_p", "cs^2_nuc"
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
       call matterBarT0FFG_setup_matter(n_nuc, d_nuc, coef, den, mattffg)
       !
       if (lverb) write(*,'(i4,22f12.4)')iden, den%n_nuc, den%d_nuc, den%kF_nuc, den%n_n, &
            & den%n_p, den%kF_n, den%kF_p, mattffg%rho_nuc, mattffg%e2a_nuc, mattffg%esym_nuc, &
            & mattffg%esym2_nuc, mattffg%mu_n, mattffg%mu_p, mattffg%mu_np, mattffg%pre_nuc, &
            & mattffg%k_nuc, mattffg%umf_n, mattffg%umf_p, mattffg%cs2_nuc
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
       aOut(iden,24) = mattffg%ms_n
       aOut(iden,25) = mattffg%ms_p
       aOut(iden,26) = mattffg%umf_n
       aOut(iden,27) = mattffg%umf_p
       aOut(iden,28) = mattffg%mu_n
       aOut(iden,29) = mattffg%mu_p
       aOut(iden,30) = mattffg%mu_np
       aOut(iden,31) = mattffg%mu_u
       aOut(iden,32) = mattffg%mu_d
       aOut(iden,33) = mattffg%mu_s
       aOut(iden,34) = mattffg%nu_n
       aOut(iden,35) = mattffg%nu_p
       aOut(iden,36) = mattffg%nu_np
       aOut(iden,37) = mattffg%nu_u
       aOut(iden,38) = mattffg%nu_d
       aOut(iden,39) = mattffg%nu_s
       aOut(iden,40) = mattffg%gap_n
       aOut(iden,41) = mattffg%gap_p
       aOut(iden,42) = mattffg%gap_lowd_n
       aOut(iden,43) = mattffg%gap_lowd_p
       aOut(iden,44) = mattffg%rho_nuc
       aOut(iden,45) = mattffg%rho_b
       aOut(iden,46) = mattffg%rho_q
       aOut(iden,47) = mattffg%e2a_nuc
       aOut(iden,48) = mattffg%e2a_b
       aOut(iden,49) = mattffg%e2a_q
       aOut(iden,50) = mattffg%e2v_nuc
       aOut(iden,51) = mattffg%e2v_b
       aOut(iden,52) = mattffg%e2v_q
       aOut(iden,53) = mattffg%esym_nuc
       aOut(iden,54) = mattffg%esym2_nuc
       aOut(iden,55) = mattffg%esym_b
       aOut(iden,56) = mattffg%esym2_b
       aOut(iden,57) = mattffg%esym_q
       aOut(iden,58) = mattffg%esym2_q
       aOut(iden,59) = mattffg%pre_nuc
       aOut(iden,60) = mattffg%pre_b
       aOut(iden,61) = mattffg%pre_q
       aOut(iden,62) = mattffg%h_nuc
       aOut(iden,63) = mattffg%h_b
       aOut(iden,64) = mattffg%h_q
       aOut(iden,65) = mattffg%k_nuc
       aOut(iden,66) = mattffg%k_b
       aOut(iden,67) = mattffg%k_q
       aOut(iden,68) = mattffg%cs2_nuc
       aOut(iden,69) = mattffg%cs2_b
       aOut(iden,70) = mattffg%cs2_q
       !
       !if (den%n_nuc.gt.0.2.and.(mattffg%cs2_nuc.gt.1.0.or.mattffg%cs2_nuc.le.0.0)) exit
       !
       !if (den%n_nuc.gt.2.0) exit
       !
    enddo
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - exit matterBarT0FFG_write_AM_py"
    !
  end subroutine matterBarT0FFG_write_AM_py

  !
  ! -------------------------------------------------------------
  ! This routine calculate the FFG EoS by looping over the
  ! density.
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0FFG_write_AM(i_d_nuc,i_path,i_name)
    !
    implicit none
    !
    real (kind=pr),    intent(in)           :: i_d_nuc
    character(len=50), intent(in), optional :: i_path
    character(len=20), intent(in), optional :: i_name
    !
    ! local variables
    !
    character(len=common_length_2) :: ffgtype
    character(len=common_length_3) :: mf_model
    character(len=common_length_3) :: pair_model
    TYPE (matterBarT0All_coef)      :: coef
    !TYPE (matterBarT0FFG_nep)       :: emp
    TYPE (matterBarT0All_outfname)  :: fname
    !
    TYPE (matterBarT0All_den)      :: den
    TYPE (matterBarT0All_thermo)   :: mattffg
    !
    real (kind=pr) :: n_step
    !
    real (kind=pr) :: n_nuc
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
    if (lverb) write(*,*)"- enter matterBarT0FFG_write_AM"
    !
    ! Read inputs
    !
    call matterBarT0FFG_read_inputs(ffgtype)
    !
    ! set up parameters
    !
    mf_model="ffg"
    pair_model="no_"
    call matterBarT0All_setup_coef(coef,mf_model,pair_model,ffgtype=ffgtype)
    !
    ! or you can use the default storage folder and name
    !
    if (present(i_path)) then
       call matterBarT0FFG_setup_fname(coef,fname,i_path,i_name)
    else
       call matterBarT0FFG_setup_fname(coef,fname)
    endif
    !
    ! set-up the asymmetry parameter
    !
    id = nint( i_d_nuc * 10.0 )
    if (id.lt.10.and.id.gt.(-10)) then
       write(cid1,'(i1)')id
       write(cbase,*)trim(adjustl(fname%full)),"-dn0",cid1
!       write(cbase,'(a40,a4,i1)')trim(adjustl(fname%full)),"-dn0",id
    else
       write(cid2,'(i2)')id
       write(cbase,*)trim(adjustl(fname%full)),"-dn",cid2
!       write(cbase,'(a40,a4,i2)')trim(adjustl(fname%full)),"-dn",id
    endif
    if (lverb) write(*,*)" - cbase:",trim(adjustl(cbase)),"."
    !
    write(*,*)"   Asymmetric matter with deltaN=",i_d_nuc
    write(*,'(a4,12a14)')"iden","density","E/A","P","cs^2","Esym","Esym2","K","mun",&
         & "mup","u_n"
    !
    ! densities (baryons)
    !
    open(70,file=adjustl(trim(cbase)//"-den-bar.dat"),status="unknown")
    write(70,'(a1,a40,f10.3)')"#","Asymmetric quarkyonic matter with deltaN=",i_d_nuc
    write(70,'(a6,20a14)')"# iden","n_nuc","d_nuc","kFnuc","n_nuc","n_n","n_p"
    !
    ! thermodynamical properties (baryons)
    !
    open(80,file=adjustl(trim(cbase)//"-thm-bar.dat"),status="unknown")
    write(80,'(a1,a40,f10.3)')"#","Asymmetric nucleonic matter with deltaN=",i_d_nuc
    write(80,'(a6,20a14)')"# iden","n_nuc","d_nuc","rho_nuc","E/A","mu_n", &
         & "mu_np","P_nuc","K_nuc","(vs/c)^2"
    !
    ! density step
    n_step = CST_nsat / 5._pr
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
       call matterBarT0FFG_setup_matter(n_nuc,i_d_nuc,coef,den,mattffg)
       !
       if (lverb) write(*,'(i4,13f14.4)')iden, den%n_nuc, mattffg%e2a_nuc, &
            & mattffg%pre_nuc, mattffg%cs2_nuc, mattffg%esym_nuc, mattffg%esym2_nuc, &
            & mattffg%K_nuc, mattffg%mu_n, mattffg%mu_p, mattffg%umf_n
       !
       write(70,'(i6,20f14.3)')iden,den%n_nuc, den%d_nuc, den%kF_nuc, den%n_nuc, &
            & den%n_n, den%n_p
       write(80,'(i6,20f14.3)')iden,den%n_nuc, den%d_nuc, &
            & mattffg%rho_nuc, mattffg%e2a_nuc, mattffg%mu_n, mattffg%mu_p, mattffg%pre_nuc, &
            & mattffg%K_nuc, mattffg%cs2_nuc
       !
       if (den%n_nuc.gt.0.2.and.(mattffg%cs2_nuc.gt.1.0.or.mattffg%cs2_nuc.le.0.0)) exit
       !
       if (den%n_nuc.gt.2.0) exit
       !
    enddo
    !
    close(70); close(80);
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
    if (lverb) write(*,*)"- leave matterBarT0FFG_write_AM"
    !
  end subroutine matterBarT0FFG_write_AM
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
  subroutine matterBarT0FFG_read_inputs(ffgtype)
    !
    implicit none
    !
    ! ------------------------------
    ! Output variables
    ! ------------------------------
    !
    character(len=common_length_2), intent(out) :: ffgtype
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
    if (lverb) write(*,*)" - enter matterBarT0FFG_read_inputs"
    !
    ! count the number of arguments passed to the code
    !
    num_args = command_argument_count()
    !
    ! check that matterBarT0_param_max (the parameter defining the
    ! maximum number of input parameters is larger than the
    ! number of parameters passed to the code
    !
    if (num_args.gt.matterBarT0All_ArgMax_FFG) then
       !
       write(*,*)" code : matterBarT0FFGMod.f95"
       write(*,*)" issue: number of parameters given to the code"
       write(*,*)
       write(*,*)" reason:"
       write(*,*)"    The number of parameters given as argument"
       write(*,*)"    exceed the maximum number of parameters."
       write(*,*)
       write(*,*)" solution:"
       write(*,*)"    Go to matterBarT0FFGType.f95 and increase the"
       write(*,*)"    value of the parameter matterBarT0All_ArgMax_FFG"
       write(*,*)
       write(*,*)" Code stopped"
       stop
       !
    endif
    !
    if (num_args.eq.0) then
       !
       if (lverb) &
            & write(*,*)"  read args from input file: ../inputs/matterBarT0FFG.in"
       !
       open(unit=10, file="inputs/matterBarT0FFG.in", status="old")
       read(10,*)ffgtype
       close(10)
       !
    else if (num_args.eq.matterBarT0All_ArgMax_FFG) then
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
       read(args(1),*)ffgtype
       !
       deallocate(args)
       !
    else
       !
       write(*,*)" code : matterBarT0FFGIo.f95"
       write(*,*)" issue: number of parameters given to the code"
       write(*,*)"        does not match with 0 or matterBarT0All_ParamMax_FFG"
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
    if (lverb_inp) write(*,*)"   Input parameters (matterBatT0FFGIo.f95):"
    if (lverb_inp) write(*,*)"      ffgtype:",ffgtype
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0FFG_read_inputs
  ! 
  ! -------------------------------------------------------------
  ! This routine setup the output file name
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0FFG_setup_fname(i_coef,o_fname,i_path,i_name)
    !
    use version;
    !
    implicit none
    !
    ! output variables
    type (matterBarT0All_coef), intent(in)  :: i_coef
    character(len=50), intent(in), optional :: i_path
    character(len=20), intent(in), optional :: i_name
    type (matterBarT0All_outfname),  intent(out) :: o_fname
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0FFG_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/matterBarT0FFG/"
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
       !
       write(o_fname%name,*)trim(adjustl(i_coef%ffgtype))
!       select case (trim(adjustl(i_coef%type)))
!       case ("nr", "NR")
!          write(o_fname%name,*)"nuc-nr"
!       case ("rl", "RL")
!          write(o_fname%name,*)"nuc-rl"
!       case ("ur", "UR")
!          write(o_fname%name,*)"nuc-ur"
!       case default
!          write(*,*)"type not understood"
!          stop
!       end select
       !
    endif
    !
    if (lverb) write(*,*)"   fname_name: ",trim(o_fname%name),"."
    !
    write(o_fname%full,*)trim(adjustl(o_fname%path))//trim(adjustl(o_fname%name))
    !
    if (lverb) write(*,*)"   fname_full:",trim(o_fname%full),"."
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0FFG_setup_fname
  !
  !  
end module matterBarT0FFGIo
