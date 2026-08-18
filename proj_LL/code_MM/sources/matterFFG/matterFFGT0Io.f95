! =============================================================
!
!                        MODULE EOST0BARFFGPY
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
! Latest revision - 06-04-2021
! -------------------------------------------------------------

module matterFFGT0Io

  use acc; use cst;
  use commType;
  use matterFFGT0Core;
  use matterFFGT0Type;

  implicit none

  public &
       matterFFGT0_write_AM_py, &
       matterFFGT0_write_AM

  private &
       matterFFGT0_read_inputs, &
       matterFFGT0_setup_fname
  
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
  ! in aDen. Best for python wrapper.
  ! -------------------------------------------------------------
  !
  subroutine matterFFGT0_write_AM_py(ffgtype,param,nDen,aDen,aOut)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_2),               intent(in)  :: ffgtype
    real (kind=pr), dimension(matterFFGT0_Param), intent(in)  :: param
    integer,                                      intent(in)  :: nDen
    real (kind=pr), dimension(nDen),              intent(in)  :: aDen
    !
    ! output variables
    !
    real (kind=pr), dimension(nDen,14), intent(out) :: aOut
    !
    ! local variables
    !
    TYPE (matterFFGT0_coef)    :: coef
    !
    TYPE (matterFFGT0_den)     :: den
    TYPE (matterFFGT0_thermo)  :: mattffg
    !
    real (kind=pr) :: n_step, n_n, n_p
    !
    real (kind=pr) :: n_part, d_nuc, mu_np
    integer        :: iden
    !
    if (lverb) write(*,*)" - enter matterFFGT0_write_AM_py"
    !
    ! set up parameters
    !
    call matterFFGT0_setup_coef(ffgtype, param, coef)
    !
    if (lverb) write(*,*)"nDen:",nDen
    !
    ! The header for the output here :
    !if (matterFFGT0_lverb) write(*,'(a4,22a12)')"iden", "n_nuc", "d_nuc", "kF_nuc", &
    !     & "n_n", "n_p", "kF_n", "kF_p", "rho_nuc", "E/A_nuc", "Esym_nuc", "Esym2_nuc", &
    !     & "mu_n", "mu_p", "mu_np", "P_nuc", "K_nuc", "u_n", "u_p", "cs^2_nuc"
    !
    aOut(:,:) = 0.0_pr
    !
    do iden = 1, nDen
       !
       ! set the densities from the input array aDen
       !
       n_part   = aDen(iden)
       !
       ! compute matter properties
       call matterFFGT0_setup_matter(n_part, coef, den, mattffg)
       !
       aOut(iden,1)  = den%n
       aOut(iden,2)  = den%kf
       aOut(iden,3)  = mattffg%ms
       aOut(iden,4)  = mattffg%umf
       aOut(iden,5)  = mattffg%mu
       aOut(iden,6)  = mattffg%nu
       aOut(iden,7)  = mattffg%EF
       aOut(iden,8)  = mattffg%rho
       aOut(iden,9)  = mattffg%e2n
       aOut(iden,10)  = mattffg%e2v
       aOut(iden,11) = mattffg%pre
       aOut(iden,12) = mattffg%h
       aOut(iden,13) = mattffg%k
       aOut(iden,14) = mattffg%cs2
       !
       !if (n_part.gt.0.2.and.(mattffg%cs2.gt.1.0.or.mattffg%cs2.le.0.0)) exit
       !
       !if (n_part.gt.2.0) exit
       !
    enddo
    !
  end subroutine matterFFGT0_write_AM_py
  !
  !
  ! -------------------------------------------------------------
  ! This routine calculate the FFG EoS by looping over the
  ! density.
  ! -------------------------------------------------------------
  !
  subroutine matterFFGT0_write_AM(i_d_nuc,i_path,i_name)
    !
    implicit none
    !
    real (kind=pr),    intent(in)           :: i_d_nuc
    character(len=50), intent(in), optional :: i_path
    character(len=20), intent(in), optional :: i_name
    !
    ! local variables
    !
    character(len=common_length_2)               :: ffgtype
    real (kind=pr), dimension(matterFFGT0_Param) :: param
    !
    TYPE (matterFFGT0_coef)      :: coef
!    TYPE (matterFFGT0_nep)       :: emp
    TYPE (matterFFGT0_outfname)  :: fname
    !
    TYPE (matterFFGT0_den)       :: den_n, den_p
    TYPE (matterFFGT0_thermo)    :: mattffg, mattffgn, mattffgp
    !
    real (kind=pr) :: n_step, n_n, n_p, x_n, x_p
    !
    real (kind=pr) :: n_nuc
    integer        :: id, iden
    !
    character (len=50) :: cbase
    !
    if (lverb) write(*,*)" - enter matterFFGT0_write_AM"
    !
    ! Read inputs
    !
    call matterFFGT0_read_inputs(ffgtype, param)
    !
    ! set up parameters
    !
    call matterFFGT0_setup_coef(ffgtype, param, coef)
    !
    ! or you can use the default storage folder and name
    !
    if (present(i_path)) then
       call matterFFGT0_setup_fname(coef, fname, i_path, i_name)
    else
       call matterFFGT0_setup_fname(coef, fname)
    endif
    !
    ! set-up the asymmetry parameter
    !
    id = nint( i_d_nuc * 10.0 )
    !write(*,'(a4,12a14)')"iden","n_nuc","d_nuc","n_n","n_p","E/A","P","cs^2","K","mun","mup"
    !
    if (id.lt.10.and.id.gt.(-10)) then
       write(cbase,'(a40,a4,i1)')trim(fname%full),"-dn0",id
    else
       write(cbase,'(a40,a4,i2)')trim(fname%full),"-dn",id
    endif
    if (lverb) write(*,*)" - cbase:",adjustl(trim(cbase)),"."
    !
    ! densities
    !
    open(70,file=adjustl(trim(cbase)//"-den.dat"),status="unknown")
    write(70,'(a1,a40)')"#","FFG"
    write(70,'(a6,20a14)')"# iden","n_nuc","d_nuc","n_n","n_p","kFn","kFp"
    !
    ! thermodynamical properties
    !
    open(80,file=adjustl(trim(cbase)//"-thm.dat"),status="unknown")
    write(80,'(a1,a40)')"#","FFG"
    write(80,'(a6,20a14)')"# iden","n_nuc","d_nuc","rho","E/A","nu_n","mu_n","P","K","(vs/c)^2"
    !
    if (lverb) write(*,'(a4,13a14)')'iden','n_nuc','i_d_nuc','den_n%n','den_p%n', &
         & 'e2n', 'pre', 'cs2', 'k', 'mu_n', 'mu_p'
    !
    ! density step
    n_step = CST_nsat / 5._pr
    !n_step = 0.31 / 2.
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
       x_n =  0.5*(1+i_d_nuc)
       x_p =  0.5*(1-i_d_nuc)
       n_n = x_n*n_nuc
       n_p = x_p*n_nuc
       !
       ! compute neutron and proton contributions
       call matterFFGT0_setup_matter(n_n, coef, den_n, mattffgn)
       call matterFFGT0_setup_matter(n_p, coef, den_p, mattffgp)
	   !
       ! sum neutron and proton contributions
       mattffg%e2n = x_n * mattffgn%e2n + x_p * mattffgp%e2n
       mattffg%e2v = mattffgn%e2v + mattffgp%e2v
       mattffg%rho = mattffgn%rho + mattffgp%rho
       mattffg%pre = x_n * mattffgn%pre + x_p * mattffgp%pre
       mattffg%h   = x_n * mattffgn%h   + x_p * mattffgp%h
       mattffg%k   = x_n * mattffgn%k   + x_p * mattffgp%k
       mattffg%cs2 = mattffg%k / ( 9.0_pr * mattffg%h )
       !
       if (lverb) write(*,'(i4,13f14.4)')iden, n_nuc, i_d_nuc, den_n%n, den_p%n, &
            & mattffg%e2n, mattffg%pre, mattffg%cs2, mattffg%k, mattffgn%mu, mattffgp%mu
       !
       write(70,'(i6,20f14.3)')iden, n_nuc, i_d_nuc, den_n%n, den_p%n, den_n%kF, den_p%kF
       write(80,'(i6,20f14.3)')iden, n_nuc, i_d_nuc, mattffg%rho, mattffg%e2n, mattffgn%nu, mattffgn%mu, &
            & mattffg%pre, mattffg%k, mattffg%cs2
       !
       !if (n_nuc.gt.0.2.and.(mattffg%cs2.gt.1.0.or.mattffg%cs2.le.0.0)) exit
       !
       if (n_nuc.gt.0.32) exit
       !
    enddo
    !
    close(70); close(80);
    !
  end subroutine matterFFGT0_write_AM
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
  ! ======================================================
  ! ======================================================
  !
  subroutine matterFFGT0_read_inputs(ffgtype, param)
    !
    implicit none
    !
    ! ------------------------------
    ! Output variables
    ! ------------------------------
    !
    character(len=common_length_2),               intent(out) :: ffgtype
    real (kind=pr), dimension(matterFFGT0_Param), intent(out) :: param
    !
    ! ------------------------------
    ! Local variables
    ! ------------------------------
    !
!    character(len=4) :: type
!    real (kind=pr)   :: mc2
!    integer          :: deg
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
    if (lverb) write(*,*)" - enter matterFFGT0_read_inputs"
    !
    ! count the number of arguments passed to the code
    !
    num_args = command_argument_count()
    !
    ! check that matterBarT0_param_max (the parameter defining the
    ! maximum number of input parameters is larger than the
    ! number of parameters passed to the code
    !
    if (num_args.gt.matterFFGT0ArgMax) then
       !
       write(*,*)" code : matterFFGT0Matter.f95"
       write(*,*)" issue: number of parameters given to the code"
       write(*,*)
       write(*,*)" reason:"
       write(*,*)"    The number of parameters given as argument"
       write(*,*)"    exceed the maximum number of parameters."
       write(*,*)
       write(*,*)" solution:"
       write(*,*)"    Go to matterFFGT0Type.f95 and increase the"
       write(*,*)"    value of the parameter matterFFGT0ArgMax"
       write(*,*)
       write(*,*)" Code stopped"
       stop
       !
    endif
    !
    if (num_args.eq.0) then
       !
       if (lverb) &
            & write(*,*)"  read args from input file: inputs/matterFFGT0.in"
       !
       open(unit=10, file="inputs/matterFFGT0.in", status="old")
       read(10,*)ffgtype, param(1), param(2)
       close(10)
       !
    else if (num_args.eq.matterFFGT0ArgMax) then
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
       read(args(1),'(a4)')ffgtype
       read(args(2),'(a4)')param(1)
       read(args(3),'(a4)')param(2)
       !
       deallocate(args)
       !
    else
       !
       write(*,*)" code : matterFFGT0Matter.f95"
       write(*,*)" issue: number of parameters given to the code"
       write(*,*)"        does not match with 0 or matterFFGT0ParamMax"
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
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterFFGT0_read_inputs
  ! 
  ! -------------------------------------------------------------
  ! This routine setup the output file name
  ! -------------------------------------------------------------

  subroutine matterFFGT0_setup_fname(i_coef, o_fname, i_path, i_name)
    !
    use version;
    !
    implicit none
    !
    ! output variables
    type (matterFFGT0_coef), intent(in)  :: i_coef
    character(len=50), intent(in), optional :: i_path
    character(len=20), intent(in), optional :: i_name
    type (matterFFGT0_outfname),  intent(out) :: o_fname
    !
    if (lverb) write(*,*)" - enter matterFFGT0_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/matterFFGT0/"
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
       write(o_fname%name,*)"ffg-",trim(adjustl(i_coef%ffgtype))
!       select case (trim(adjustl(i_coef%ffgtype)))
!       case ("nr", "NR")
!          write(o_fname%name,*)"ffg-nr"
!       case ("rl", "RL")
!          write(o_fname%name,*)"ffg-rl"
!       case ("ur", "UR")
!          write(o_fname%name,*)"ffg-ur"
!       case default
!          write(*,*)"ffgtype not understood"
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
  end subroutine matterFFGT0_setup_fname
  !
  !
end module matterFFGT0Io
