!
! =============================================================
!
!                        MODULE matterBarT0PairIo
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!  Calculate the pairing contribution to the EOS
!
!
! --------------------Public subroutines-----------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 27-03-2021
! Latest revision - 04-04-2021
! -------------------------------------------------------------
!
module matterBarT0PairIo
  !
  use acc; use cst;
  use commType;
  use matterBarT0PairFitCore;
  use matterBarT0AllType;
  use matterBarT0AllCoef;
  !
  implicit none
  !
  public &
       matterBarT0Pair_write_AM_py, &
       matterBarT0Pair_write_AM, &
       matterBarT0PairFit_read_inputs, &
       matterBarT0Pair_setup_fname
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
  subroutine matterBarT0Pair_write_AM_py(pair_type, pair_bcs, &
       & pair_eparamR, nDen, aDen, aOut)
    !
    implicit none
    !
    ! input variables
    !
    character(len=common_length_5),             intent(in)  :: pair_type
    character(len=common_length_3),             intent(in)  :: pair_bcs
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(in)  :: pair_eparamR
!    integer, dimension(matterBarT0MMParamMax), intent(in)  :: eparam
    integer,                                              intent(in)  :: nDen
    real (kind=pr), dimension(nDen,2),                    intent(in)  :: aDen
    !
    ! output variables
    !
    real (kind=pr), dimension(nDen,72), intent(out) :: aOut
    !
    ! local variables
    !
    character(len=common_length_3)       :: mf_model
    character(len=common_length_3)       :: pair_model
    integer, dimension(matterBarT0All_Param_Pair)  :: pair_eparam
    TYPE (matterBarT0All_coef)                     :: coef
    !
    TYPE (matterBarT0All_den)       :: den
    TYPE (matterBarT0All_thermo)    :: mattpair
    !
    real (kind=pr) :: n_nuc, d_nuc
    integer        :: iden
    real (kind=pr) :: ptest
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0Pair_write_AM_py"
    !
    ! set up parameters
    !
    mf_model="no_"
    pair_model="fit"
    call matterBarT0All_setup_coef(coef,mf_model,pair_model,pair_type=pair_type,pair_bcs=pair_bcs,pair_param=pair_eparamR)
    !
    ! Calculate EOS
    !
    if (lverb) write(*,*)"nDen:",nDen
    !
    if (lverb) write(*,*)"   Asymmetric matter"
    ! The header for the output here :
    if (lverb) write(*,'(a4,22a12)')"iden", "n_nuc", "d_nuc", "kF_nuc", &
         & "n_n", "n_p", "kF_n", "kF_p", "rho_nuc", "E/A_nuc", "Esym_nuc", "Esym2_nuc", &
         & "mu_n", "mu_p", "mu_np", "P_nuc", "K_nuc", "u_n", "u_p", "cs^2_nuc", "h_nuc"
    !
    do iden = 1, nDen
       !
       ! set the densities from the input array aDen
       !
       n_nuc = aDen(iden,1)
       d_nuc = aDen(iden,2)
       !
       call matterBarT0PairFit_setup_matter(n_nuc,d_nuc,coef,den,mattpair)
       !
       if (lverb) write(*,'(i4,20f12.4)')iden, den%n_nuc, den%d_nuc, den%kF_nuc, &
            & den%n_n, den%n_p, den%kF_n, den%kF_p, &
            & mattpair%rho_nuc, mattpair%e2a_nuc, mattpair%esym_nuc, mattpair%esym2_nuc,  &
            & mattpair%mu_n, mattpair%mu_p, mattpair%mu_np, mattpair%pre_nuc, mattpair%K_nuc, mattpair%umf_n, mattpair%umf_p, &
            & mattpair%cs2_nuc, mattpair%h_nuc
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
       aOut(iden,24) = mattpair%ms_n
       aOut(iden,25) = mattpair%ms_p
       aOut(iden,26) = mattpair%umf_n
       aOut(iden,27) = mattpair%umf_p
       aOut(iden,28) = mattpair%mu_n
       aOut(iden,29) = mattpair%mu_p
       aOut(iden,30) = mattpair%mu_np
       aOut(iden,31) = mattpair%mu_u
       aOut(iden,32) = mattpair%mu_d
       aOut(iden,33) = mattpair%mu_s
       aOut(iden,34) = mattpair%nu_n
       aOut(iden,35) = mattpair%nu_p
       aOut(iden,36) = mattpair%nu_np
       aOut(iden,37) = mattpair%nu_u
       aOut(iden,38) = mattpair%nu_d
       aOut(iden,39) = mattpair%nu_s
       aOut(iden,40) = mattpair%EF_n
       aOut(iden,41) = mattpair%EF_p
       aOut(iden,42) = mattpair%gap_n
       aOut(iden,43) = mattpair%gap_p
       aOut(iden,44) = mattpair%gap_lowd_n
       aOut(iden,45) = mattpair%gap_lowd_p
       aOut(iden,46) = mattpair%rho_nuc
       aOut(iden,47) = mattpair%rho_b
       aOut(iden,48) = mattpair%rho_q
       aOut(iden,49) = mattpair%e2a_nuc
       aOut(iden,50) = mattpair%e2a_b
       aOut(iden,51) = mattpair%e2a_q
       aOut(iden,52) = mattpair%e2v_nuc
       aOut(iden,53) = mattpair%e2v_b
       aOut(iden,54) = mattpair%e2v_q
       aOut(iden,55) = mattpair%esym_nuc
       aOut(iden,56) = mattpair%esym2_nuc
       aOut(iden,57) = mattpair%esym_b
       aOut(iden,58) = mattpair%esym2_b
       aOut(iden,59) = mattpair%esym_q
       aOut(iden,60) = mattpair%esym2_q
       aOut(iden,61) = mattpair%pre_nuc
       aOut(iden,62) = mattpair%pre_b
       aOut(iden,63) = mattpair%pre_q
       aOut(iden,64) = mattpair%h_nuc
       aOut(iden,65) = mattpair%h_b
       aOut(iden,66) = mattpair%h_q
       aOut(iden,67) = mattpair%k_nuc
       aOut(iden,68) = mattpair%k_b
       aOut(iden,69) = mattpair%k_q
       aOut(iden,70) = mattpair%cs2_nuc
       aOut(iden,71) = mattpair%cs2_b
       aOut(iden,72) = mattpair%cs2_q
       !
       !if (den%n_nuc.gt.0.2.and.(mattpair%cs2_nuc.gt.1.0.or.mattpair%cs2_nuc.le.0.0)) exit
       !
       !if (den%n_nuc.gt.2.0) exit
       !
    enddo
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0Pair_write_AM_py
  !
  !
  subroutine matterBarT0Pair_write_AM(i_d_nuc,i_path,i_name)
    !
    real (kind=pr),    intent(in)                 :: i_d_nuc
    character(len=50), intent(in), optional       :: i_path
    character(len=20), intent(in), optional       :: i_name
    !
    ! local variables
    !
    character(len=common_length_5)             :: pair_type
    character(len=common_length_3)             :: pair_bcs
    real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pair_eparamR
    character(len=common_length_3) :: mf_model
    character(len=common_length_3) :: pair_model
    !
    TYPE (matterBarT0All_coef)      :: coef
    !TYPE (matterBarT0Pair_nep)       :: emp
    type (matterBarT0All_outfname)  :: fname
    
    TYPE (matterBarT0All_den)      :: den
    TYPE (matterBarT0All_thermo)   :: mattpair
    !
    real (kind=pr) :: n_step
    !
    real (kind=pr) :: n_nuc
    integer        :: id, iden, iden2
    real (kind=pr) :: ptest
    !
    character (len=50) :: cbase
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0Pair_write_AM"
    !
    ! Read inputs
    !
    call matterBarT0PairFit_read_inputs(pair_type,pair_bcs,pair_eparamR)
    !
    ! set up parameters
    !
    mf_model="no_"
    pair_model="fit"
    call matterBarT0All_setup_coef(coef,mf_model,pair_model,pair_type=pair_type,pair_bcs=pair_bcs,pair_param=pair_eparamR)
    !
    ! you can use the default storage folder and name
    !
    if (present(i_path)) then
       call matterBarT0Pair_setup_fname(coef,fname,i_path,i_name)
    else
       call matterBarT0Pair_setup_fname(coef,fname)
    endif
    !
    ! set-up the asymmetry parameter
    !
    id = nint( i_d_nuc * 10.0 )
    if (id.lt.10.and.id.gt.(-10)) then
       write(cbase,'(a40,a4,i1)')trim(fname%full),"-dn0",id
    else
       write(cbase,'(a40,a4,i2)')trim(fname%full),"-dn",id
    endif
    if (lverb) write(*,*)" - cbase:",adjustl(trim(cbase)),"."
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
    ! thermodynamical properties (pairing)
    !
    open(80,file=adjustl(trim(cbase)//"-thermo-pair.dat"),status="unknown")
    write(80,'(a1,a40,f10.3)')"#","Asymmetric nucleonic matter with deltaN=",i_d_nuc
    write(80,'(a6,20a14)')"# iden","n_nuc","d_nuc","rho_B","E/A","mu_n", &
         & "mu_np","P_B","K_B","(vs/c)^2"
    !
    ! density step
    n_step = CST_nsat / 5._pr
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
       call matterBarT0PairFit_setup_matter(n_nuc,i_d_nuc,coef,den,mattpair)
       !
       ptest = -den%n_nuc*mattpair%e2a_nuc + den%n_n * mattpair%mu_n + &
            & den%n_p * mattpair%mu_p
       !
       if (lverb) write(*,'(i4,13f14.4)')iden, den%n_nuc, mattpair%e2a_nuc, &
            & mattpair%pre_nuc, ptest, mattpair%cs2_nuc, mattpair%esym_nuc, mattpair%esym2_nuc, &
            & mattpair%K_nuc, mattpair%mu_n, mattpair%mu_p, mattpair%umf_n
       !
       write(70,'(i6,20f14.3)')iden,den%n_nuc, den%d_nuc, den%kF_nuc, den%n_nuc, &
            & den%n_n, den%n_p
       write(80,'(i6,20f14.3)')iden,den%n_nuc, den%d_nuc, &
            & mattpair%rho_nuc, mattpair%e2a_nuc, mattpair%mu_n, mattpair%mu_p, mattpair%pre_nuc, &
            & mattpair%K_nuc, mattpair%cs2_nuc
       !
       if (den%n_nuc.gt.0.2.and.(mattpair%cs2_nuc.gt.1.0.or.mattpair%cs2_nuc.le.0.0)) exit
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
  end subroutine matterBarT0Pair_write_AM
  !
  ! ======================================================
  ! ======================================================
  ! Read inputs in file or as arguments
  ! ======================================================
  ! ======================================================
  !
  subroutine matterBarT0PairFit_read_inputs(pair_type, pair_bcs, pair_eparam)
    !
    implicit none
    !
    ! ------------------------------
    ! Output variables
    ! ------------------------------
    !
    character(len=common_length_5),             intent(out)  :: pair_type
    character(len=common_length_3),             intent(out)  :: pair_bcs
    real (kind=pr), dimension(matterBarT0All_Param_Pair), intent(out)  :: pair_eparam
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
    character(len=20), dimension(:), allocatable           :: args
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0Pair_read_inputs"
    !
    ! count the number of arguments passed to the code
    !
    num_args = command_argument_count()
    !
    ! check that matterBarT0_param_max (the parameter defining the
    ! maximum number of input parameters is larger than the
    ! number of parameters passed to the code
    !
    if (num_args.gt.matterBarT0All_ArgMax_Pair) then
       !
       write(*,*)" code : matterBarT0PairMIo.f95"
       write(*,*)" issue: number of parameters given to the code"
       write(*,*)
       write(*,*)" reason:"
       write(*,*)"    The number of parameters given as argument"
       write(*,*)"    exceed the maximum number of parameters."
       write(*,*)
       write(*,*)" solution:"
       write(*,*)"    Go to matterBarT0AllType.f95 and increase the"
       write(*,*)"    value of the parameter matterBarT0All_ArgMax_Pair"
       write(*,*)
       write(*,*)" Code stopped"
       stop
       !
    endif
    !
    if (num_args.eq.0) then
       !
       if (lverb) &
            & write(*,*)"  read args from input file: inputs/matterBarT0Pair.in"
       !
       open(unit=10, file="inputs/matterBarT0Pair.in", status="old")
       read(10,*)pair_type,pair_bcs,pair_eparam(:)
       close(10)
       !
    else if (num_args.eq.matterBarT0All_ArgMax_Pair) then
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
       read(args(1),'(a4)')pair_type
       read(args(2),'(a4)')pair_bcs
       do ix = 1, matterBarT0All_Param_Pair
          read(args(ix+2),*)pair_eparam(ix)
       enddo
       !
       deallocate(args)
       !
    else
       !
       write(*,*)" code : matterBarT0PairIo.f95"
       write(*,*)" issue: number of parameters given to the code"
       write(*,*)"        does not match with 0 or matterBarT0All_Param_Pair"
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
    if (lverb_inp) write(*,*)"   Input parameters (matterBarT0PairIo.f95):"
    if (lverb_inp) write(*,*)"     pair_type:",pair_type
    if (lverb_inp) write(*,*)"     pair_bcs :",pair_bcs
    if (lverb_inp) write(*,'("     pair_eparam():",15f12.4)')pair_eparam(1:4)
    if (lverb_inp) write(*,'("     pair_eparam():",15f12.4)')pair_eparam(5:8)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterBarT0PairFit_read_inputs
  !
  ! -------------------------------------------------------------
  ! This routine set up the file name
  ! -------------------------------------------------------------
  !
  subroutine matterBarT0Pair_setup_fname(i_coef,o_fname,i_path,i_name)
    !
    use version;
    !
    implicit none
    !
    ! input variables
    type (matterBarT0All_coef),  intent(in)  :: i_coef
    character(len=50), intent(in), optional  :: i_path
    character(len=20), intent(in), optional  :: i_name
    ! output variables
    type (matterBarT0All_outfname),  intent(out) :: o_fname
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter matterBarT0Pair_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/matterBarT0Pair/"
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
    if (lverb) write(*,*)'pair_type:',i_coef%pair_type
    if (present(i_path)) then
       write(o_fname%name,*)trim(adjustl(i_name))
    else
       write(o_fname%name,*)trim(adjustl(i_coef%pair_type)),"-",trim(adjustl(i_coef%pair_bcs))
!       if (i_coef%type.eq."bcs".or.i_coef%type.eq."BCS") write(o_fname%name,*)"bcs"
!       if (i_coef%type.eq."pol".or.i_coef%type.eq."POL") write(o_fname%name,*)"pol"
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
  end subroutine matterBarT0Pair_setup_fname
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  !  
end module matterBarT0PairIo
