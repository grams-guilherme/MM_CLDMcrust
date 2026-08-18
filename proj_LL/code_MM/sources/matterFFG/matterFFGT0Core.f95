!
! =============================================================
!
!                        MODULE matterFFGT0Matter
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
! Date: 14-02-2021
! Latest revision - 06-04-2021
! -------------------------------------------------------------
!
module matterFFGT0Core
  !
  use acc; use cst;
  use commType;
  use matterFFGT0Type;
  !
  implicit none
  !
  public &
       matterFFGT0_setup_coef, &
       matterFFGT0_setup_matter
  !
  private &
       matterFFGT0_setup_matter_NR, &
       matterFFGT0_setup_matter_RL, &
       matterFFGT0_setup_matter_UR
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
  ! This routine calculate the FFG coefficients
  ! -------------------------------------------------------------
  !
  subroutine matterFFGT0_setup_coef(i_type, i_param, o_coef)
    !
    implicit none
    !
    ! input variables
    character(len=common_length_2),               intent(in)  :: i_type
    real (kind=pr), dimension(matterFFGT0_Param), intent(in)  :: i_param
    ! output variables
    type (matterFFGT0_coef),                      intent(out) :: o_coef
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    o_coef%ffgtype = i_type
    o_coef%mc2  = i_param(1)
    o_coef%deg  = i_param(2)
    !
    if (lverb_ffg) write(*,*)"  Input parameters (matterFFGT0Core.f95):"
    if (lverb_ffg) write(*,*)"     type : ",trim(adjustl(o_coef%ffgtype)),"."
    if (lverb_ffg) write(*,*)"     mc2  : ",o_coef%mc2
    if (lverb_ffg) write(*,*)"     deg  : ",o_coef%deg
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterFFGT0_setup_coef
  !
  ! -------------------------------------------------------------
  ! This routine calculate the FFG matter properties
  ! -------------------------------------------------------------

  subroutine matterFFGT0_setup_matter(i_n, i_coef, o_den, o_mattffg)
!  subroutine matterFFGT0_setup_matter(i_n, i_coef, o_mattffg)
    !
    implicit none
    !
    ! input variables
    real (kind=pr),          intent(in)    :: i_n
    type (matterFFGT0_coef), intent(in)    :: i_coef
    ! output variables
    type (matterFFGT0_thermo), intent(out) :: o_mattffg
    type (matterFFGT0_den),    intent(out) :: o_den
!	local variable
!    type (matterFFGT0_den)     :: den
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    call matterFFGT0_setup_density(i_coef, i_n, o_den)
    !
    select case (trim(adjustl(i_coef%ffgtype)))
       !
    case ("rl", "RL")
       !
       call matterFFGT0_setup_matter_RL(i_coef, o_den, o_mattffg)
       !
    case ("nr", "NR")
       !
       call matterFFGT0_setup_matter_NR(i_coef, o_den, o_mattffg)
       !
    case ("ur", "UR")
       !
       call matterFFGT0_setup_matter_UR(i_coef, o_den, o_mattffg)
       !
    case default
       write(*,*)"type not understood",trim(adjustl(i_coef%ffgtype)),"."
       stop
    end select
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterFFGT0_setup_matter
  !
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  ! -------------------------------------------------------------
  ! densities
  ! -------------------------------------------------------------
  !
  subroutine matterFFGT0_setup_density(i_coef, i_n, o_den)
    !
    implicit none
    !
    ! input variables
    real (kind=pr),             intent(in)  :: i_n
    type (matterFFGT0_coef),    intent(in)  :: i_coef
    ! output variables
    type (matterFFGT0_den), intent(out)  :: o_den
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    o_den%n  = i_n
    o_den%kf = ( 6.0_pr * CST_pi2 / i_coef%deg * i_n )**CST_p13
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine matterFFGT0_setup_density
  !
  !
  ! -------------------------------------------------------------
  ! This routine calculate the non-elativistic FFG EoS
  ! for the densities given as input in i_den.
  ! -------------------------------------------------------------
  !
  subroutine matterFFGT0_setup_matter_NR(i_coef, i_den, o_mattffg)
    !
    implicit none
    !
    ! input variables
    type (matterFFGT0_coef),   intent(in)   :: i_coef
    type (matterFFGT0_den),    intent(in)   :: i_den
    ! output variables
    type (matterFFGT0_thermo), intent(out)  :: o_mattffg
    !
    o_mattffg%ms   = 1.0_pr
    o_mattffg%umf  = 0.0_pr
    if (i_den%n.gt.0._pr) then
       o_mattffg%nu   = ( CST_hbc * i_den%kF )**2 / (2.0_pr * i_coef%mc2 )
       o_mattffg%mu   = i_coef%mc2 + o_mattffg%nu
       o_mattffg%e2v  = 3.0_pr/5.0_pr * i_den%n * o_mattffg%nu
       o_mattffg%e2n  = o_mattffg%e2v / i_den%n
       o_mattffg%rho  = i_den%n * i_coef%mc2 + o_mattffg%e2v
       o_mattffg%pre  = 2.0_pr/5.0_pr * i_den%n * o_mattffg%nu
       o_mattffg%h    = i_coef%mc2 + o_mattffg%nu
    else
       o_mattffg%nu   = 0._pr
       o_mattffg%mu   = i_coef%mc2 
       o_mattffg%e2v  = 0.0_pr
       o_mattffg%e2n  = 0.0_pr
       o_mattffg%rho  = 0.0_pr
       o_mattffg%pre  = 0.0_pr
       o_mattffg%h    = i_coef%mc2 
    endif
    o_mattffg%eFFG = o_mattffg%e2n
    o_mattffg%EF   = o_mattffg%nu    
    o_mattffg%k    = 6.0_pr * o_mattffg%nu
    o_mattffg%cs2  = o_mattffg%k / ( 9.0_pr * o_mattffg%h )    
    !
  end subroutine matterFFGT0_setup_matter_NR
  !
  ! -------------------------------------------------------------
  ! This routine calculate the ultra-relativistic FFG EoS
  ! for the densities given as input in i_den.
  ! -------------------------------------------------------------
  !
  subroutine matterFFGT0_setup_matter_UR(i_coef, i_den, o_mattffg)
    !
    implicit none
    !
    ! input variables
    type (matterFFGT0_coef),   intent(in)   :: i_coef
    type (matterFFGT0_den),    intent(in)   :: i_den
    ! output variables
    type (matterFFGT0_thermo), intent(out)  :: o_mattffg
    !
    o_mattffg%ms   = 1.0_pr
    o_mattffg%umf  = 0.0_pr
!	write(*,*)'UR'
!	stop
    if (i_den%n.gt.0._pr) then
       o_mattffg%nu   = CST_hbc * i_den%kF
       o_mattffg%e2v  = 3.0_pr/4.0_pr * i_den%n * o_mattffg%nu
       o_mattffg%e2n  = o_mattffg%e2v / i_den%n
       o_mattffg%pre  = 1.0_pr/4.0_pr * i_den%n * o_mattffg%nu
    else
       o_mattffg%nu   = 0._pr
       o_mattffg%e2v  = 0.0_pr
       o_mattffg%e2n  = 0.0_pr
       o_mattffg%pre  = 0.0_pr	
    endif
    o_mattffg%mu   = o_mattffg%nu
    o_mattffg%rho  = o_mattffg%e2v   
    o_mattffg%eFFG = o_mattffg%e2n
    o_mattffg%EF   = o_mattffg%nu    
    o_mattffg%h    = o_mattffg%nu
    o_mattffg%k    = 9.0_pr/3.0_pr * o_mattffg%nu
    o_mattffg%cs2  = 1.0_pr/3.0_pr   
    !
  end subroutine matterFFGT0_setup_matter_UR
  !
  ! -------------------------------------------------------------
  ! This routine calculate the relativistic FFG EoS
  ! for the densities given as input in i_den.
  ! -------------------------------------------------------------
  !
  subroutine matterFFGT0_setup_matter_RL(i_coef, i_den, o_mattffg)
    !
    implicit none
    !
    ! input variables
    type (matterFFGT0_coef),   intent(in)   :: i_coef
    type (matterFFGT0_den),    intent(in)   :: i_den
    ! output variables
    type (matterFFGT0_thermo), intent(out)  :: o_mattffg
    ! local variables
    real (kind=pr)    :: y, f1, f2
    !
    f1 = i_coef%deg * i_coef%mc2**4 / ( 16.0_pr * CST_pi2 * CST_hbc**3 )
    f2 = i_coef%deg * i_coef%mc2**2 / (  2.0_pr * CST_pi2 * CST_hbc**3 )
    o_mattffg%ms   = 1.0_pr
    o_mattffg%umf  = 0.0_pr 
    if (i_den%n.gt.0._pr) then
       y = CST_hbc * i_den%kF / i_coef%mc2
       o_mattffg%mu   = i_coef%mc2 * sqrt( 1 + y**2 )
       o_mattffg%nu   = o_mattffg%mu - i_coef%mc2
       o_mattffg%rho  = f1 * ( y * ( 1 + 2*y**2 ) * sqrt( 1._pr + y**2 ) - asinh(y) )
       o_mattffg%e2v  = o_mattffg%rho - i_den%n * i_coef%mc2
       o_mattffg%e2n  = o_mattffg%e2v / i_den%n
       o_mattffg%pre  = -o_mattffg%rho + i_den%n * o_mattffg%mu
       o_mattffg%k    = 9._pr*i_den%n / f2 / ( y * sqrt( 1._pr + y**2 ))
    else
       y = 0.0_pr
       o_mattffg%mu   = i_coef%mc2
       o_mattffg%nu   = 0.0_pr
       o_mattffg%rho  = 0.0_pr
       o_mattffg%e2v  = 0.0_pr
       o_mattffg%e2n  = 0.0_pr
       o_mattffg%pre  = 0.0_pr
       o_mattffg%k    = 0.0_pr
    endif
    o_mattffg%eFFG = o_mattffg%e2n
    o_mattffg%h    = o_mattffg%mu
    o_mattffg%cs2  = o_mattffg%k / ( 9.0_pr * o_mattffg%h )
    !
  end subroutine matterFFGT0_setup_matter_RL
  !
end module matterFFGT0Core
