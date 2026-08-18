! =============================================================
!
!                        MODULE  tovSolverCore
!
! =============================================================
!
!
! --------------------------NOTES------------------------------
!
!  Build the EOS in the crust.
!  for the TOV solver.
!             nb   baryon number density in fm-3
!             rho  energy-density in g/cm3
!             pre  pressure in dynes/cm2
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! Date: 15-11-2021
! Latest revision - 15-11-2021
! -------------------------------------------------------------
!
MODULE tovSolverCore
  !
  use acc; use cst;
  use tovSolverType;
  !
contains
  !
  !
  subroutine tovSolver_spline_eos(eos, lcs2, spline)
    !
    use spl;
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    TYPE (TY_TOV_eos),    intent(in) :: eos
    logical,              intent(in) :: lcs2
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    TYPE (TY_TOV_spline), intent(out) :: spline
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    integer                       :: ISPL = 0
    real (kind=pr), dimension(1)  :: xin,yout
    integer                       :: i
    !
    ! Init des splines. On met aussi l'IGO a zero, on ne veut que calculer les splines.
    !  ISPL = 0
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb) write(*,*)" - enter tovSolver_spline_eos"
    !
    if (common_nden.lt.eos%neos) then
       write(*,*)"too many density points in the eos file",eos%neos,common_nden
       stop
    endif
    !
    call spls3(eos%EosLogPre,eos%EosLogRho,eos%neos,xin,yout,1,spline%helpPRho,spline%auPRho,0,ISPL)
    call spls3(eos%EosLogPre,eos%EosLogNba,eos%neos,xin,yout,1,spline%helpPNba,spline%auPNba,0,ISPL)
    if (lcs2) call spls3(eos%EosLogPre,eos%EosLogCs2,eos%neos,xin,yout,1,spline%helpPCs2,spline%auPCs2,0,ISPL)
    !
    call spls3(eos%EosLogNba,eos%EosLogRho,eos%neos,xin,yout,1,spline%helpNRho,spline%auNRho,0,ISPL)
    call spls3(eos%EosLogNba,eos%EosLogPre,eos%neos,xin,yout,1,spline%helpNPre,spline%auNPre,0,ISPL)
    if (lcs2) call spls3(eos%EosLogNba,eos%EosLogCs2,eos%neos,xin,yout,1,spline%helpNCs2,spline%auNCs2,0,ISPL)
    !
    !if (lverb) then
    !   do i=1,10
    !      xin = i*0.1
    !      call spls3(eos%EosLogNba,eos%EosLogRho,eos%neos,xin,yout,1,spline%helpPRho,spline%auPRho,0,ISPL)
    !      write(*,*)xin,eos%EosLogRho
    !   enddo
    !endif
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
    if (lverb) write(*,*)" - exit tovSolver_spline_eos"
    !
  end subroutine tovSolver_spline_eos
  !
  !
  subroutine tovSolver_write_eos(fname, eos, spline)
    !
    use spl;
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    type (common_outfname), intent(in)   :: fname
    TYPE (TY_TOV_eos),      intent(in)   :: eos
    TYPE (TY_TOV_spline),   intent(in)   :: spline
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    integer :: iden, ii
    !
    real (kind=pr) :: den
    real (kind=pr) :: Rho, Pre, Cs2
    real (kind=pr), dimension(1) :: denLog, res_den, res_rho, res_pre, res_cs2
    real (kind=pr), dimension(1) :: xin,yout
    integer        :: ISPL = 1
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb) write(*,*)" - enter tovSolver_write_eos"
    !
    !write(*,*)":",trim(adjustl(fname%full)),":"
    !
    open (unit=20, file=trim(adjustl(fname%full))//"-eos-log.out", status="unknown")
    !
    write(20,'(a34,d12.4,a6)')"# Neutron drip density          = ",eos%rhodrip,"g/cm3"
    write(20,'(a34,d12.4,a6)')"# Core-crust transition density = ",eos%rhocc,"g/cm3"
    write(20,'(a34,d12.4,a6)')"# Max value of baryon-density   = ",eos%nbmax,"fm-3"
    write(20,'(a34,i5)')      "# Number of data                = ",eos%neos
    write(20,'(a60)')"# i, den (rho-3), rho (g/cm3), pression (Dyn.cm2), cs2"
    !
    do iden = 1, eos%neos
       write(20,'(i5,4d14.4)')iden,10**eos%EosLogNba(iden),10**eos%EosLogRho(iden),10**eos%EosLogPre(iden),10**eos%EosLogCs2(iden)
    enddo
    !
    close(20)
    !
    open (unit=20, file=trim(adjustl(fname%full))//"-eos-lin.out", status="unknown")
    !
    write(20,'(a34,d12.4,a6)')"# Neutron drip density          = ",eos%rhodrip,"g/cm3"
    write(20,'(a34,d12.4,a6)')"# Core-crust transition density = ",eos%rhocc,"g/cm3"
    write(20,'(a34,d12.4,a6)')"# Max value of baryon-density   = ",eos%nbmax,"fm-3"
    write(20,'(a60)')"# i, den (rho-3), rho (g/cm3), pression (Dyn.cm2), cs2"
    !
    den = 0.01
    !
    do
       xin(1) = log10(den) !central baryon-density fm-3
       call spls3(eos%EosLogNba,eos%EosLogRho,eos%neos,xin,yout,1,spline%helpNRho,spline%auNRho,1,ISPL)
       Rho = 10**yout(1) !central energy-density in g/cm3
       call spls3(eos%EosLogNba,eos%EosLogPre,eos%neos,xin,yout,1,spline%helpNPre,spline%auNPre,1,ISPL)
       Pre = 10**yout(1) !central pressure dyn/cm2
       call spls3(eos%EosLogNba,eos%EosLogCs2,eos%neos,xin,yout,1,spline%helpNCs2,spline%auNCs2,1,ISPL)
       Cs2 = 10**yout(1) !central energy-density in g/cm3
       write(20,'(5d12.4)')den, xin(1), Rho, Pre, Cs2
       !write(*,'(5d12.4)')den, xin(1), Rho, Pre, Cs2
       den = den + 0.01
       if (den.gt.eos%nbmax) exit
    enddo
    !
    close(20)
    !
    if (lverb) write(*,*)" - exit tovSolver_write_eos"
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
  end subroutine tovSolver_write_eos
  !
  !
  subroutine tovSolver_setup_MR(tovSolver_inp, tovSolver_eos, tovSolver_spline, nbc, lcrust, lcs2, tov)
    !
    use tovSolverEuler;
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    TYPE (TY_TOV_inputs), intent(in)  :: tovSolver_inp 
    TYPE (TY_TOV_eos),    intent(in)  :: tovSolver_eos
    TYPE (TY_TOV_spline), intent(in)  :: tovSolver_spline
    real (kind=pr),       intent(in)  :: nbc
    logical,              intent(in)  :: lcrust, lcs2
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    TYPE (TY_TOV_outputs), intent(out)   :: tov
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb_tov) write(*,*)" - enter tovSolver_setup_MR"
    !    
    if (lverb_tov) write(*,*)"eqdif:",tovSolver_inp%eqdif,":"
    if (lverb_tov) write(*,*)"method:",tovSolver_inp%method,":"
    !
    if (tovSolver_inp%eqdif.eq."radius") then
       !
       if (tovSolver_inp%method.eq."MEuler") then
          call tovsolver_setup_MR_radius_Euler(tovSolver_inp, tovSolver_eos, tovSolver_spline, nbc, lcrust, lcs2, tov)
       endif
       !
    endif
    !
    if (lverb_tov) write(*,*)" - exit tovSolver_setup_MR"
    !
  end subroutine tovSolver_setup_MR
  !
  !
  subroutine tovSolver_setup_MI(tovSolver_inp, tov, tov_rot)
    !
    use tovSolverEuler;
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    TYPE (TY_TOV_inputs),  intent(in)   :: tovSolver_inp 
    TYPE (TY_TOV_outputs), intent(in)   :: tov
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    TYPE (TY_TOVROT_outputs), intent(out)   :: tov_rot
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (tovSolver_inp%eqdif.eq."radius") then
       !
       if (tovSolver_inp%method.eq."MEuler") then
          call tovsolver_setup_MI_radius_Euler(tovSolver_inp, tov, tov_rot)
       endif
       !
    endif
    !
  end subroutine tovSolver_setup_MI
  !
  !
  subroutine tovSolver_setup_TD(tovSolver_inp, tov, lcs2, tov_td)
    !
    use tovSolverEuler;
    !
    IMPLICIT None
    !
    ! =====================
    ! DEFINE VARIABLES
    ! =====================
    !
    ! ---------------------
    ! INPUT VARIABLES
    ! ---------------------
    !
    TYPE (TY_TOV_inputs),  intent(in)   :: tovSolver_inp 
    TYPE (TY_TOV_outputs), intent(in)   :: tov
    logical,               intent(in)   :: lcs2
    !
    ! ---------------------
    ! OUTPUT VARIABLES
    ! ---------------------
    !
    TYPE (TY_TOVTD_outputs), intent(out)   :: tov_td
    !
    ! ---------------------
    ! LOCAL VARIABLES
    ! ---------------------
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (tovSolver_inp%eqdif.eq."radius") then
       !
       if (tovSolver_inp%method.eq."MEuler") then
          call tovsolver_setup_TD_radius_Euler(tovSolver_inp, tov, lcs2, tov_td)
       endif
       !
    endif
    !
  end subroutine tovSolver_setup_TD
  !
  !
end MODULE tovSolverCore
