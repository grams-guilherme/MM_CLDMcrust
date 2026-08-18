! Fortran95 line length stop there --->                                                                                       132 ->
!
!
! =============================================================
!
!                        MODULE  tovSolverEuler
!
! =============================================================
!
!
! --------------------------NOTES------------------------------
!
! Solve the Tolman-Oppenheimer Equation :
!             nb   baryon number density in fm-3
!             rho  energy-density in g/cm3
!             pre  pressure in dynes/cm2
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! Date: 15-09-2009
! Latest revision - 15-11-2021
! -------------------------------------------------------------
!
MODULE tovSolverEuler
  !
  use acc; use cst;
  use commType;
  use tovSolverType;
  !
  IMPLICIT none
  !
contains
  !
  !
  SUBROUTINE tovSolver_setup_MR_radius_Euler(inp, eos, spline, nbc, lcrust, lcs2, tov)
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
    TYPE (TY_TOV_inputs),  intent(in)    :: inp
    TYPE (TY_TOV_EOS),     intent(in)    :: eos
    TYPE (TY_TOV_spline),  intent(in)    :: spline
    real (kind=pr),        intent(in)    :: nbc
    logical,               intent(in)    :: lcrust, lcs2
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
    real (kind=pr)                  :: pc, rhoc, cs2c
    real (kind=pr)                  :: rad, drad
    real (kind=pr)                  :: m, dm
    real (kind=pr)                  :: P, dP
    real (kind=pr)                  :: cs2, mp, rho, nb
    real (kind=pr)                  :: phi_imax
    integer                         :: i
    !
    ! for the spline routine
    !
    integer                             :: ISPL = 1
    real (kind=pr), dimension(1)        :: xin,yout
    !  real (kind=pr), dimension(tov_neos) :: help,au
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (lverb_tov) write(*,*)" - Enter tovSolver_setup_MR_radius_Euler"
    !
    ! Spline are already computed
    !  ISPL = 1
    !
    ! scale parameter
    tov%rhoav = CST_Msol/((4./3.)*CST_pi*(CST_rshsol**3))
    !
    ! Initial conditions
    !  do i=1,eos%neos
    !     write(*,*)log10(nbc),i,eos%EosLogNba(i),eos%EosLogPre(i),eos%neos
    !  enddo
    !
    if (lverb_tov) write(*,*)"initial condition:",eos%neos
    xin(1) = log10(nbc) !central baryon-density fm-3
    !
    call spls3(eos%EosLogNba,eos%EosLogPre,eos%neos,xin,yout,1, &
         & spline%helpNPre,spline%auNPre,1,ISPL)
    pc = 10**yout(1) !central pressure dyn/cm2
    if (lverb_tov) write(*,'(a20,d14.4)')"Central pressure:",pc
    tov%Pc = pc
    !
    if (lcs2) then
       call spls3(eos%EosLogNba,eos%EosLogCs2,eos%neos,xin,yout,1, &
            & spline%helpNPre,spline%auNPre,1,ISPL)
       cs2c = 10**yout(1) !central sound speed
       if (lverb_tov) write(*,'(a20,d14.4)')"Central sound speed:",cs2c
       tov%cs2c = cs2c
    endif
    !
    !  write(*,*)"initial condition"
    !  call spls3(eos%EosLogNba,eos%EosLogRho,eos%neos,xin,yout,1,help,au,1,0)
    !  rhoc = 10**yout(1) !central energy-density in g/cm3
    !  if (lverb_tov) write(*,*)"Central rho 1",rhoc
    !
    call spls3(eos%EosLogNba,eos%EosLogRho,eos%neos,xin,yout,1, &
         & spline%helpNRho,spline%auNRho,1,ISPL)
    rhoc = 10**yout(1) !central energy-density in g/cm3
    !rhoc = yout(1) !central energy-density in g/cm3
    if (lverb_tov) write(*,'(a20,d14.4)')"Central rho",rhoc
    tov%rhoc = rhoc
    !  stop
    !
    tov%radcc   = 0._pr ! radius of the inner crust (initialisation)
    tov%raddrip  = 0._pr ! radius of the inner-outer crust transition (initialisation)
    tov%nbaryon = 0._pr ! Number of baryons
    tov%mp      = 0.d0 ! proper mass
    !
    ! initilization of the variables
    !
    rad  = inp%dradmax
    drad = inp%dradmax
    m    = 0._pr ! central mass in unit of CST_msol
    mp   = 0._pr ! central mass in unit of CST_msol
    P    = 1._pr ! central pressure
    cs2  = 0.0
    i    = 1
    !
    ! initialization of the arrays
    !
    tov%radi(1)  = rad
    tov%dradi(1) = inp%dradmax
    tov%phivr(1) = 0._pr
    tov%mvr(1)   = 0._pr
    tov%mpvr(1)  = 0._pr
    tov%pvr(1)   = Pc
    tov%nbvr(1)  = nbc
    tov%rhovr(1) = rhoc
    !
    tov%radcc       =  0.0
    tov%radcc_err   =  0.0
    tov%raddrip     =  0.0
    tov%raddrip_err = 0.0
    !
    if (lverb_tov) write(*,'(a20,3d14.4)')"enter loop", P, inp%pressMin, Pc
    if (lverb_tov) write(*,'(a8,3a14)')"i","nb","rho","cs2"
    !
    radloop: DO WHILE ( P > inp%pressMin / Pc )
       !
       xin(1) = log10( P * Pc )
       !
       call spls3(eos%EosLogPre,eos%EosLogNba,eos%neos,xin,yout,1, &
            & spline%helpPNba,spline%auPNba,1,ISPL)
       nb = 10**yout(1) ! baryon density
       !
       xin(1) = yout(1)
       !
       call spls3(eos%EosLogNba,eos%EosLogRho,eos%neos,xin,yout,1, &
            & spline%helpNRho,spline%auNRho,1,ISPL)
       rho = 10**yout(1) ! energy-density
       !
       if (lcs2) then
          call spls3(eos%EosLogNba,eos%EosLogCs2,eos%neos,xin,yout,1, &
               & spline%helpNCs2,spline%auNCs2,1,ISPL)
          cs2 = 10**yout(1)
       endif
       !
       if (lverb_tov.and.mod(i,100).eq.0) write(*,'(i8,3d14.4)')i, nb, rho, cs2
       !
       if (lcrust.and.rho.gt.eos%rhocc) then
          tov%radcc     = rad
          tov%radcc_err = drad
       endif
       if (lcrust.and.rho.gt.eos%rhodrip) then
          tov%raddrip = rad
          tov%raddrip_err = drad
       endif
       !
       ! step dm
       !
       dm = ( 3. / tov%rhoav ) * rho * ( rad**2 ) * drad
       !
       ! step dP
       !
       dP = drad / ( 2. * Pc * rad * ( m - rad ) ) * rho * CST_clight**2 * &
            &        ( 1. + Pc * P / ( rho * CST_clight**2 ) ) * &
            &        ( m + 3. * Pc * P * rad**3 / ( tov%rhoav * CST_clight**2 ) )
       !
       tov%nbaryon = tov%nbaryon + rad**2 * nb / sqrt( 1.0 - m / rad ) * drad
       !
       ! change the integration step
       !
       !         if ( dabs(dP/P) < 1.d-6 ) drad=drad*2.2
       !         if ( dabs(dP/P) > 1.d-2 ) drad=drad/2.0
       !         if ( drad < 1.d-4) drad = 1.d-4
       if ( dabs(dP/P) > 1.d-2 ) drad=drad/2.0
       if ( drad < inp%dradmin) drad = inp%dradmin
       !
       ! increment
       !
       m   = m + dm
       mp  = mp + dm / sqrt( 1.0 - m / rad )
       P   = P + dP
       rad = rad + drad
       i   = i + 1
       !
       ! Store
       !
       tov%radi(i)  = rad
       tov%dradi(i) = drad
       tov%mvr(i)   = m
       tov%mpvr(i)  = mp
       tov%pvr(i)   = p*Pc
       tov%nbvr(i)  = nb
       tov%rhovr(i) = rho
       tov%cs2vr(i) = cs2
       tov%phivr(i) = tov%phivr(i-1) - pc / ( rho * CST_clight**2 + pc * P ) * dP

       !write(*,'(i6,6d12.3)')i, rad*CST_rshsol/1.d5, nb, rho, p, cs2, m
       !
       !     write(33,'(i6,5e12.3)')i,rad*CST_rshsol/1.d5,nb,rho,p,cs2

       if (rad*CST_rshsol/1.d5.ge.100.0) exit
       if (i.ge.tov_nrad) then
          write(*,*)"tovMod: increase tov_nrad stop",tov_nrad,i
          stop
          exit
       endif
       !
    END DO radloop
    !  read(*,*)
    !
    ! Store results
    !
    tov%imax       = i - 1
    tov%radtot     = rad - drad/2.0
    tov%radtot_err = drad/2.0
    tov%m          = tov%mvr(tov%imax)
    tov%m_err      = tov%mvr(tov%imax+1) - tov%mvr(tov%imax)
    ! proper mass
    tov%mp         = tov%mpvr(tov%imax)
    ! Baryon number 
    tov%nbaryon    = tov%nbaryon * 4. * CST_pi * ( CST_rshsol * 1.d13 )**3
    ! Gravitational redshift
    tov%zsurf = 1._pr / sqrt( 1._pr - tov%mvr( tov%imax ) / tov%radtot ) - 1._pr
    ! Binding energy in unit(?)
    tov%be = ( CST_mfe * tov%nbaryon - tov%mvr( tov%imax ) * CST_Msol )*1.d-3 / CST_ev2kg * CST_ev2J / CST_erg2J
    ! Baryon mass in Msol
    tov%mbar = CST_mfe * tov%nbaryon / CST_Msol
    !
    ! Minumum period in ms (From Chabanat NPA627 page 710 (1997)
    !
    tov%pmin = 1.0 / 1.22 / sqrt( tov%m ) * ( tov%radtot * CST_rshsol / 1.d5 / 10.)**(3./2.)
    !    
    ! Calculate the gravitational field phi(r) 
    ! with the boundary condition phi(R)=1/2*LOG(1-2GM/R)
    !
!    phi_imax = 0.5 * dlog( 1.0 - tov%mvr( tov%imax ) / tov%radi( tov%imax ) )
    philoop: DO i = 1, tov%imax
       tov%phivr(i) = tov%phivr(i) - tov%phivr(tov%imax) + phi_imax
    END DO philoop
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
    if (lverb_tov) write(*,*)" - Exit tovSolver_setup_MR_radius_Euler"
    !
  END SUBROUTINE tovSolver_setup_MR_radius_Euler
  !
  !
  ! Calculate the moment of inertia for slow rotating stars
  ! according to the Hartle approximation (Astro. Journ. 150, page 1005 (1967) )
  ! mi is the classical one
  ! migr is the GR one 
  !
  SUBROUTINE tovSolver_setup_MI_radius_Euler(inp,tov,tov_rot)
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
    TYPE (TY_TOV_inputs),  intent(in)    :: inp
    TYPE (TY_TOV_outputs), intent(in)    :: tov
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
    real (kind=pr), dimension(tov_nrad) :: ajj, aom
    !
    real (kind=pr)                  :: djj, dom
    real (kind=pr)                  :: xfac
    real (kind=pr)                  :: rad
    integer                         :: i
    real (kind=pr)                  :: mi, migr
    !
    ! for the spline routine
    !
    real (kind=pr), dimension(1)        :: xin,yout
    real (kind=pr), dimension(tovSolver_nden) :: help,au
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    xfac = 8._pr * CST_pi / 3._pr * CST_rshsol**5
    !
    ! first calculate the auxilary functions j and omega
    !
    ajj(1) = 0._pr
    aom(1) = inp%aom0
    !
    jomloop : do i = 2, tov%imax + 1
       !
       djj = 8.0 * CST_pi / 3.0 * CST_rshsol**5 * tov%dradi(i) * tov%rhovr(i-1) * aom(i-1) * &
            & tov%radi(i-1)**4 * ( 1.0 + tov%pvr(i-1) / ( tov%rhovr(i-1) * CST_clight**2 ) ) *&
            & dexp( - tov%phivr(i-1) ) / dsqrt( 1.0 - tov%mvr(i-1) / tov%radi(i-1) )
       !
       dom = CST_G / ( CST_rshsol**3 * CST_clight**2 ) * tov%dradi(i) * ajj(i-1) * &
            & dexp( tov%phivr(i-1) ) / dsqrt( 1.0 - tov%mvr(i-1) / tov%radi(i-1) ) &
            & / tov%radi(i-1)**4
       !
       ajj(i) = ajj(i-1) + djj
       aom(i) = aom(i-1) + dom
    enddo jomloop
    !
    tov_rot%omega = aom( tov%imax ) + 2.0 * CST_G * ajj( tov%imax ) / &
         & ( CST_rshsol**3 * CST_clight**2 * tov%radi( tov%imax )**3 )
    !
    ! now calculate the moment of inertia
    !
    mi   = 0._pr
    migr = 0._pr
    !
    do i = 1, tov%imax
       !
       rad = tov%radi(i) !*CST_rshsol/1.d5
       mi   = mi   + rad**4 * tov%rhovr(i) * tov%dradi(i)
       migr = migr + rad**4 * tov%rhovr(i) * ( 1.0 + tov%pvr(i) / ( CST_clight**2 * tov%rhovr(i) ) ) &
            & * dexp( - tov%phivr(i) ) / ( 1.0 - tov%mvr(i) / rad ) * &
            & aom(i) / tov_rot%omega * tov%dradi(i)
    enddo
    tov_rot%mi     = mi * xfac
    tov_rot%mi_err = tov%radi( tov%imax + 1 )**4 * tov%rhovr( tov%imax + 1 ) * tov%dradi( tov%imax + 1 ) * xfac
    !
    tov_rot%migr     = migr * xfac
    tov_rot%migr_err = tov%radi( tov%imax + 1 )**4 * tov%rhovr( tov%imax + 1 ) * tov%dradi( tov%imax + 1 ) &
         *( 1.0 + tov%pvr( tov%imax + 1 ) / ( tov%rhovr( tov%imax + 1 ) * CST_clight**2 ) ) &
         * dexp(- tov%phivr( tov%imax + 1 ) ) / ( 1.0 - tov%mvr( tov%imax + 1 ) / tov%radi( tov%imax + 1 ) ) &
         * aom( tov%imax + 1 ) / tov_rot%omega * xfac
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
  END SUBROUTINE tovSolver_setup_MI_radius_Euler
  !
  !
  ! Calculate the tidal deformability
  !
  SUBROUTINE tovSolver_setup_TD_radius_Euler(inp, tov, lcs2, tov_td)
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
    TYPE (TY_TOV_inputs),  intent(in)    :: inp
    TYPE (TY_TOV_outputs), intent(in)    :: tov
    logical,               intent(in)    :: lcs2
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
    real (kind=pr)                  :: rad, drad
    integer                         :: irad
    !
    ! for tidal polarisability
    real (kind=pr)                  :: y, dy
    real (kind=pr)                  :: func_F, func_r2Q
    real (kind=pr)                  :: func_r2Q1, func_r2Q2, func_r2Q3
    !
    ! =====================
    ! START ROUTINE
    ! =====================
    !
    if (.not.lcs2) then
       write(*,*)' cs2 is not given!'
       stop "tovSolver_setup_TD_radius_Euler"
    endif
    y = 2._pr ! central value for y
    !
    !write(*,*)"loop L:",tov%imax
    !
    tdloop : do irad = 2, tov%imax + 1
       !
       rad  = tov%radi(irad)
       drad = tov%dradi(irad)
       ! Tidal polarisability:
       func_F = ( 1._pr - 3.0 / 2.0 * ( tov%rhovr(irad) / tov%rhoav ) * rad**2 * &
            & ( 1._pr - tov%pvr(irad) / ( tov%rhovr(irad) * CST_clight**2 ) ) ) * rad / ( rad - tov%mvr(irad) )
       !
       func_r2Q1 = 3.0 / 2.0 * ( tov%rhovr(irad) / tov%rhoav ) * (rad**3) / ( rad - tov%mvr(irad) ) * &
            & ( 5._pr + 9. * tov%pvr(irad) / ( tov%rhovr(irad) * CST_clight**2 ) + &
            & ( 1._pr + tov%pvr(irad) / ( tov%rhovr(irad) * CST_clight**2 ) ) / tov%cs2vr(irad) )
       !
       func_r2Q2 = - 6._pr * rad / ( rad - tov%mvr(irad) )
       !
       func_r2Q3 = - ( tov%mvr(irad) + 3. * rad**3 * tov%pvr(irad) / ( tov%rhoav * CST_clight**2 ) )**2 /&
            & ( rad - tov%mvr(irad) )**2
       !
       func_r2Q = func_r2Q1 + func_r2Q2 + func_r2Q3
       !
       dy = - drad / rad * ( y**2 + y * func_F + func_r2Q )
       !
       y    = y + dy
       !
       !     write(66,*)irad,rad,tov%nbvr(irad),func_F,func_r2Q,dy,y,( 1._pr + tov%pvr(irad) / ( tov%rhovr(irad) * CST_clight**2 ) ) / tov%cs2vr(irad)
       !write(*,*)irad, rad, drad, func_F, func_r2Q, dy, y
       !write(*,*)irad, rad, y, tov%cs2vr(irad), func_r2Q1, func_r2Q2, func_r2Q3
       !     write(*,*)irad,rad,tov%rhovr(irad)/tov%rho_av,tov%pvr(irad)/tov%rhovr(irad)
       !
       ! Store
       !
       tov_td%y(irad)  = y
       tov_td%dy(irad)  = dy/drad
       tov_td%func_F(irad)  = func_F
       tov_td%func_r2Q(irad)  = func_r2Q
       !
    enddo tdloop
    tov_td%yR       = y - dy / 2.0
    tov_td%yR_err   = dy / 2.0
    tov_td%beta     = 0.5 * tov%m / tov%radtot
    tov_td%beta_err = 0.5 * ( tov%m_err / tov%radtot + tov%m * tov%radtot_err / tov%radtot**2 )
    tov_td%k2       = 8._pr / 5._pr * tov_td%beta**5 * ( 1. - 2. * tov_td%beta )**2 * &
         & ( 2. - tov_td%yR + 2. * ( tov_td%yR - 1. ) * tov_td%beta ) / &
         & ( 2. * tov_td%beta * ( 6. - 3. * tov_td%yR + 3. * tov_td%beta * ( 5.*tov_td%yR - 8. ) ) + &
         &   4. * tov_td%beta**3 * ( 13. - 11. * tov_td%yR + tov_td%beta * ( 3.*tov_td%yR - 2. ) + &
         &   2. * tov_td%beta**2 * ( 1. + tov_td%yR ) ) + &
         &   3. * ( 1. - 2. * tov_td%beta )**2 * ( 2. - tov_td%yR + 2. * tov_td%beta * ( tov_td%yR - 1. ) ) * &
         &   log( 1._pr-2.*tov_td%beta) &
         & )
    tov_td%k2_err   = 0._pr ! to be calculated
    tov_td%tdlda   = 2._pr/3._pr * tov_td%k2 / tov_td%beta**5
    tov_td%tdlda_err = 2._pr/3._pr * ( 5 * tov_td%k2 * tov_td%beta_err / tov_td%beta**6 + tov_td%k2_err / tov_td%beta**5 )
    !
    ! =====================
    ! END ROUTINE
    ! =====================
    !
  END SUBROUTINE tovSolver_setup_TD_radius_Euler
  !
  !
end MODULE tovSolverEuler
