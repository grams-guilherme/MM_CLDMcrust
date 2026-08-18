!
!
! =============================================================  
!
!                        Module NLE
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!   Find the solution of non-linear multidimensional equations.
!
! ---------------------Public subroutines----------------------
!   nles(fcn,x,stp,eps,n):
!     Find the solution of non-linear equations using the simple
!     sequant algorithm. Very pedestrian but robust algorithm.
!         n: number of equations (dimension of the system to solve)
!         x: variables of the minimization
!         stp: step
!         eps: accuracy to reach
!     The system of multidimensional equations is writen in fcn(x,y,n) 
!     which is defined in the module nle_fcn.
!
!   nles2(fcn,x,stp,eps,n):
!     Find the solution of non-linear equations moving in the multidimensional
!     space at each iteration. Still pedestrian, can go faster but less
!     robust than nles.
!         n: number of equations (dimension of the system to solve)
!         x: variables of the minimization
!         stp: step
!         eps: accuracy to reach
!     The system of multidimensional equations is writen in fcn(x,y,n) 
!     which is defined in the module nle_fcn.
!
! --------------------Private subroutines----------------------
!
!   function norm(y,n)
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! Date: 10-10-2009
! Latest revision - 19-10-2011
! -------------------------------------------------------------


module NLE

  use acc;
  use commType

  implicit none

  public

!  real (kind=pr), private :: norm
  
contains


  subroutine nles(fcn,x,stp,eps,n,nor,ifail)

    use acc; use cst;

    implicit none

! interface to recognize crust souboutine and function ?
!    interface
!       subroutine crust_sna(x,y,n)
!         use acc;
!         implicit none
!         real (kind=pr), dimension(n), intent(in)  :: x
!         integer, intent(in)                       :: n
!         real (kind=pr), dimension(n), intent(out) :: y
!       end subroutine crust_sna
!    end interface

    interface
       subroutine fcn(x,y,n,ifail)
         use acc
         implicit none
         real (kind=pr), dimension(n), intent(inout)  :: x
         integer, intent(in)                          :: n
         real (kind=pr), dimension(n), intent(out)    :: y
         integer, intent(inout)                       :: ifail
       end subroutine fcn
    end interface

    !input variables
    integer, intent(in)          :: n
    real (kind=pr), intent(in)   :: eps
    ! output variables
    real (kind=pr), intent(out)  :: nor
    integer, intent(out)         :: ifail
    ! input and output variables
    real (kind=pr), dimension(n), intent(inout) :: x,stp
    ! local variables
    integer                      :: i, j, k
    integer                      :: in, in2, ii
    !integer                      :: in, in2, icount, ii
    real (kind=pr), dimension(n) :: y0, y1, y2
    real (kind=pr)               :: nor0, nor1
    real (kind=pr)               :: rr
    logical                      :: test

    ifail = 0

    nor1 = 10._pr

    in=0

    do while (nor1 > eps)

       in = in+1

       if (ifail.ne.0) exit

       ! loop over the variables x(1), x(2), ...
       loopi : do i=1,n

          ! the variables stored in x are given in the argument of the
          ! routine for the first iteration, and are incremented in this
          ! loop to reached the zeros of y.
          call fcn(x,y0,n,ifail)
!          write(*,*)in,i,ifail,x(:)
          if (ifail.ne.0) exit

          ! calculate the norm of y0
          nor0 = norm(y0,n)

          ii = 1
          test = .true.
          !icount = 1
          ! this loop increaments the variable x(i) while y(i) decreases
          ! in absolute value
          do while (test)

             x(i)=x(i)+stp(i)

             call fcn(x,y1,n,ifail)
             if (ifail.ne.0) exit
             nor1 = norm(y1,n)
!             write(*,*)'stop?',nor1, nor0, eps, ifail,test

             ! if y(i) increases, change the sign of the step, decreases it,
             ! and go to the next variable
             if ( nor1 > nor0 ) then
                stp(i)=-stp(i)/3._pr
                test=.false.
             endif

             ! acceleration of the step to avoid being stuck into the wild
!             if (ii.eq.4) stp(i)=3._pr*stp(i)
!             if (ii > 10) stp(i)=(ii-9._pr)*stp(i)
             if ( mod(ii,5).eq.0) stp(i)=2._pr*stp(i)

             y0=y1
             nor0=nor1
             ii=ii+1

          enddo

       enddo loopi

       if (in.eq.2000) then
          write(*,*)'Too much iteration, stop 1'
          ifail=1
       endif

    enddo

    nor=nor1

  end subroutine nles




  subroutine nles2(fcn,x,stp,eps,n)

    use acc; use cst;

    implicit none

    interface
       subroutine fcn(x,y,n)
         use acc
         implicit none
         real (kind=pr), dimension(n), intent(in)  :: x
         integer, intent(in)                       :: n
         real (kind=pr), dimension(n), intent(out) :: y
       end subroutine fcn
    end interface

    !input variables
    integer, intent(in)          :: n
    real (kind=pr), intent(in)   :: eps
    ! input and output variables
    real (kind=pr), dimension(n), intent(inout) :: x,stp
    ! local variables
    integer                      :: i, j, k, in, in2, icount
    real (kind=pr), dimension(n) :: y0, y1, y2
    real (kind=pr)               :: nor0, nor1
    logical                      :: test

    in=0

    call fcn(x,y1,n)
    nor1 = norm(y1,n)

    do while (nor1 > eps)

       y0=y1
       nor0=nor1

       in=in+1

       x(:)=x(:)+stp(:)
       call fcn(x,y1,n)
       nor1 = norm(y1,n)

       do i=1,n
          if ( y0(i)*y1(i) < 0._pr ) then
             in2=1+in/(n)
             stp(i)=-stp(i)/real(in2)
          endif
       enddo

       if (in.eq.10000) then
          write(*,*)'Too much iteration, stop'
          stop
       endif

    enddo

  end subroutine nles2




  function norm(y,n)

    use acc;

    implicit none

    real (kind=pr) :: norm 
    !input variables
    integer, intent(in)                      :: n
    real (kind=pr), dimension(n), intent(in) :: y
    ! local variables
    integer :: i

    norm = 0._pr
    do i=1,n
       norm=norm+y(i)**2
    enddo

    norm=sqrt(norm)

  end function norm



  subroutine nle_NewtonRhapson(fcn,x,eps,n,iJacNum,ifail,iter)

    use acc; use cst;

    implicit none

    interface
       subroutine fcn(x,y,dydx,n,ifail)
         use acc
         implicit none
         real (kind=pr), dimension(n), intent(inout) :: x
         integer, intent(in)                         :: n
         real (kind=pr), dimension(n), intent(out)   :: y
         integer, intent(inout)                      :: ifail
         real (kind=pr), dimension(n,n), intent(out) :: dydx  !jacobian
       end subroutine fcn
    end interface
    !
    !input variables
    !
    integer, intent(in)          :: n
    real (kind=pr), intent(in)   :: eps
    integer, intent(in)          :: iJacNum
    !
    ! output variables
    !
    integer, intent(out)         :: ifail
    integer, intent(out)         :: iter
    !
    ! input and output variables
    !
    real (kind=pr), dimension(n), intent(inout) :: x
    !
    ! local variables
    !
    integer                        :: i, max_it, l 
    real (kind=pr), dimension(n)   :: y, z, xTemp
    real (kind=pr), dimension(n,n) :: dydx, dydxp  !jacobian
    real (kind=pr), dimension(n)   :: xp, yp, xpStep
    integer                        :: ip, ip2
    real (kind=pr)                 :: accur
    !
    ! intialize
    !
    ifail  = 0
    max_it = 100
    iter   = 1
    do l = 1, n
       y(l) = 500.
    enddo

!loop on variables
    do i = 1,n  
       xTemp(i) = x(i)        !temporary value of x
    enddo
!begin iteration
    do
       !
       xpStep(:) = 0.000001 * x(:)
       !
       call fcn(x,y,dydx,n,ifail)
       !
       if (ifail.eq.1) then
          if (lverb_newraph) write(*,*)'ifail 1 from fcn,ifail =',ifail
          !write(*,*)'x(:) =', x(:)
          !write(*,*)'y(:) =', y(:)
          if (lverb_newraph)  write(*,*)'exit'
          exit
       endif
       !  test solution
       accur = sqrt( sum(y(:)**2) )
       if (accur.lt.eps) then
          ifail = 0
          !write(*,*)'Solution found after',iter,'iterations'
          !write(*,*)'x(:) =', x(:)
          !write(*,*)'y(:)=', y(:)
          exit
       endif
       ! if iJacNum=1, then performs numerical derivatives instead of analytical
       if (iJacNum.eq.1) then
          do ip = 1, n
             xp(:) = x(:)
             xp(ip) = x(ip) + xpStep(ip)
             call fcn(xp,yp,dydxp,n,ifail)
             do ip2 = 1, n
                dydx(ip,ip2) = ( yp(ip2) - y(ip2) ) / xpStep(ip)
             enddo
             !write(*,*)'ip,ip2,dydx',ip,ip2,(dydx(ip,ip2),ip2=1,n)
          enddo
       endif
       !
       ! call subroutine to calculate Jacobian inverse -> z (step)
       !
       call  nle_Jacobian(dydx,y,n,z)
       !
       ! step must be decelerate at the begining
       !
       if (iter.lt.10) z(:) = 0.3 * z(:)
       !
       ! build new vector x
       !
       do i = 1, n
          x(i) = xTemp(i) - z(i)
          if(x(i) < 0.0 ) then
             x(i) = 0.5 * xtemp(i)
          endif
          xTemp(i) = x(i)
       enddo
       !
       !
       !
       if (iter > max_it) then
          if (lverb_newraph) then
             write(*,*)'=============================================='
             write(*,*)'Too much iteration, exit. iter=',iter
             write(*,*)'=============================================='
             write(*,*)'x(:) =', x(:),n,iter
             write(*,*)'y(:) =', y(:),ifail
             !             write(*,*)'exit and continue',iter
          endif
          ifail = 1
          exit
          !stop
       endif
       !
       iter = iter + 1
       !
    enddo
    !    
  end subroutine nle_NewtonRhapson

!===========================================================
!===========================================================
 
  subroutine nle_Jacobian(dydx,y,n,z)
!===========================================================
! Calculate de Jacobian of 2x2 and 3x3 matrix
!-----------------------------------------------------------
! input ...
! dydx(n,n) : array of derivatives of functions in all variables
! y(n)      : vector of functions 
! n         : number of equations (size of matrix J)
! output ...
! z(n)      : z(n) = J(n,n)^-1 x y(n)
! returns z(n) that is the multiplication of the inverse of the Jacobian
! with the column of functions
! to be used in Newton-Rhapson method
!===========================================================
    use acc;
    use matinv;
     
    implicit none 
  
    integer, intent(in)                        :: n
    real (kind=pr), dimension(n,n), intent(in) :: dydx
    real (kind=pr), dimension(n),   intent(in) :: y
    real (kind=pr), dimension(n),   intent(out):: z

    ! local variables
!    COMPLEX (KIND=PR), POINTER     :: jac(:,:), jacinv(:,:), yc(:), zc(:)
!    COMPLEX (KIND=PR)              :: det_Jc
!    integer                        :: ialloc
    integer                        :: i, j 
    real (kind=pr), dimension(n,n) :: cof
    real (kind=pr), dimension(n,n) :: JacInv
    real (kind=pr)                 :: det_J

! define z(n) function to be used in the iteration
    if (n.eq.1) then
! define z = y/dy for the 1-dimension case
       z(1) =  y(1)/dydx(1,1) 
! 	write(*,*)'z',z(:)

    elseif (n.eq.2) then
! define inverse of Jacobian for the 2x2 case
! Define determinant of the Jacobian
       det_J = dydx(1,1) * dydx(2,2) - dydx(2,1) * dydx(1,2)

! define z(:) = [J(x1,x2)]^-1 * y() /det(J)
       z(1) = ( y(1) * dydx(2,2) - y(2) * dydx(2,1))/det_J 
       z(2) =(- y(1) * dydx(1,2) + y(2) * dydx(1,1))/det_J 

    elseif (n.eq.3) then
!define matrix of cofactors of the Jacobian = cof(line,column) 
       cof(1,1) =  dydx(2,2) * dydx(3,3) - dydx(3,2) * dydx(2,3)
       cof(1,2) = - (dydx(1,2) * dydx(3,3) - dydx(3,2) * dydx(1,3) )
       cof(1,3) =  dydx(1,2) * dydx(2,3) - dydx(2,2) * dydx(1,3)
       cof(2,1) = - (dydx(2,1) * dydx(3,3) - dydx(3,1) * dydx(2,3) )
       cof(2,2) =  dydx(1,1) * dydx(3,3) - dydx(3,1) * dydx(1,3)
       cof(2,3) = - (dydx(1,1) * dydx(2,3) - dydx(2,1) * dydx(1,3) )
       cof(3,1) =  dydx(2,1) * dydx(3,2) - dydx(3,1) * dydx(2,2)
       cof(3,2) = - (dydx(1,1) * dydx(3,2) - dydx(3,1) * dydx(1,2) )
       cof(3,3) =  dydx(1,1) * dydx(2,2) - dydx(2,1) * dydx(1,2)
 
! define determinant of the Jacobian
       det_J = dydx(1,1) * cof(1,1) + dydx(2,1) * cof(1,2) + dydx(3,1) * cof(1,3)  
 
! define inverse of Jacobian, J^-1 = det(J)^-1 * cof(n,n) 
!  do i = 1, n
!      do j = 1, n
!		write(*,*)'i,j,cof(i,j)',i,j,cof(i,j)
!		inv_J(i,j) = cof(i,j)/det_J
!      enddo
! enddo

! defines vector: z(n) = J^-1 * y, to be used in NewtonRhapson 
       z(1) = (cof(1,1) * y(1) + cof(2,1) * y(2) + cof(3,1) * y(3)) /det_J
       z(2) = (cof(1,2) * y(1) + cof(2,2) * y(2) + cof(3,2) * y(3)) /det_J
       z(3) = (cof(1,3) * y(1) + cof(2,3) * y(2) + cof(3,3) * y(3)) /det_J

       ! test of the inverse calculation:
!       call inverse(dydx,JacInv,n)

!       z(:) = 0._pr
!       do j=1,n
!          do i=1,n
!             z(j) = z(j) + Jacinv(i,j)*y(i)
!          enddo
!       enddo
       
    elseif (n.ge.4) then

       call inverse(dydx,JacInv,n)

       z(:) = 0._pr
       do j=1,n
          do i=1,n
             z(j) = z(j) + Jacinv(i,j)*y(i)
          enddo
       enddo
       
       ! allocate arrays
!       allocate(jac(1:n,1:n),stat=ialloc)
!       allocate(jacinv(1:n,1:n),stat=ialloc)
!       allocate(yc(1:n),stat=ialloc)
!       allocate(zc(1:n),stat=ialloc)

!       jac(:,:) = cmplx ( dydx(:,:) ) 
!       yc(:) = cmplx ( y(:) ) 
       ! compute the inverse of the jacobian
!       CALL CMATINV(n,n,jac,jacinv,det_Jc)
       ! multiplicate jacinv by y -> z
!       CALL MATMUL(jacinv,yc,zc,n,1)
!       z(:) = real (zc(:) )
!       deallocate(jac,jacinv,yc,zc)

    endif
 
  end subroutine nle_Jacobian
 


  
end module NLE
