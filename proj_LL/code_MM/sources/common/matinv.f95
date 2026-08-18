!
! =============================================================
!
!                        MODULE MATINV
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!
!
! --------------------Public subroutines-----------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! Date: 25-07-2012
! Latest revision - 25-07-2012
! -------------------------------------------------------------

module matinv

  implicit none

  public

  ! global private variables
  !  type (eos_input), private    :: EOSNPE_eosi

  ! private routines
  !  private :: fchimag0,         &
  !             fchireal0_ajs


contains

  subroutine inverse(a,c,n)
    !============================================================
    ! Inverse matrix
    ! Method: Based on Doolittle LU factorization for Ax=b
    ! Alex G. December 2009
    !-----------------------------------------------------------
    ! input ...
    ! a(n,n) - array of coefficients for matrix A
    ! n      - dimension
    ! output ...
    ! c(n,n) - inverse matrix of A
    ! comments ...
    ! the original matrix a(n,n) will be destroyed 
    ! during the calculation
    !===========================================================
    implicit none 
    integer n
    double precision a(n,n), c(n,n)
    double precision L(n,n), U(n,n), b(n), d(n), x(n)
    double precision coeff
    integer i, j, k

    ! step 0: initialization for matrices L and U and b
    ! Fortran 90/95 aloows such operations on matrices
    L=0.0
    U=0.0
    b=0.0

    ! step 1: forward elimination
    do k=1, n-1
       do i=k+1,n
          coeff=a(i,k)/a(k,k)
          L(i,k) = coeff
          do j=k+1,n
             a(i,j) = a(i,j)-coeff*a(k,j)
          end do
       end do
    end do

    ! Step 2: prepare L and U matrices 
    ! L matrix is a matrix of the elimination coefficient
    ! + the diagonal elements are 1.0
    do i=1,n
       L(i,i) = 1.0
    end do
    ! U matrix is the upper triangular part of A
    do j=1,n
       do i=1,j
          U(i,j) = a(i,j)
       end do
    end do

    ! Step 3: compute columns of the inverse matrix C
    do k=1,n
       b(k)=1.0
       d(1) = b(1)
       ! Step 3a: Solve Ld=b using the forward substitution
       do i=2,n
          d(i)=b(i)
          do j=1,i-1
             d(i) = d(i) - L(i,j)*d(j)
          end do
       end do
       ! Step 3b: Solve Ux=d using the back substitution
       x(n)=d(n)/U(n,n)
       do i = n-1,1,-1
          x(i) = d(i)
          do j=n,i+1,-1
             x(i)=x(i)-U(i,j)*x(j)
          end do
          x(i) = x(i)/u(i,i)
       end do
       ! Step 3c: fill the solutions x(n) into column k of C
       do i=1,n
          c(i,k) = x(i)
       end do
       b(k)=0.0
    end do

  end subroutine inverse



  !      SUBROUTINE MATMUL(A,B,C,N,M)
  !      SUBROUTINE CMATINV(N,M,AA,BB,DET)


  !***********************************************
  !* SOLVING A COMPLEX LINEAR MATRIX SYSTEM AX=B *
  !* with Gauss-Jordan method using full pivoting*
  !* at each step. During the process, original  *
  !* A and B matrices are destroyed to spare     *
  !* storage location.                           *
  !* ------------------------------------------- *
  !* INPUTS:    A    COMPLEX MATRIX N*N          *
  !*            B    COMPLEX MATRIX N*M          *
  !* ------------------------------------------- *
  !* OUTPUTS:   A    INVERSE OF A N*N            *
  !*            DET  COMPLEX DETERMINANT OF A    *
  !*            B    SOLUTION MATRIX N*M         *
  !* ------------------------------------------- *
  !* NOTA - If M=0 inversion of A matrix only.   *
  !***********************************************
  SUBROUTINE CMATINV(N,M,AA,BB,DET)

    use ACC;

    REAL (KIND=PR), PARAMETER :: EPSMACH=2.E-12
    INTEGER, intent(in) :: N, M
    COMPLEX (KIND=PR) :: AA(N,N), BB(N,M), DET
    ! local variables
    INTEGER :: I, J, K, IK, JK
    INTEGER :: ialloc
    INTEGER, POINTER :: PC(:), PL(:)
    COMPLEX (KIND=PR), POINTER :: CS(:)
    COMPLEX (KIND=PR) :: PV, TT
    REAL (KIND=PR) :: PAV

    !Initializations :
    allocate(PC(1:N),stat=ialloc)
    allocate(PL(1:N),stat=ialloc)
    allocate(CS(1:N),stat=ialloc)
    DET=CMPLX(1.0,0.0)
    DO I=1,N
       PC(I)=0
       PL(I)=0
       CS(I)=CMPLX(0.0,0.0)
    END DO
    !main loop                                                                   
    DO K=1,N                                                                  
       !Searching greatest pivot:                                               
       PV=AA(K,K)                                                              
       IK=K                                                                    
       JK=K                                                                    
       PAV=ABS(PV)                                                            
       DO I=K,N                                                                
          DO J=K,N                                                              
             IF (ABS(AA(I,J)).GT.PAV) THEN                                      
                PV=AA(I,J)                                                        
                PAV=ABS(PV)                                                      
                IK=I                                                              
                JK=J                                                              
             ENDIF
          ENDDO
       ENDDO

       !Search terminated, the pivot is in location I=IK, J=JK.
       !Memorizing pivot location: :                                        
       PC(K)=JK                                                                
       PL(K)=IK                                                                

       !Determinant DET is actualised
       !If DET=0, ERROR MESSAGE and STOP
       !Machine dependant EPSMACH equals here 2.E-12                                        

       IF (IK.NE.K) DET=-DET                                                   
       IF (JK.NE.K) DET=-DET                                                   
       DET=DET*PV                                                              
       IF (ABS(DET).LT.EPSMACH) THEN                                          
          !Error message and Stop                                                     
          PRINT 10                                                              
          STOP                                                                  
       ENDIF

       !POSITIONNING PIVOT IN K,K:                                              
       IF(IK.NE.K) THEN                                                        
          DO I=1,N                                                              
             !EXCHANGE LINES IK and K:                                            
             TT=AA(IK,I)                                                         
             AA(IK,I)=AA(K,I)                                                    
             AA(K,I)=TT                                                          
          ENDDO
       ENDIF
       IF (M.NE.0) THEN                                                          
          DO I=1,M                                                               
             TT=BB(IK,I)                                                           
             BB(IK,I)=BB(K,I)                                                      
             BB(K,I)=TT                                                            
          ENDDO
       ENDIF
       !Pivot is at correct line                                                
       IF(JK.NE.K) THEN                                                        
          DO I=1,N                                                              
             !Exchange columns JK and K of matrix AA                                         
             TT=AA(I,JK)                                                         
             AA(I,JK)=AA(I,K)                                                    
             AA(I,K)=TT                                                          
          ENDDO
       ENDIF
       !Pivot is at correct column and located in K,K                                              

       !Store column K in vector CS then set column K to zero                                             
       DO I=1,N                                                                
          CS(I)=AA(I,K)                                                         
          AA(I,K)=CMPLX(0.0,0.0)                                                          
       ENDDO
       !                                                                               
       CS(K)=CMPLX(0.0,0.0)                                                                
       AA(K,K)=CMPLX(1.0,0.0)                                                              
       !Modify line K :                                            
       IF(ABS(PV).LT.EPSMACH) THEN                                            
          WRITE(*,*) '  PIVOT TOO SMALL - STOP'                               
          STOP                                                                  
       ENDIF
       DO I=1,N                                                                
          AA(K,I)=AA(K,I)/PV                                                    
       ENDDO
       IF (M.NE.0) THEN                                                        
          DO I=1,M                                                             
             BB(K,I)=BB(K,I)/PV                                                  
          ENDDO
       ENDIF
       !Modify other lines of matrix AA:                                        
       DO J=1,N                                                                
          IF (J.EQ.K) CONTINUE                                                  
          DO I=1,N                                                              
             !Modify line J of matrix AA :                                            
             AA(J,I)=AA(J,I)-CS(J)*AA(K,I)                                       
          ENDDO
          IF (M.NE.0) THEN                                                      
             DO I=1,M                                                          
                BB(J,I)=BB(J,I)-CS(J)*BB(K,I)                                     
             ENDDO
          ENDIF
       ENDDO
       !Line K is ready.                                                
    ENDDO
    !End of K loop                                                              

    !The matrix AA is inverted - Rearrange AA                         

    !Exchange lines                                                            
    DO I=N,1,-1                                                               
       IK=PC(I)                                                                
       IF (IK.EQ.I) CONTINUE                                                   
       !EXCHANGE LINES I AND PC(I) OF AA:                                         
       DO J=1,N                                                                
          TT=AA(I,J)                                                            
          AA(I,J)=AA(IK,J)                                                      
          AA(IK,J)=TT                                                           
       ENDDO
       IF (M.NE.0) THEN                                                        
          DO J=1,M                                                             
             TT=BB(I,J)                                                          
             BB(I,J)=BB(IK,J)                                                    
             BB(IK,J)=TT                                                         
          ENDDO
       ENDIF
       !NO MORE EXCHANGE NEEDED                                                      
       !GO TO NEXT LINE                                                  
    ENDDO

    !EXCHANGE COLUMNS                                                          

    DO J=N,1,-1                                                               
       JK=PL(J)                                                                
       IF (JK.EQ.J) CONTINUE                                                   
       !EXCHANGE COLUMNS J AND PL(J) OF AA :                                       
       DO I=1,N                                                                
          TT=AA(I,J)                                                            
          AA(I,J)=AA(I,JK)                                                      
          AA(I,JK)=TT                                                           
       ENDDO
       !NO MORE EXCHANGE NEEDED                                                      
       !GO TO NEXT COLUMN   
    ENDDO
    !REARRANGEMENT TERMINATED.                                                        
    RETURN                                                                    

10  FORMAT(///'  DETERMINANT EQUALS ZERO, NO SOLUTION!')                    

  END SUBROUTINE CMATINV





  !*******************************************
  !* MULTIPLICATION OF TWO COMPLEX MATRICES  *
  !* --------------------------------------- *
  !* INPUTS:    A1  COMPLEX MATRIX N*N       *
  !*            B   COMPLEX MATRIX N*M       *
  !*            N,M INTEGER                  *
  !* --------------------------------------- *
  !* OUTPUTS:   C   COMPLEX MATRIX N*M,      *
  !*                PRODUCT A*B              *
  !*                                         *
  !*******************************************
  SUBROUTINE CMATMUL(A,B,C,N,M)

    use ACC; 

    INTEGER, intent(in) :: N, M
    COMPLEX (KIND=PR) :: A(N,N),B(N,M),C(N,M),SUM
    ! local variables
    INTEGER :: I, J, K

    DO I=1,N                                                                  
       DO J=1,M                                                                
          SUM=CMPLX(0.0,0.0)                                                                
          DO K=1,N                                                              
             SUM=SUM+A(I,K)*B(K,J)                                               
          ENDDO
          C(I,J)=SUM                                                            
       ENDDO
    ENDDO
    RETURN                                                                    

  end SUBROUTINE CMATMUL


  SUBROUTINE ZMATINV3(ZA,ZB,ZDET)

    use ACC;

    COMPLEX (KIND=PR) :: ZA(3,3), ZB(3,3), ZDET

    ZDET = zdet3(ZA)

    ZB(1,1) = ZA(2,2)*ZA(3,3)-ZA(2,3)*ZA(3,2)
    ZB(1,2) = -(ZA(1,2)*ZA(3,3)-ZA(3,2)*ZA(1,3))
    ZB(1,3) = ZA(1,2)*ZA(2,3)-ZA(2,2)*ZA(1,3)
    ZB(2,1) = -(ZA(2,1)*ZA(3,3)-ZA(2,3)*ZA(3,1))
    ZB(2,2) = ZA(1,1)*ZA(3,3)-ZA(1,3)*ZA(3,1)
    ZB(2,3) = -(ZA(1,1)*ZA(2,3)-ZA(2,1)*ZA(1,3))
    ZB(3,1) = ZA(2,1)*ZA(3,2)-ZA(3,1)*ZA(2,2)
    ZB(3,2) = -(ZA(1,1)*ZA(3,2)-ZA(1,2)*ZA(3,1))
    ZB(3,3) = ZA(2,2)*ZA(1,1)-ZA(2,1)*ZA(1,2)

    ZB(:,:) = ZB(:,:)/ZDET

  end SUBROUTINE ZMATINV3


  !ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !ccc   determinant 3x3
  function zdet3(zc)

    use acc;

    ! input variable
    complex (kind=pr),intent(in) :: zc(3,3)
    ! output variable
    complex (kind=pr) :: zdet3
    ! local variable
    complex (kind=pr) :: zpart1,zpart2,zpart3,zpart4,zpart5,zpart6
    zpart1 = zc(1,1)*zc(2,2)*zc(3,3)
    zpart2 = zc(1,2)*zc(2,3)*zc(3,1)
    zpart3 = zc(1,3)*zc(2,1)*zc(3,2)
    zpart4 =-zc(3,1)*zc(2,2)*zc(1,3)
    zpart5 =-zc(3,2)*zc(2,3)*zc(1,1)
    zpart6 =-zc(3,3)*zc(2,1)*zc(1,2)
    zdet3 = zpart1+zpart2+zpart3+zpart4+zpart5+zpart6
  end function zdet3


end module matinv
