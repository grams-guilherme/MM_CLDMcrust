!
! =============================================================
!
!                        MODULE TESTIO
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!  Simple routines to test the wrapper.
!
!
! --------------------Public subroutines-----------------------
!
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 15-03-2021
! Latest revision - 15-03-2021
! -------------------------------------------------------------

module testIo

  use acc; use cst;
  use testType;

  implicit none

  private

  public &
       test_helloWorld_py, &
       test_helloWorldLoop_py, &
       test_helloWorldLoop_py2, &
       test_helloWorldLoop_py3, &
       test_helloWorld_str_py, &
       test_helloWorld_str_py2, &
       test_helloWorld_str_py3, &
       test_helloWorld_str_py4

contains

  subroutine test_helloWorld_py()

    implicit none

    if (test_lverb) write(*,*)
    if (test_lverb) write(*,*)"Call test_helloWorld_py()"
    if (test_lverb) write(*,*)
    write(*,*)'Hello World'

  end subroutine test_helloWorld_py

  subroutine test_helloWorldLoop_py(nDen,aDen)
    !
    implicit none
    !
    ! input variables
    !
    integer,                           intent(in) :: nDen
    real (kind=pr), dimension(nDen,2), intent(in) :: aDen
    !
    ! local variables
    !
    integer  :: iden
    !
    if (test_lverb) write(*,*)
    if (test_lverb) write(*,*)"Call test_helloWorldLoop_py()"
    if (test_lverb) write(*,*)
    !
    do iden = 1, nDen
       !   
       write(*,*)'Hello World:',aDen(iden,:)
       !
    enddo
    !
  end subroutine test_helloWorldLoop_py

  subroutine test_helloWorldLoop_py2(nDen,aDen,aOut)
    !
    implicit none
    !
    ! input variables
    !
    integer,                           intent(in) :: nDen
    real (kind=pr), dimension(nDen,2), intent(in) :: aDen
    !
    ! output variables
    !
    real (kind=pr), dimension(nDen,2), intent(out) :: aOut
    !
    ! local variables
    !
    integer  :: iden
    !
    if (test_lverb) write(*,*)
    if (test_lverb) write(*,*)"Call test_helloWorldLoop_py2()"
    if (test_lverb) write(*,*)
    !
    do iden = 1, nDen
       !
       write(*,*)'Hello World2:',aDen(iden,:)
       aOut(iden,1)=2*aDen(iden,1)
       aOut(iden,2)=3*aDen(iden,2)
       !
    enddo
    !
  end subroutine test_helloWorldLoop_py2

  subroutine test_helloWorldLoop_py3(nDen,aDen,aOut)
    !
    implicit none
    !
    ! input variables
    !
    integer,                    intent(in) :: nDen
    integer, dimension(nDen,2), intent(in) :: aDen
    !
    ! output variables
    !
    integer, dimension(nDen,2), intent(out) :: aOut
    !
    ! local variables
    !
    integer  :: iden
    !
    if (test_lverb) write(*,*)
    if (test_lverb) write(*,*)"Call test_helloWorldLoop_py3()"
    if (test_lverb) write(*,*)
    !
    do iden = 1, nDen
       !   
       write(*,*)'Hello World3:',aDen(iden,:)
       aOut(iden,1)=2*aDen(iden,1)
       aOut(iden,2)=3*aDen(iden,2)
       !
    enddo
    !
  end subroutine test_helloWorldLoop_py3

  subroutine test_helloWorld_str_py(str)

    implicit none
    !
    ! input variables
    !
    character (len=4),                           intent(in) :: str
    !
    if (test_lverb) write(*,*)
    if (test_lverb) write(*,*)"Call test_helloWorld_str_py()"
    if (test_lverb) write(*,*)
    write(*,*)'str:',str,'.'

  end subroutine test_helloWorld_str_py

  subroutine test_helloWorld_str_py2(str1,str2)

    implicit none
    !
    ! input variables
    !
    character (len=1),                           intent(in) :: str1, str2
    !
    if (test_lverb) write(*,*)
    if (test_lverb) write(*,*)"Call test_helloWorld_str_py2()"
    if (test_lverb) write(*,*)
    write(*,*)'str1:',str1,'.'
    write(*,*)'str2:',str2,'.'

  end subroutine test_helloWorld_str_py2

  subroutine test_helloWorld_str_py3(str1, str2, ii)

    implicit none
    !
    ! input variables
    !
    character (len=1),                           intent(in) :: str1, str2
    integer,                                     intent(in) :: ii
    !
    if (test_lverb) write(*,*)
    if (test_lverb) write(*,*)"Call test_helloWorld_str_py3()"
    if (test_lverb) write(*,*)
    write(*,*)'str1:',str1,'.'
    write(*,*)'str2:',str2,'.'
    write(*,*)'ii  :',ii

  end subroutine test_helloWorld_str_py3

  subroutine test_helloWorld_str_py4(str1, str2, nDen, aDen, aOut)
    !
    implicit none
    !
    ! input variables
    !
    character (len=1),          intent(in) :: str1, str2
    integer,                    intent(in) :: nDen
    integer, dimension(nDen,2), intent(in) :: aDen
    !
    ! output variables
    !
    integer, dimension(nDen,2), intent(out) :: aOut
    !
    ! local variables
    !
    integer  :: iden
    !
    if (test_lverb) write(*,*)
    if (test_lverb) write(*,*)"Call test_helloWorldLoop_str_py4()"
    if (test_lverb) write(*,*)
    !
    write(*,*)'str1:',str1,'.'
    write(*,*)'str2:',str2,'.'
    do iden = 1, nDen
       !   
       write(*,*)'Hello World_str4:',aDen(iden,:)
       aOut(iden,1)=2*aDen(iden,1)
       aOut(iden,2)=3*aDen(iden,2)
       !
    enddo
    !
  end subroutine test_helloWorld_str_py4

end module testIo
