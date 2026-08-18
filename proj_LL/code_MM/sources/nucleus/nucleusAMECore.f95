! =============================================================
!
!                        MODULE  nucleusAMECore
!
! =============================================================
!
!  read AME mass table
!  fit CLDM parameters to mass table
!  obtain optimized parameters
!
! -------------------------------------------------------------
! Code by Jerome Margueron
! Date: 15-09-2009
! Latest revision - 10-05-2011
! -------------------------------------------------------------

MODULE nucleusAMECore
  !
  use acc; use cst;
  use commType;
  use nucleusType
  !
  implicit none
  !
  public &
       & nucleusAME_setup_data, &
       & nucleusAME_setup_nucleus
  !
  private 
  !
contains
  !
  subroutine nucleusAME_setup_data(AMEdata)
    !
    implicit none
    !
    ! -----------------------------------------------------------
    ! input variable
    ! -----------------------------------------------------------
    !
    TYPE (nucleus_data), intent(out)   :: AMEdata
    !
    ! -----------------------------------------------------------
    ! local variable
    ! -----------------------------------------------------------
    !
    integer :: reason
    integer :: i
    !
    ! ---------------------
    ! START ROUTINE
    ! ---------------------
    !
    if (lverb) write(*,*)" - enter nucleusAME_setup_data"
    !
    ! open and read date file
    !
    open(20,file="inputs/nucleusAME2016.in")
    read(20,*)
    i = 1
    !
    do
       read(20,*,IOSTAT=reason)AMEdata%A(i),AMEdata%Z(i),AMEdata%BE(i),AMEdata%dBE(i)
       if (reason.lt.0) exit
       i = i + 1
    enddo
    !
    AMEdata%nMax = i - 1
    if (lverb) write(*,*)'nMax',AMEdata%nMax
    close(20)
    !
    ! ---------------------
    ! END ROUTINE
    ! ---------------------
    !
  endsubroutine nucleusAME_setup_data
  !
  !
  subroutine nucleusAME_setup_nucleus(iA, iZ, AMEdata, nucleusOut)
    !
    implicit none
    !
    ! -----------------------------------------------------------
    ! input variable
    ! -----------------------------------------------------------
    !
    integer,            intent(in)    :: iA, iZ
    TYPE (nucleus_data), intent(in)    :: AMEdata
    !
    ! -----------------------------------------------------------
    ! output variable
    ! -----------------------------------------------------------
    !
    TYPE (nucleus_output), intent(out) :: nucleusOut
    !
    ! -----------------------------------------------------------
    ! output variable
    ! -----------------------------------------------------------
    !
    integer     :: inuc
    !
    ! ---------------------
    ! START ROUTINE
    ! ---------------------
    !
    do inuc = 1, AMEdata%nMax
       if (AMEdata%A(inuc).eq.iA.and.AMEdata%Z(inuc).eq.iZ) then
          nucleusOut%E_cl       = AMEdata%BE(inuc)
          nucleusOut%E_cl_err   = AMEdata%dBE(inuc)
          nucleusOut%e2a_cl     = nucleusOut%E_cl / iA
          nucleusOut%e2a_cl_err = nucleusOut%E_cl_err / iA
       endif
    enddo
    !
    ! ---------------------
    ! END ROUTINE
    ! ---------------------
    !
    !
  end subroutine nucleusAME_setup_nucleus
  !
  !
end MODULE nucleusAMECore

