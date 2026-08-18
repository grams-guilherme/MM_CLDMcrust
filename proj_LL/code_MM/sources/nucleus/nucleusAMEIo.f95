!
! =============================================================
!
!                        MODULE nucleusAMEIo
!
! =============================================================
!
!
!
! --------------------------NOTES------------------------------
!
!  Calculate the meta equation of state
!
!
! --------------------Public subroutines-----------------------
!
!
! -------------------------------------------------------------
! Code by Guilherme Grams and Jerome Margueron
! IP2I Lyon, France
! Date: 29-04-2021
! Latest revision - 29-04-2021
! -------------------------------------------------------------
!
module nucleusAMEIo
  !
  use acc; use cst;
  use nucleusAMECore
  use nucleusType
  use commType
  !
  implicit none
  !
  public &
       nucleusAME_write_nuc_py, &
       nucleusAME_write_nuc, &
       nucleusAME_setup_fname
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
  subroutine nucleusAME_write_nuc_py(nNuc, aNuc, aOut)
    !
    implicit none
    !
    ! -----------------------------------------------------------
    ! input variables
    ! -----------------------------------------------------------
    !
    integer,                            intent(in)  :: nNuc
    real (kind=pr), dimension(nNuc,2),  intent(in)  :: aNuc
    !
    ! -----------------------------------------------------------
    ! output variables
    ! -----------------------------------------------------------
    !
    real (kind=pr), dimension(nNuc,6), intent(out) :: aOut
    !
    ! -----------------------------------------------------------
    ! local variables
    ! -----------------------------------------------------------
    !
    TYPE (nucleus_data)           :: AMEdata
    TYPE (nucleus_output)         :: nucleusOut
    integer                       :: iA, iZ
    integer                       :: inuc
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter nucleusAME_write_nuc_py"
    !
    call nucleusAME_setup_data(AMEdata)
    !
    do inuc = 1, nNuc
       !
       ! set the densities from the input array aDen
       !
       iA   = nint(aNuc(iNuc,1))
       iZ   = nint(aNuc(iNuc,2))
       !
       call nucleusAME_setup_nucleus(iA, iZ, AMEdata, nucleusOut)
       !
       aOut(inuc,1)  = real(iA)
       aOut(inuc,2)  = real(iZ)
       aOut(inuc,3)  = nucleusOut%E_cl
       aOut(inuc,4)  = nucleusOut%E_cl_err
       aOut(inuc,5)  = nucleusOut%e2a_cl
       aOut(inuc,6)  = nucleusOut%e2a_cl_err
       !
    enddo
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine nucleusAME_write_nuc_py
  !
  ! ------------------------------------------------------------------
  ! This routine calculate the nucleus binding energy for a given A,Z
  ! ------------------------------------------------------------------
  !
  subroutine nucleusAME_write_nuc(i_path, i_name)
    !
    implicit none
    !
    character(len=50), intent(in), optional     :: i_path
    character(len=20), intent(in), optional     :: i_name
    !
    ! -----------------------------------------------------------
    ! local variables
    ! -----------------------------------------------------------
    !
    integer, parameter               :: nNuc = 7
    integer, dimension(nNuc)         :: aA
    integer, dimension(nNuc)         :: aZ
    !
    type (common_outfname)        :: fname
    !
    integer                       :: inuc
    integer                       :: iA, iZ
    TYPE (nucleus_data)            :: AMEdata
    TYPE (nucleus_output)          :: nucleusOut
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter nucleusAME_write_nuc"
    !
    ! Read inputs
    !
    call nucleusAME_setup_data(AMEdata)
    !
    ! set up coefficients
    !
    ! you can use the default storage folder and name
    !
    if (present(i_path)) then
       call nucleusAME_setup_fname(fname, i_path, i_name)
    else
       call nucleusAME_setup_fname(fname)
    endif
    !
    ! binding energy to a given nucleus
    !
    open(70,file=adjustl(trim(fname%full)//"-nuc.dat"),status="unknown")
    write(70,'(a1,a40,f10.3)')"#","Binding energy"
    write(70,'(a6,20a14)')"# i","ncl","Acl","Zcl","E","E/A"
    !
    ! set-up the nucleus to calculate
    !
    aA   = (/ 50, 48, 56, 78, 100, 132, 208/)
    aZ   = (/17, 20, 28, 28, 50,  50, 82 /)
    !
    if (lverb) write(*,'(a4,20a12)')"inuc","ncl","A","Z","Ecl","Ecl/A"
    !
    do inuc = 1, nNuc
       !
       iA   = aA(inuc)
       iZ   = aZ(inuc)
       !
       call nucleusAME_setup_nucleus(iA, iZ, AMEdata, nucleusOut)
       !
       if (lverb) write(*,'(3i4,13f12.4)')inuc, iA, iZ, &
            & nucleusOut%E_cl, nucleusOut%e2a_cl
       !
       write(70,'(3i6,20f12.4)')inuc, iA, iZ, &
            & nucleusOut%E_cl, nucleusOut%e2a_cl
       !
    enddo
    !
    close(70)
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine nucleusAME_write_nuc
  !
  ! ======================================================
  ! ======================================================
  ! Read inputs in file or as arguments
  ! ======================================================
  ! ======================================================
  !
  !
  !
  subroutine nucleusAME_setup_fname(o_fname, i_path, i_name)
    !
    use version;
    !
    implicit none
    !
    ! -----------------------------------------------------------
    ! input variables
    ! -----------------------------------------------------------
    !
    character(len=50),           intent(in), optional :: i_path
    character(len=20),           intent(in), optional :: i_name
    !
    ! -----------------------------------------------------------
    ! output variables
    ! -----------------------------------------------------------
    !
    type (common_outfname),  intent(out) :: o_fname
    !
    ! ======================================================
    ! Start routine
    ! ======================================================
    !
    if (lverb) write(*,*)" - enter nucleusAME_setup_fname"
    !
    ! Set-up the output file path:
    !
    if (present(i_path)) then
       write(o_fname%path,*)trim(adjustl(i_path))
    else
       write(o_fname%path,*)"res-"//vers//"/nucleusAME/"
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
       write(o_fname%name,*)"AME"
    endif
    !
    if (lverb) write(*,*)"   fname_name:",adjustl(trim(o_fname%name)),"."
    !
    write(o_fname%full,*)trim(adjustl(o_fname%path))//trim(adjustl(o_fname%name))
    !
    if (lverb) write(*,*)"   fname_full:",trim(o_fname%full),"."
    !
    ! ======================================================
    ! End routine
    ! ======================================================
    !
  end subroutine nucleusAME_setup_fname
  !
  ! *************************************************************
  ! *************************************************************
  !                     PRIVATE SUBROUTINES
  ! *************************************************************
  ! *************************************************************
  !
  !
end module nucleusAMEIo
