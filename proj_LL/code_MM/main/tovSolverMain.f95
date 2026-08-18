! =======================================================================
!
!                       MAIN PROGRAM
!
! =======================================================================

! --------------------------NOTES----------------------------------------
!
!
! ----------------------Public types-------------------------------------
!
!
! -----------------------------------------------------------------------
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 15-11-2021
! Latest revision - 15-11-2021
! =======================================================================

Program tovSolverMain
  !
  use acc; use cst;
  use commType;
  use tovSolverType;
  use tovSolverIo, only : &
       tovSolver_write_tov_loopden_py, &
       & tovSolver_write_tov_loopden, &
       & tovSolver_read_eos_py, &
       & tovSolver_read_eos
  !
  implicit none
  !
  ! +++++++++++++++++++
  ! local variable
  ! +++++++++++++++++++
  !
  ! for python only:
  ! +++++++++++++++++++
  !
  character (len=common_length_max) :: eosfname
  character (len=common_length_3)   :: eosform
  real (kind=pr), dimension(6)      :: aout
  character (len=common_length_6)   :: eqdif, method
  character (len=common_length_1)   :: domi, dotd
  real (kind=pr)                    :: dradmin, dradmax, brad
  real (kind=pr)                    :: nbexit, pressMin
  real (kind=pr)                    :: aom0
  !
  TYPE (TY_TOV_inputs)  :: tovSolver_inp 
  TYPE (TY_TOV_eos)     :: tovSolver_eos
  !
  real (kind=pr) :: nbmax, rhomin, rhomax, rhocc, rhodrip
  real (kind=pr), dimension(common_nden,5)  :: aeos_tmp
  real (kind=pr), allocatable               :: aeos(:,:)
  integer                                   :: neos
  !
  integer                                   :: iDen, nnbc
  real (kind=pr)                            :: denmin, denstep, nbc
  real (kind=pr), dimension(:), allocatable :: anbc
  !
  ! for fortran only:
  ! +++++++++++++++++++
  !
  character(len=50)                 :: path
  character(len=20)                 :: name
  !
  ! for all:
  ! +++++++++++++++++++
  !
  real (kind=pr), dimension(tovSolver_nden,tov_nvar) :: atov
  integer,        dimension(2)              :: afail
  integer                           :: inbc
  integer                           :: ntov
  integer                           :: ifail
  !
  !
  ! for CPU time
  ! +++++++++++++++++++
  !
  real (kind=pr)      :: t0, ttot, cpu0, cpu1, cputot
  !
  ! ======================================================
  ! BEGINING OF THE MAIN CODE
  ! ======================================================
  !
  ! Store init time
  !
  t0=second()
  !
  call cpu_time(cpu0)
  !
  if (lpy) then
     !
     ! ======================================================
     ! TEST PYTHON CODE
     ! ======================================================
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"Solves the TOV equation for a given EOS (for python)"
     if (lverb) write(*,*)
     !
     ! ************************************
     !             EOS array
     ! ************************************
     !
     eosfname = "EOS/tov/MMNR-EOS-SLy5-FS4-ETOT.dat"
     !eosfname = "EOS/tov/MMNR-EOS-BSK14-FS4-ETOT.dat"
     eosform  = "tov"   ! "lorene","omni","tov","own"
     !
     ! ************************************
     !    Read eos file using the python routine
     ! ************************************
     !
     call tovSolver_read_eos_py(eosfname, eosform, aeos_tmp, aout)
     nbmax   = aout(1)
     rhomin  = aout(2)
     rhomax  = aout(3)
     rhodrip = aout(4)
     rhocc   = aout(5)
     neos    = nint(aout(6))
     !
     allocate( aeos(neos,5) )
     aeos(:,:) = aeos_tmp(1:neos,:)
     !
     ! ************************************
     !        Central density array     
     ! ************************************
     !
     denmin   = 0.1      ! min density for the empirical eos in fm-3
     !denmin   = 0.3
     denstep  = 0.1 !CST_nsat/5.0 ! density step in fm-3
     nnbc     = 20 !50
     !nnbc     = 1
     if (nnbc.gt.tovSolver_nden) then
        write(*,*)"Reduce nnc",nnbc,tovSolver_nden
        stop
     endif
     if (lverb) write(*,*)"nnbc:",nnbc
     !
     allocate(anbc(nnbc))
     !
     do inbc = 1, nnbc
        anbc(inbc) = denmin + (inbc - 1) * denstep
        if (lverb) write(*,*)inbc, anbc(inbc)
     enddo
     !
     ! ************************************
     !             todo
     ! ************************************
     !
     eqdif  = "radius" ! "radius"
     method = "MEuler" ! "Euler"
     domi  = "y"  !"y": compute moment of inertia, "n": no
     dotd  = "y"  !"y": compute tidal deformability, "n": no
     !
     ! ************************************
     !             radius
     ! ************************************
     !
     dradmax    = 1.d-1    ! minimal step of the radial integration in units of CST_rshsol
     dradmin    = 3.d-4    ! minimal step of the radial integration in units of CST_rshsol
     brad       = 30.d5    ! Box radius in cm (30d5 = 30 km)
     !
     ! ************************************
     !             EOS array
     ! ************************************
     !
     nbexit     = 2.0      ! Do TOV only if density > nbexit * nsat
     pressMin   = 1.d10    ! Pressure to define the radius, in dyn/cm2
     !
     ! ************************************
     !             rotation
     ! ************************************
     !     
     aom0       = 1.d-8    ! Starting angular momentum for the calculation of the moment of inertia
     !
     ! ************************************
     !             Call loopden_py
     ! ************************************
     !
     call tovSolver_write_tov_loopden_py(anbc, nnbc, eosform, eqdif, method, &
          & domi, dotd, dradmin, dradmax, brad, nbexit, pressMin, aom0, &
          & nbmax, rhomin, rhomax, rhocc, rhodrip, aeos, neos, atov, afail)
     !
     ! ************************************
     !             Write TOV results
     ! ************************************
     !
     if (lverb) write(*,*)'Write TOV results (python routine)'
     ntov = afail(1)
     ifail = afail(2)
     ! (=0: run up to nnbc)
     ! (=1: stop at the EOS upper boundary)
     ! (=2: reached Mtov)
     ! (=3: Violate stability condition)
     ! (=4: Violate causality)
     if (lverb) write(*,*)'ntov',ntov
     if (lverb) write(*,*)'ifail',ifail
     !
     write(*,'(a5,12a15)')"i","nbc(fm-3)","RT(km)","errRT(km)","M(Msol)","errM(Msol)",&
          & "M_bar(Msol)","BE(Msol)","I 10^45g.cm2","errI","Lambda","errLambda"
     do inbc = 1, ntov
        write(*,'(i5,30e15.5)')inbc,atov(inbc,1:11)
     enddo
     !
     !
     ! calculate Mmax, MDU, Mvs, Lambda1.4
     !if (lverb) write(*,'(a35,1e15.5,a10)')"# Neutron drip rho              = ",PT(4),"g/cm3"
     !
     deallocate(anbc)
     !
  else
     !
     ! ======================================================
     ! FORTRAN CODE
     ! ======================================================
     !
     if (lverb) write(*,*)
     if (lverb) write(*,*)"Solves the TOV equation for a given EOS (fortran)"
     if (lverb) write(*,*)
     !
     ! Set up the output file name: the folder storage and name
     ! are optional and you can define them here:
     ! path="../res/"
     ! name="test"
     !call tovSolver_write_tov_loopden(atov,path,name)
     !
     call tovSolver_write_tov_loopden(atov,afail)
     !
     ntov = afail(1)
     ifail = afail(2)
     if (lverb) write(*,*)'ntov',ntov
     if (lverb) write(*,*)'ifail',ifail
     !
     ! Show results on screen
     !
     if (lverb) write(*,*)"From tovSolverMain",ntov
     !
     if (lverb) then
        do inbc = 1, ntov
           write(*,'(i5,30e15.5)')inbc,atov(inbc,1:11)
        enddo
     endif
     !
  endif
  !
  ! ======================================================
  ! CPU TIME
  ! ======================================================
  !
  ttot=second()-t0
  if(ttot.lt.0.0d0) ttot=ttot+86.4d3
  call cpu_time(cpu1)
  cputot=cpu1-cpu0
  if (lverb) write(6,*)
  if (lverb) write(6,'(''End of Neutron Star main program '')') 
  if (lverb) write(6,'(''  Elapsed time = '',f10.2,'' seconds'')') ttot
  if (lverb) write(6,'(''      CPU time = '',f10.2,'' seconds'')') cputot
  if (lverb) write(6,*)
  !
  ! ======================================================
  ! END OF THE MAIN CODE
  ! ======================================================
  !
end Program tovSolverMain
!
!
! =======================================================================
! =======================================================================
!
!    END OF THE MAIN CODE
!
! =======================================================================
! =======================================================================

