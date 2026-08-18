!
! =============================================================
!
!                        MODULE matterBarT0AllType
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
! Code by Jerome Margueron
! IP2I Lyon, France
! Date: 05-02-2021
! Latest revision - 05-02-2021
! -------------------------------------------------------------
!
module matterBarT0AllType
  !
  use ACC; use CST;
  use commType;
  !
  implicit none
  !
  ! ***************************************
  ! ***************************************
  ! Definition of parameters and global variables
  ! ***************************************
  ! ***************************************
  !
  ! ---------------------------------------
  ! Parameters
  ! ---------------------------------------
  !
  ! Number of parameters to read: 13 empirical parameters
  ! plus 5 variables for non-quadraticities
  ! and b is changed in to bsat and bsym
!  integer, parameter :: matterBarT0All_length_max = 20
  !
  integer, parameter :: matterBarT0All_Param_FFG  = 2
  integer, parameter :: matterBarT0All_Param_MM   = 19
  integer, parameter :: matterBarT0All_Param_Qyc  = 2
  integer, parameter :: matterBarT0All_Param_Pair = 8
  !
  integer, parameter :: matterBarT0All_Param = matterBarT0All_Param_Qyc + matterBarT0All_Param_MM
  !
  integer, parameter :: matterBarT0All_ArgMax_FFG = 1
  integer, parameter :: matterBarT0All_ArgMax_MM = 1 + matterBarT0All_Param_MM
  integer, parameter :: matterBarT0All_ArgMax_Qyc = 1 + matterBarT0All_Param_MM + matterBarT0All_Param_Qyc
  integer, parameter :: matterBarT0All_ArgMax_Pair = 2 + matterBarT0All_Param_Pair
  !
  integer, parameter :: matterBarT0All_ArgMax = matterBarT0All_ArgMax_Qyc + matterBarT0All_ArgMax_Pair
  !
  integer, parameter :: matterBarT0All_nmax = 4 ! order in the loop expansion
  !
  ! maximal number of density iteration
  !
  integer, parameter :: matterBarT0All_nden = 1000
  !
  ! ---------------------------------------
  ! Control the outputs printed on the screen
  ! ---------------------------------------
  !
  ! verbose mode (=1), noverbose mode (=0)
!  logical, parameter :: matterBarT0All_lverb = .true.
!  logical, parameter :: matterBarT0All_lverb = .false.
  ! for python wrapper: here no wrapper
!  logical, parameter :: matterBarT0All_py = .true.
!  logical, parameter :: matterBarT0All_py = .false.
  !
  ! ***************************************
  ! ***************************************
  ! Definition of object type variables
  ! ***************************************
  ! ***************************************
  !
  ! ---------------------------------------
  ! Parameters
  ! ---------------------------------------
  !
  TYPE matterBarT0All_coef
     !
     ! common
     character (len=common_length_3)            :: mfModel
     character (len=common_length_3)            :: pair_model
     integer, dimension(0:5)                      :: facto ! factorial
     ! FFG
     character (len=common_length_2)              :: ffgtype
     !real (kind=pr), dimension(matterBarT0All_Param_FFG)  :: ffg_par
     real (kind=pr)                               :: ffg_mc2, ffg_deg
     ! Meta-model
     character (len=common_length_4)            :: mm_type
     !real (kind=pr), dimension(matterBarT0All_Param_MM)   :: mm_par
     ! cut-off in the density expansion:
     integer                                              :: mm_nmax
     real (kind=pr), dimension(0:2,0:matterBarT0All_nmax) :: mm_nep
     real (kind=pr), dimension(0:2,0:matterBarT0All_nmax) :: mm_VCOEF
     real (kind=pr)                                       :: mm_nsat
     real (kind=pr)                                       :: mm_ms, mm_dm
     real (kind=pr)                                       :: mm_mb, mm_db
     real (kind=pr)                                       :: mm_kappas, mm_kappav
     real (kind=pr)                                       :: mm_kappasym, mm_kappaNM
     real (kind=pr)                                       :: mm_bsat, mm_bsym     
     real (kind=pr)                                       :: mm_TFGsat, mm_TFGSsat
     ! quarkyonic model
     character (len=common_length_7)            :: qyc_type
     character (len=common_length_7)            :: chempot_version
     !real (kind=pr), dimension(matterBarT0All_Param_Qyc)  :: qyc_par
     real (kind=pr)                                       :: qyc_LQYC, qyc_kQYC
     ! pairing model
     character (len=common_length_5)            :: pair_type
     character (len=common_length_3)            :: pair_bcs
     !real (kind=pr), dimension(matterBarT0All_Param_Pair) :: pair_par
     real (kind=pr)                                       :: pair_fk1, pair_fk2
     real (kind=pr)                                       :: pair_fp1, pair_fp2
     real (kind=pr)                                       :: pair_kapsat, pair_kapsat2
     real (kind=pr)                                       :: pair_kapsym, pair_kapsym2
     real (kind=pr)                                       :: pair_pol
     !
  END type matterBarT0All_coef
  !
  TYPE matterBarT0All_nep
!     real (kind=pr), dimension(0:2,0:4)  :: nep_mm
!     real (kind=pr), dimension(0:2,0:4)  :: nep_ffg
!     real (kind=pr), dimension(0:2,0:4)  :: nep_qyc
!     real (kind=pr), dimension(0:2,0:4)  :: nep_pair
     real (kind=pr), dimension(0:2,0:4)  :: nep
     real (kind=pr)                      :: nsat, ms, dm
     real (kind=pr)                      :: bsat, bsym
  END type matterBarT0All_nep
  !
  ! ---------------------------------------
  ! Output file name
  ! ---------------------------------------
  !
  TYPE matterBarT0All_outfname
     !
     character (len=50)   :: path
     character (len=20)   :: name
     character (len=70)   :: full
     !
  END type matterBarT0All_outfname
  !
  !
  ! ---------------------------------------
  ! set densities
  ! ---------------------------------------
  !
  TYPE matterBarT0All_den
     !
     ! nucleon densities
     !
     real (kind=pr)                  :: xx, d_nuc, x_n, x_p
     real (kind=pr)                  :: n_nuc, n_n, n_p, n_sat
     real (kind=pr)                  :: kf_nuc, kf_n, kf_p
     ! kinetic density
     real (kind=pr)                  :: tau_n, tau_p, tau_nuc, tau_SM
     ! Fermi energy
     real (kind=pr)                  :: EF_n, EF_p
     ! Density of state
     real (kind=pr)                  :: gF_n, gF_p
     !
     ! Quark density
     !
     real (kind=pr)                  :: kf_nuc_min, kf_n_min, kf_p_min
     real (kind=pr)                  :: x_u, x_d, x_s
     real (kind=pr)                  :: delta, kf_q, kf_u, kf_d, kf_s
     real (kind=pr)                  :: n_u, n_d, n_s, n_q, d_q, n_charge
     !
     ! baryon densities
     !
     real (kind=pr)                  :: n_b, d_b
  END type matterBarT0All_den
  !
  ! ---------------------------------------
  ! baryons at T=0
  ! ---------------------------------------
  !
  TYPE matterBarT0All_thermo
     !
     ! low-density approximation
     real (kind=pr)                  :: gap_lowd_n, gap_lowd_p
     ! gap
     real (kind=pr)                  :: gap_n, gap_p
     ! effective mass (to be done)
     real (kind=pr)                  :: ms_n, ms_p
     ! chemical potential
     real (kind=pr)                  :: mu_n, mu_p, mu_np
     real (kind=pr)                  :: mu_u, mu_d, mu_s
     ! mean field (to be done)
     real (kind=pr)                  :: umf_n, umf_p, umf_nuc
     ! other (to be done)
     real (kind=pr)                  :: nu_n, nu_p, nu_np
     real (kind=pr)                  :: nu_u, nu_d, nu_s
     real (kind=pr)                  :: EF_n, EF_p, EF_nuc
     ! energy
     real (kind=pr)                  :: rho_b, rho_nuc, rho_q
     real (kind=pr)                  :: e2v_b, e2v_nuc, e2v_q
     real (kind=pr)                  :: e2a_b, e2a_nuc, e2a_q
     ! symmetry energy (to be done)
     real (kind=pr)                  :: esym_b, esym2_b
     real (kind=pr)                  :: esym_nuc, esym2_nuc
     real (kind=pr)                  :: esym_q, esym2_q
     ! pressure
     real (kind=pr)                  :: pre_b, pre_nuc, pre_q
     ! incompressibility
     real (kind=pr)                  :: k_b, k_nuc, k_q
     ! enthalpy
     real (kind=pr)                  :: h_b, h_nuc, h_q
     ! sound velocity
     real (kind=pr)                  :: cs2_b, cs2_nuc, cs2_q
     !
     ! kinetic energy
     real (kind=pr)                  :: t2aFG_nuc, t2vFG_nuc ! Fermi Gas kinetic energy
     real (kind=pr)                  :: t2a_nuc, t2v_nuc ! Kinetic energy with effective mass effect
     ! potential energy
     real (kind=pr)                  :: epot2a_nuc, epot2v_nuc ! potential energy for n=4
     real (kind=pr)                  :: rho_kin_b, rho_kin_nuc, rho_kin_q, rho_kin_noq
     real (kind=pr)                  :: rho_pot_b, rho_pot_nuc, rho_pot_noq
     real (kind=pr)                  :: rho_noq
     real (kind=pr)                  :: e2v_n, e2v_p
     real (kind=pr)                  :: e2v_noq, e2a_noq
     !
     real (kind=pr)                  :: e2v_FG_b, e2a_FG_b ! to be done
     real (kind=pr)                  :: e2v_kin_b, e2a_kin_b ! to be done
     real (kind=pr)                  :: e2v_pot_b, e2a_pot_b ! to be done
     real (kind=pr)                  :: esym_FG_b, esym2_FG_b
     real (kind=pr)                  :: esym_kin_b, esym2_kin_b
     real (kind=pr)                  :: esym_pot_b, esym2_pot_b
     ! symmetry energy 
     real (kind=pr)                  :: tsymFG_nuc ! Fermi Gas Symmetry energy
     real (kind=pr)                  :: tsym_nuc ! Kinetic symmetry energy with effective mass effect
     real (kind=pr)                  :: esympot_nuc ! total potential symmetry energy for n=4
     ! symmetry energy S_2
     real (kind=pr)                  :: tsym2FG_nuc ! Fermi Gas Symmetry energy
     real (kind=pr)                  :: tsym2_nuc ! Kinetic symmetry energy with effective mass effect
     real (kind=pr)                  :: esym2pot_nuc ! total potential symmetry energy for n=4
     ! mean field (to be done)
     real (kind=pr)                  :: umf_kin_n, umf_kin_p
     real (kind=pr)                  :: umf_pot_n, umf_pot_p
     ! chemical potential
     real (kind=pr)                  :: mu_kin_n, mu_kin_p, mu_kin_np, mu_kin_b
     real (kind=pr)                  :: mut_n, mut_p, mut_np
     real (kind=pr)                  :: mu_pot_n, mu_pot_p, mu_pot_np, mu_pot_is, mu_pot_b
     real (kind=pr)                  :: mu_qp_n, mu_qp_p
     real (kind=pr)                  :: mu_qp_u, mu_qp_d
     real (kind=pr)                  :: mu_b
     real (kind=pr)                  :: nu_nuc, nu_b
     ! defined only in NM
     real (kind=pr)                  :: mu_noq_b
     ! pressure
     real (kind=pr)                  :: pre_FFG_nuc ! Fermi Gas pressure
     real (kind=pr)                  :: pre_FG_b ! to be done
     real (kind=pr)                  :: pre_kin_nuc, pre_pot_nuc, pre_qp_nuc 
     real (kind=pr)                  :: pre_kin_b, pre_pot_b
     ! incompressibility
     real (kind=pr)                  :: k_kin_b, k_pot_b
     real (kind=pr)                  :: K_FFG_nuc ! Fermi Gas incompressibility
     real (kind=pr)                  :: K_kin_nuc ! kinetic incompressibility with effective mass effect
     real (kind=pr)                  :: K_pot_nuc ! kinetic incompressibility with effective mass effect
     real (kind=pr)                  :: k_FG_b ! to be done
  END type matterBarT0All_thermo
  !
  TYPE matterBarT0All_thermo2
     !
     ! kinetic energy
     !       real (kind=pr)                  :: tau_b, tau_n, tau_p ! kinetic density
     ! density correction for the potential energy
     real (kind=pr), dimension(0:4)  :: udc, udcsat, udcNM ! u for the choosen delta, u for delta=0, u for delta=1
     real (kind=pr), dimension(0:4)  :: d1_udc, d2_udc
     ! potential energy
     real (kind=pr), dimension(0:4)  :: a_v2a_order_n, a_v2a ! potential energy: order n, cumulative sum
     real (kind=pr), dimension(0:4)  :: a_e2a_nuc, a_e2v_nuc ! total energy (kinetic+potential)
     ! symmetry energy 
     real (kind=pr), dimension(0:4)  :: a_vsym_order_n, a_vsym ! potential symmetry energy: order n, cumulative sum
     real (kind=pr), dimension(0:4)  :: a_esym_nuc ! total symmetry energy (kinetic+potential)
     ! symmetry energy S_2
     real (kind=pr), dimension(0:4)  :: a_vsym2_order_n, a_vsym2 ! potential symmetry energy: order n, cumulative sum
     real (kind=pr), dimension(0:4)  :: a_esym2_nuc ! total symmetry energy (kinetic+potential)
     !
  END type matterBarT0All_thermo2
  !
end module matterBarT0AllType
