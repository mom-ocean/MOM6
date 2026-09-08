! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Interface to vertical tidal mixing schemes including CVMix tidal mixing.
module MOM_tidal_mixing

use MOM_diag_mediator,      only : diag_ctrl, time_type, register_diag_field
use MOM_diag_mediator,      only : safe_alloc_ptr, post_data
use MOM_diagnose_Kdwork,    only : vbf_CS
use MOM_debugging,          only : hchksum
use MOM_error_handler,      only : MOM_error, is_root_pe, FATAL, WARNING, NOTE
use MOM_file_parser,        only : openParameterBlock, closeParameterBlock
use MOM_file_parser,        only : get_param, log_param, log_version, param_file_type
use MOM_grid,               only : ocean_grid_type
use MOM_io,                 only : slasher, MOM_read_data, field_size
use MOM_io,                 only : read_netCDF_data
use MOM_internal_tides,     only : int_tide_CS, get_lowmode_loss
use MOM_remapping,          only : remapping_CS, initialize_remapping, remapping_core_h
use MOM_string_functions,   only : uppercase, lowercase
use MOM_unit_scaling,       only : unit_scale_type
use MOM_variables,          only : thermo_var_ptrs, p3d
use MOM_verticalGrid,       only : verticalGrid_type
use CVMix_tidal,            only : CVMix_init_tidal, CVMix_compute_Simmons_invariant
use CVMix_tidal,            only : CVMix_coeffs_tidal, CVMix_tidal_params_type
use CVMix_tidal,            only : CVMix_compute_Schmittner_invariant, CVMix_compute_SchmittnerCoeff
use CVMix_tidal,            only : CVMix_coeffs_tidal_schmittner
use CVMix_kinds_and_types,  only : CVMix_global_params_type
use CVMix_put_get,          only : CVMix_put

implicit none ; private

#include <MOM_memory.h>

public tidal_mixing_init
public setup_tidal_diagnostics
public calculate_tidal_mixing
public post_tidal_diagnostics
public tidal_mixing_h_amp
public tidal_mixing_end

! A note on unit descriptions in comments: MOM6 uses units that can be rescaled for dimensional
! consistency testing. These are noted in comments with units like Z, H, L, and T, along with
! their mks counterparts with notation like "a velocity [Z T-1 ~> m s-1]".  If the units
! vary with the Boussinesq approximation, the Boussinesq variant is given first.

!> Containers for tidal mixing diagnostics
type, public :: tidal_mixing_diags ; private
  real, allocatable :: Kd_itidal(:,:,:)       !< internal tide diffusivity at interfaces
                                              !! [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, allocatable :: Fl_itidal(:,:,:)       !< vertical flux of tidal turbulent dissipation
                                              !! [H Z2 T-3 ~> m3 s-3 or W m-2]
  real, allocatable :: Kd_Niku(:,:,:)         !< lee-wave diffusivity at interfaces [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, allocatable :: Kd_Niku_work(:,:,:)    !< layer integrated work by lee-wave driven mixing [R Z3 T-3 ~> W m-2]
  real, allocatable :: Kd_Itidal_Work(:,:,:)  !< layer integrated work by int tide driven mixing [R Z3 T-3 ~> W m-2]
  real, allocatable :: Kd_Lowmode_Work(:,:,:) !< layer integrated work by low mode driven mixing [R Z3 T-3 ~> W m-2]
  real, allocatable :: N2_int(:,:,:)          !< Buoyancy frequency squared at interfaces [T-2 ~> s-2]
  real, allocatable :: vert_dep_3d(:,:,:)     !< The 3-d mixing energy deposition vertical fraction [nondim]?
  real, allocatable :: Schmittner_coeff_3d(:,:,:) !< The coefficient in the Schmittner et al mixing scheme [nondim]
  real, allocatable :: tidal_qe_md(:,:,:)     !< Input tidal energy dissipated locally,
                                              !! interpolated to model vertical coordinate [R Z3 T-3 ~> W m-2]
  real, allocatable :: Kd_lowmode(:,:,:)      !< internal tide diffusivity at interfaces
                                              !! due to propagating low modes [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, allocatable :: Fl_lowmode(:,:,:)      !< vertical flux of tidal turbulent
                                              !! dissipation due to propagating low modes [H Z2 T-3 ~> m3 s-3 or W m-2]
  real, allocatable :: TKE_itidal_used(:,:)   !< internal tide TKE input at ocean bottom [R Z3 T-3 ~> W m-2]
  real, allocatable :: N2_bot(:,:)            !< bottom squared buoyancy frequency [T-2 ~> s-2]
  real, allocatable :: N2_meanz(:,:)          !< vertically averaged buoyancy frequency [T-2 ~> s-2]
  real, allocatable :: Polzin_decay_scale_scaled(:,:) !< Vertical scale of decay for tidal dissipation [Z ~> m]
  real, allocatable :: Polzin_decay_scale(:,:)  !< Vertical decay scale for tidal dissipation with Polzin [Z ~> m]
  real, allocatable :: Simmons_coeff_2d(:,:)  !< The Simmons et al mixing coefficient [nondim]
end type

!> Control structure with parameters for the tidal mixing module.
type, public :: tidal_mixing_cs ; private
  logical :: debug = .true.   !< If true, do more extensive debugging checks.  This is hard-coded.

  ! Parameters
  logical :: int_tide_dissipation = .false. !< Internal tide conversion (from barotropic)
                              !! with the schemes of St Laurent et al (2002) & Simmons et al (2004)

  integer :: Int_tide_profile !< A coded integer indicating the vertical profile
                              !! for dissipation of the internal waves.  Schemes that are
                              !! currently encoded are St Laurent et al (2002) and Polzin (2009).
  logical :: Lee_wave_dissipation = .false. !< Enable lee-wave driven mixing, following
                              !! Nikurashin (2010), with a vertical energy
                              !! deposition profile specified by Lee_wave_profile to be
                              !! St Laurent et al (2002) or Simmons et al (2004) scheme

  integer :: Lee_wave_profile !< A coded integer indicating the vertical profile
                              !! for dissipation of the lee waves.  Schemes that are
                              !! currently encoded are St Laurent et al (2002) and
                              !! Polzin (2009).
  real :: Int_tide_decay_scale !< decay scale for internal wave TKE [Z ~> m]

  real :: Mu_itides           !< efficiency for conversion of dissipation
                              !! to potential energy [nondim]

  real :: Gamma_itides        !< fraction of local dissipation [nondim]

  real :: Gamma_lee           !< fraction of local dissipation for lee waves
                              !! (Nikurashin's energy input) [nondim]
  real :: Decay_scale_factor_lee !< Scaling factor for the decay scale of lee
                              !! wave energy dissipation [nondim]

  real :: min_zbot_itides     !< minimum depth for internal tide conversion [Z ~> m].
  logical :: Lowmode_itidal_dissipation = .false.  !< If true, consider mixing due to breaking low
                              !! modes that have been remotely generated using an internal tidal
                              !! dissipation scheme to specify the vertical profile of the energy
                              !! input to drive diapycnal mixing, along the lines of St. Laurent
                              !! et al. (2002) and Simmons et al. (2004).

  real :: Nu_Polzin           !< The non-dimensional constant used in Polzin form of
                              !! the vertical scale of decay of tidal dissipation [nondim]

  real :: Nbotref_Polzin      !< Reference value for the buoyancy frequency at the
                              !! ocean bottom used in Polzin formulation of the
                              !! vertical scale of decay of tidal dissipation [T-1 ~> s-1]
  real :: Polzin_decay_scale_factor !< Scaling factor for the decay length scale
                              !! of the tidal dissipation profile in Polzin [nondim]
  real :: Polzin_decay_scale_max_factor !< The decay length scale of tidal dissipation
                              !! profile in Polzin formulation should not exceed
                              !! Polzin_decay_scale_max_factor * depth of the ocean [nondim].
  real :: Polzin_min_decay_scale !< minimum decay scale of the tidal dissipation
                              !! profile in Polzin formulation [Z ~> m]

  real :: TKE_itide_max       !< maximum internal tide conversion [R Z3 T-3 ~> W m-2]
                              !! available to mix above the BBL

  real :: utide               !< constant tidal amplitude [Z T-1 ~> m s-1] if READ_TIDEAMP is false.
  real :: kappa_itides        !< topographic wavenumber and non-dimensional scaling [Z-1 ~> m-1].
  real :: kappa_h2_factor     !< factor for the product of wavenumber * rms sgs height [nondim]
  character(len=200) :: inputdir !< The directory in which to find input files

  logical :: use_CVMix_tidal = .false. !< true if CVMix is to be used for determining
                              !! diffusivity due to tidal mixing

  real :: min_thickness       !< Minimum thickness allowed [Z ~> m]

  ! CVMix-specific parameters
  integer                         :: CVMix_tidal_scheme = -1  !< 1 for Simmons, 2 for Schmittner
  type(CVMix_tidal_params_type)   :: CVMix_tidal_params !< A CVMix-specific type with parameters for tidal mixing
  type(CVMix_global_params_type)  :: CVMix_glb_params   !< CVMix-specific for Prandtl number only
  real                            :: tidal_max_coef     !< CVMix-specific maximum allowable tidal
                                                        !! diffusivity. [Z2 T-1 ~> m2 s-1]
  real                            :: tidal_diss_lim_tc  !< CVMix-specific dissipation limit depth for
                                                        !! tidal-energy-constituent data [Z ~> m].
  type(remapping_CS)              :: remap_CS           !< The control structure for remapping
  integer :: remap_answer_date  !< The vintage of the order of arithmetic and expressions to use
                                !! for remapping.  Values below 20190101 recover the remapping
                                !! answers from 2018, while higher values use more robust
                                !! forms of the same remapping expressions.
  integer :: tidal_answer_date  !< The vintage of the order of arithmetic and expressions in the tidal
                                !! mixing calculations.  Values below 20190101 recover the answers
                                !! from the end of 2018, while higher values use updated and more robust
                                !! forms of the same expressions.

  type(int_tide_CS), pointer    :: int_tide_CSp=> NULL() !< Control structure for a child module

  ! Data containers
  real, allocatable :: TKE_Niku(:,:)    !< Lee wave driven Turbulent Kinetic Energy input
                                        !! [R Z3 T-3 ~> W m-2]
  real, allocatable :: TKE_itidal(:,:)  !< The internal Turbulent Kinetic Energy input divided by
                                        !! the bottom stratification and in non-Boussinesq mode by
                                        !! the near-bottom density [R Z4 H-1 T-2 ~> J m-2 or J m kg-1]
  real, allocatable :: Nb(:,:)          !< The near bottom buoyancy frequency [T-1 ~> s-1].
  real, allocatable :: mask_itidal(:,:) !< A mask of where internal tide energy is input [nondim]
  real, allocatable :: h2(:,:)          !< Squared bottom depth variance [Z2 ~> m2].
  real, allocatable :: tideamp(:,:)     !< RMS tidal amplitude [Z T-1 ~> m s-1]
  real, allocatable :: h_src(:)         !< tidal constituent input layer thickness [m]
  real, allocatable :: tidal_qe_2d(:,:) !< Tidal energy input times the local dissipation
                                        !! fraction, q*E(x,y), with the CVMix implementation
                                        !! of Jayne et al tidal mixing [R Z3 T-3 ~> W m-2].
                                        !! TODO: make this E(x,y) only
  real, allocatable :: tidal_qe_3d_in(:,:,:) !< q*E(x,y,z) with the Schmittner parameterization [R Z3 T-3 ~> W m-2]


  ! Diagnostics
  type(diag_ctrl),          pointer :: diag => NULL() !< structure to regulate diagnostic output timing
  type(tidal_mixing_diags) :: dd        !< Tidal mixing diagnostic arrays

  !>@{ Diagnostic identifiers
  integer :: id_TKE_itidal                = -1
  integer :: id_TKE_leewave               = -1
  integer :: id_Kd_itidal                 = -1
  integer :: id_Kd_Niku                   = -1
  integer :: id_Kd_lowmode                = -1
  integer :: id_Kd_Itidal_Work            = -1
  integer :: id_Kd_Niku_Work              = -1
  integer :: id_Kd_Lowmode_Work           = -1
  integer :: id_Nb                        = -1
  integer :: id_N2_bot                    = -1
  integer :: id_N2_meanz                  = -1
  integer :: id_Fl_itidal                 = -1
  integer :: id_Fl_lowmode                = -1
  integer :: id_Polzin_decay_scale        = -1
  integer :: id_Polzin_decay_scale_scaled = -1
  integer :: id_N2_int                    = -1
  integer :: id_Simmons_coeff             = -1
  integer :: id_Schmittner_coeff          = -1
  integer :: id_tidal_qe_md               = -1
  integer :: id_vert_dep                  = -1
  !>@}

end type tidal_mixing_cs

!>@{ Coded parmameters for specifying mixing schemes
character*(20), parameter :: STLAURENT_PROFILE_STRING   = "STLAURENT_02"
character*(20), parameter :: POLZIN_PROFILE_STRING      = "POLZIN_09"
integer,        parameter :: STLAURENT_02 = 1
integer,        parameter :: POLZIN_09    = 2
character*(20), parameter :: SIMMONS_SCHEME_STRING      = "SIMMONS"
character*(20), parameter :: SCHMITTNER_SCHEME_STRING   = "SCHMITTNER"
integer,        parameter :: SIMMONS   = 1
integer,        parameter :: SCHMITTNER   = 2
!>@}

contains

!> Initializes internal tidal dissipation scheme for diapycnal mixing
logical function tidal_mixing_init(Time, G, GV, US, param_file, int_tide_CSp, diag, CS)
  type(time_type),          intent(in)    :: Time       !< The current time.
  type(ocean_grid_type),    intent(in)    :: G          !< Grid structure.
  type(verticalGrid_type),  intent(in)    :: GV         !< Vertical grid structure.
  type(unit_scale_type),    intent(in)    :: US         !< A dimensional unit scaling type
  type(param_file_type),    intent(in)    :: param_file !< Run-time parameter file handle
  type(int_tide_CS),        pointer       :: int_tide_CSp !< A pointer to the internal tides control structure
  type(diag_ctrl), target,  intent(inout) :: diag       !< Diagnostics control structure.
  type(tidal_mixing_cs),    intent(inout) :: CS         !< This module's control structure.

  ! Local variables
  logical :: use_CVMix_tidal
  logical :: int_tide_dissipation
  logical :: read_tideamp
  integer :: default_answer_date  ! The default setting for the various ANSWER_DATE flags.
  character(len=20)  :: tmpstr, int_tide_profile_str
  character(len=20)  :: CVMix_tidal_scheme_str, tidal_energy_type
  character(len=200) :: filename, h2_file, Niku_TKE_input_file  ! Input file names
  character(len=200) :: tideamp_file  ! Input file names or paths
  character(len=80)  :: tideamp_var, rough_var, TKE_input_var ! Input file variable names
  real :: hamp          ! The magnitude of the sub-gridscale bottom depth variance [Z ~> m]
  real :: utide         ! The RMS tidal amplitude [Z T-1 ~> m s-1]
  real :: max_frac_rough  ! A limit on the depth variance as a fraction of the total depth [nondim]
  real :: prandtl_tidal ! Prandtl number used by CVMix tidal mixing schemes to convert vertical
                        ! diffusivities into viscosities [nondim]
  real :: Niku_scale    ! local variable for scaling the Nikurashin TKE flux data [nondim]
  integer :: i, j, is, ie, js, je
  integer :: isd, ied, jsd, jed

  ! This include declares and sets the variable "version".
# include "version_variable.h"
  character(len=40)  :: mdl = "MOM_tidal_mixing"     !< This module's name.

  is  = G%isc ; ie  = G%iec ; js  = G%jsc ; je  = G%jec
  isd = G%isd ; ied = G%ied ; jsd = G%jsd ; jed = G%jed

  ! Read parameters
  ! NOTE: These are read twice because logfile output is streamed and we want
  !   to preserve the ordering of module header before parameters.
  call get_param(param_file, mdl, "USE_CVMix_TIDAL", use_CVMix_tidal, &
                 default=.false., do_not_log=.true.)
  call get_param(param_file, mdl, "INT_TIDE_DISSIPATION", int_tide_dissipation, &
                 default=use_CVMix_tidal, do_not_log=.true.)
  call log_version(param_file, mdl, version, &
                 "Vertical Tidal Mixing Parameterization", &
                 all_default=.not.(use_CVMix_tidal .or. int_tide_dissipation))

  call get_param(param_file, mdl, "USE_CVMix_TIDAL", use_CVMix_tidal, &
                 "If true, turns on tidal mixing via CVMix", &
                 default=.false.)
  call get_param(param_file, mdl, "INT_TIDE_DISSIPATION", int_tide_dissipation, &
                 "If true, use an internal tidal dissipation scheme to "//&
                 "drive diapycnal mixing, along the lines of St. Laurent "//&
                 "et al. (2002) and Simmons et al. (2004).", default=use_CVMix_tidal)

  ! return if tidal mixing is inactive
  tidal_mixing_init = int_tide_dissipation
  if (.not. tidal_mixing_init) return

  CS%debug = CS%debug.and.is_root_pe()
  CS%diag => diag
  if (associated(int_tide_CSp)) CS%int_tide_CSp  => int_tide_CSp
  CS%use_CVmix_tidal = use_CVmix_tidal
  CS%int_tide_dissipation = int_tide_dissipation

  call get_param(param_file, mdl, "INPUTDIR", CS%inputdir, default=".", do_not_log=.true.)
  CS%inputdir = slasher(CS%inputdir)

  call get_param(param_file, mdl, "DEFAULT_ANSWER_DATE", default_answer_date, &
                 "This sets the default value for the various _ANSWER_DATE parameters.", &
                 default=99991231)
  call get_param(param_file, mdl, "TIDAL_MIXING_ANSWER_DATE", CS%tidal_answer_date, &
                 "The vintage of the order of arithmetic and expressions in the tidal mixing "//&
                 "calculations.  Values below 20190101 recover the answers from the end of 2018, "//&
                 "while higher values use updated and more robust forms of the same expressions.", &
                 default=default_answer_date, do_not_log=.not.GV%Boussinesq)
  if (.not.GV%Boussinesq) CS%tidal_answer_date = max(CS%tidal_answer_date, 20230701)

  call get_param(param_file, mdl, "REMAPPING_ANSWER_DATE", CS%remap_answer_date, &
                 "The vintage of the expressions and order of arithmetic to use for remapping.  "//&
                 "Values below 20190101 result in the use of older, less accurate expressions "//&
                 "that were in use at the end of 2018.  Higher values result in the use of more "//&
                 "robust and accurate forms of mathematically equivalent expressions.", &
                 default=default_answer_date, do_not_log=.not.GV%Boussinesq)
  if (.not.GV%Boussinesq) CS%remap_answer_date = max(CS%remap_answer_date, 20230701)

  if (CS%int_tide_dissipation) then

    ! Read in CVMix tidal scheme if CVMix tidal mixing is on
    if (CS%use_CVMix_tidal) then
      call get_param(param_file, mdl, "CVMIX_TIDAL_SCHEME", CVMix_tidal_scheme_str, &
                 "CVMIX_TIDAL_SCHEME selects the CVMix tidal mixing "//&
                 "scheme with INT_TIDE_DISSIPATION. Valid values are:\n"//&
                 "\t SIMMONS - Use the Simmons et al (2004) tidal \n"//&
                 "\t                mixing scheme.\n"//&
                 "\t SCHMITTNER - Use the Schmittner et al (2014) tidal \n"//&
                 "\t                mixing scheme.", &
                 default=SIMMONS_SCHEME_STRING)
      CVMix_tidal_scheme_str = uppercase(CVMix_tidal_scheme_str)

      select case (CVMix_tidal_scheme_str)
        case (SIMMONS_SCHEME_STRING)    ; CS%CVMix_tidal_scheme = SIMMONS
        case (SCHMITTNER_SCHEME_STRING) ; CS%CVMix_tidal_scheme = SCHMITTNER
        case default
        call MOM_error(FATAL, "tidal_mixing_init: Unrecognized setting "// &
            "#define CVMIX_TIDAL_SCHEME "//trim(CVMix_tidal_scheme_str)//" found in input file.")
      end select
    endif ! CS%use_CVMix_tidal

    ! Read in vertical profile of tidal energy dissipation
    if ( CS%CVMix_tidal_scheme == SCHMITTNER .or. .not. CS%use_CVMix_tidal) then
      call get_param(param_file, mdl, "INT_TIDE_PROFILE", int_tide_profile_str, &
                   "INT_TIDE_PROFILE selects the vertical profile of energy "//&
                   "dissipation with INT_TIDE_DISSIPATION. Valid values are:\n"//&
                   "\t STLAURENT_02 - Use the St. Laurent et al exponential \n"//&
                   "\t                decay profile.\n"//&
                   "\t POLZIN_09 - Use the Polzin WKB-stretched algebraic \n"//&
                   "\t                decay profile.", &
                   default=STLAURENT_PROFILE_STRING)
      int_tide_profile_str = uppercase(int_tide_profile_str)

      select case (int_tide_profile_str)
        case (STLAURENT_PROFILE_STRING)   ; CS%int_tide_profile = STLAURENT_02
        case (POLZIN_PROFILE_STRING)      ; CS%int_tide_profile = POLZIN_09
        case default
          call MOM_error(FATAL, "tidal_mixing_init: Unrecognized setting "// &
              "#define INT_TIDE_PROFILE "//trim(int_tide_profile_str)//" found in input file.")
      end select
    endif

  elseif (CS%use_CVMix_tidal) then
        call MOM_error(FATAL, "tidal_mixing_init: Cannot set INT_TIDE_DISSIPATION to False "// &
            "when USE_CVMix_TIDAL is set to True.")
  endif

  call get_param(param_file, mdl, "LEE_WAVE_DISSIPATION", CS%Lee_wave_dissipation, &
                 "If true, use an lee wave driven dissipation scheme to "//&
                 "drive diapycnal mixing, along the lines of Nikurashin "//&
                 "(2010) and using the St. Laurent et al. (2002) "//&
                 "and Simmons et al. (2004) vertical profile", default=.false.)
  if (CS%lee_wave_dissipation) then
    if (CS%use_CVMix_tidal) then
        call MOM_error(FATAL, "tidal_mixing_init: Lee wave driven dissipation scheme cannot "// &
            "be used when CVMix tidal mixing scheme is active.")
    endif
    call get_param(param_file, mdl, "LEE_WAVE_PROFILE", tmpstr, &
                 "LEE_WAVE_PROFILE selects the vertical profile of energy "//&
                 "dissipation with LEE_WAVE_DISSIPATION. Valid values are:\n"//&
                 "\t STLAURENT_02 - Use the St. Laurent et al exponential \n"//&
                 "\t                decay profile.\n"//&
                 "\t POLZIN_09 - Use the Polzin WKB-stretched algebraic \n"//&
                 "\t                decay profile.", &
                 default=STLAURENT_PROFILE_STRING)
    tmpstr = uppercase(tmpstr)
    select case (tmpstr)
      case (STLAURENT_PROFILE_STRING) ; CS%lee_wave_profile = STLAURENT_02
      case (POLZIN_PROFILE_STRING) ; CS%lee_wave_profile = POLZIN_09
      case default
        call MOM_error(FATAL, "tidal_mixing_init: Unrecognized setting "// &
            "#define LEE_WAVE_PROFILE "//trim(tmpstr)//" found in input file.")
    end select
  endif

  call get_param(param_file, mdl, "INT_TIDE_LOWMODE_DISSIPATION", CS%Lowmode_itidal_dissipation, &
                 "If true, consider mixing due to breaking low modes that "//&
                 "have been remotely generated; as with itidal drag on the "//&
                 "barotropic tide, use an internal tidal dissipation scheme to "//&
                 "drive diapycnal mixing, along the lines of St. Laurent "//&
                 "et al. (2002) and Simmons et al. (2004).", default=.false.)

  if ((CS%Int_tide_dissipation .and. (CS%int_tide_profile == POLZIN_09)) .or. &
      (CS%lee_wave_dissipation .and. (CS%lee_wave_profile == POLZIN_09))) then
    if (CS%use_CVMix_tidal) then
        call MOM_error(FATAL, "tidal_mixing_init: Polzin scheme cannot "// &
            "be used when CVMix tidal mixing scheme is active.")
    endif
    call get_param(param_file, mdl, "NU_POLZIN", CS%Nu_Polzin, &
                 "When the Polzin decay profile is used, this is a "//&
                 "non-dimensional constant in the expression for the "//&
                 "vertical scale of decay for the tidal energy dissipation.", &
                 units="nondim", default=0.0697)
    call get_param(param_file, mdl, "NBOTREF_POLZIN", CS%Nbotref_Polzin, &
                 "When the Polzin decay profile is used, this is the "//&
                 "reference value of the buoyancy frequency at the ocean "//&
                 "bottom in the Polzin formulation for the vertical "//&
                 "scale of decay for the tidal energy dissipation.", &
                 units="s-1", default=9.61e-4, scale=US%T_to_s)
    call get_param(param_file, mdl, "POLZIN_DECAY_SCALE_FACTOR", &
                 CS%Polzin_decay_scale_factor, &
                 "When the Polzin decay profile is used, this is a "//&
                 "scale factor for the vertical scale of decay of the tidal "//&
                 "energy dissipation.", default=1.0, units="nondim")
    call get_param(param_file, mdl, "POLZIN_SCALE_MAX_FACTOR", &
                 CS%Polzin_decay_scale_max_factor, &
                 "When the Polzin decay profile is used, this is a factor "//&
                 "to limit the vertical scale of decay of the tidal "//&
                 "energy dissipation to POLZIN_DECAY_SCALE_MAX_FACTOR "//&
                 "times the depth of the ocean.", units="nondim", default=1.0)
    call get_param(param_file, mdl, "POLZIN_MIN_DECAY_SCALE", CS%Polzin_min_decay_scale, &
                 "When the Polzin decay profile is used, this is the "//&
                 "minimum vertical decay scale for the vertical profile\n"//&
                 "of internal tide dissipation with the Polzin (2009) formulation", &
                 units="m", default=0.0, scale=US%m_to_Z)
  endif

  if (CS%Int_tide_dissipation .or. CS%Lee_wave_dissipation) then
    call get_param(param_file, mdl, "INT_TIDE_DECAY_SCALE", CS%Int_tide_decay_scale, &
                 "The decay scale away from the bottom for tidal TKE with "//&
                 "the new coding when INT_TIDE_DISSIPATION is used.", &
                 units="m", default=500.0, scale=US%m_to_Z)
    call get_param(param_file, mdl, "MU_ITIDES", CS%Mu_itides, &
                 "A dimensionless turbulent mixing efficiency used with "//&
                 "INT_TIDE_DISSIPATION, often 0.2.", units="nondim", default=0.2)
    call get_param(param_file, mdl, "GAMMA_ITIDES", CS%Gamma_itides, &
                 "The fraction of the internal tidal energy that is "//&
                 "dissipated locally with INT_TIDE_DISSIPATION. "//&
                 "THIS NAME COULD BE BETTER.", &
                 units="nondim", default=0.3333)
    call get_param(param_file, mdl, "MIN_ZBOT_ITIDES", CS%min_zbot_itides, &
                 "Turn off internal tidal dissipation when the total "//&
                 "ocean depth is less than this value.", units="m", default=0.0, scale=US%m_to_Z)
  endif

  if ( (CS%Int_tide_dissipation .or. CS%Lee_wave_dissipation) .and. &
        .not. CS%use_CVMix_tidal) then

    allocate(CS%Nb(isd:ied,jsd:jed), source=0.)
    allocate(CS%h2(isd:ied,jsd:jed), source=0.)
    allocate(CS%TKE_itidal(isd:ied,jsd:jed), source=0.)
    allocate(CS%mask_itidal(isd:ied,jsd:jed), source=1.)

    call get_param(param_file, mdl, "KAPPA_ITIDES", CS%kappa_itides, &
                 "A topographic wavenumber used with INT_TIDE_DISSIPATION. "//&
                 "The default is 2pi/10 km, as in St.Laurent et al. 2002.", &
                 units="m-1", default=8.e-4*atan(1.0), scale=US%Z_to_m)

    call get_param(param_file, mdl, "UTIDE", CS%utide, &
                 "The constant tidal amplitude used with INT_TIDE_DISSIPATION "//&
                 "and the ice shelf melt parameterisation.", &
                 units="m s-1", default=0.0, scale=US%m_to_Z*US%T_to_s)
    allocate(CS%tideamp(is:ie,js:je), source=CS%utide)

    call get_param(param_file, mdl, "KAPPA_H2_FACTOR", CS%kappa_h2_factor, &
                 "A scaling factor for the roughness amplitude with "//&
                 "INT_TIDE_DISSIPATION.",  units="nondim", default=1.0)
    call get_param(param_file, mdl, "TKE_ITIDE_MAX", CS%TKE_itide_max, &
                 "The maximum internal tide energy source available to mix "//&
                 "above the bottom boundary layer with INT_TIDE_DISSIPATION.", &
                 units="W m-2", default=1.0e3, scale=US%W_m2_to_RZ3_T3)

    call get_param(param_file, mdl, "READ_TIDEAMP", read_tideamp, &
                 "If true, read a file (given by TIDEAMP_FILE) containing "//&
                 "the tidal amplitude with INT_TIDE_DISSIPATION. If true, "//&
                 "also used as the tidal amplitude in the ice shelf melt "//&
                 "parameterisation.", default=.false.)
    if (read_tideamp) then
      if (CS%use_CVMix_tidal) then
          call MOM_error(FATAL, "tidal_mixing_init: Tidal amplitude files are "// &
              "not compatible with CVMix tidal mixing. ")
      endif
      call get_param(param_file, mdl, "TIDEAMP_FILE", tideamp_file, &
                 "The path to the file containing the spatially varying "//&
                 "tidal amplitudes with INT_TIDE_DISSIPATION.", default="tideamp.nc")
      filename = trim(CS%inputdir) // trim(tideamp_file)
      call log_param(param_file, mdl, "INPUTDIR/TIDEAMP_FILE", filename)
      call get_param(param_file, mdl, "TIDEAMP_VARNAME", tideamp_var, &
                 "The name of the tidal amplitude variable in the input file.", &
                 default="tideamp")
      ! NOTE: There are certain cases where FMS is unable to read this file, so
      ! we use read_netCDF_data in place of MOM_read_data.
      call read_netCDF_data(filename, tideamp_var, CS%tideamp, G%domain, &
          rescale=US%m_to_Z*US%T_to_s)
    endif

    call get_param(param_file, mdl, "H2_FILE", h2_file, &
                 "The path to the file containing the sub-grid-scale "//&
                 "topographic roughness amplitude with INT_TIDE_DISSIPATION.", &
                 fail_if_missing=(.not.CS%use_CVMix_tidal))
    filename = trim(CS%inputdir) // trim(h2_file)
    call log_param(param_file, mdl, "INPUTDIR/H2_FILE", filename)
    call get_param(param_file, mdl, "ROUGHNESS_VARNAME", rough_var, &
                 "The name in the input file of the squared sub-grid-scale "//&
                 "topographic roughness amplitude variable.", default="h2")
    ! NOTE: There are certain cases where FMS is unable to read this file, so
    ! we use read_netCDF_data in place of MOM_read_data.
    call read_netCDF_data(filename, rough_var, CS%h2, G%domain, &
        rescale=US%m_to_Z**2)

    call get_param(param_file, mdl, "FRACTIONAL_ROUGHNESS_MAX", max_frac_rough, &
                 "The maximum topographic roughness amplitude as a fraction of the mean depth, "//&
                 "or a negative value for no limitations on roughness.", &
                 units="nondim", default=0.1)

    do j=js,je ; do i=is,ie
      if (max(G%meanSL(i,j) + G%bathyT(i,j), 0.0) < CS%min_zbot_itides) CS%mask_itidal(i,j) = 0.0
      CS%tideamp(i,j) = CS%tideamp(i,j) * CS%mask_itidal(i,j) * G%mask2dT(i,j)

      ! Restrict rms topo to a fraction (often 10 percent) of the column depth.
      if ((CS%tidal_answer_date < 20190101) .and. (max_frac_rough >= 0.0)) then
        hamp = min(max_frac_rough * max(G%meanSL(i,j) + G%bathyT(i,j), 0.0), sqrt(CS%h2(i,j)))
        CS%h2(i,j) = hamp*hamp
      else
        if (max_frac_rough >= 0.0) &
          CS%h2(i,j) = min((max_frac_rough * max(G%meanSL(i,j) + G%bathyT(i,j), 0.0))**2, CS%h2(i,j))
      endif

      utide = CS%tideamp(i,j)
      ! Compute the fixed part of internal tidal forcing.
      ! The units here are [R Z4 H-1 T-2 ~> J m-2 or m3 s-2] here. (Note that J m-2 = kg s-2.)
      CS%TKE_itidal(i,j) = 0.5 * CS%kappa_h2_factor * GV%H_to_RZ * &
           CS%kappa_itides * CS%h2(i,j) * utide*utide
    enddo ; enddo

  endif

  if (CS%Lee_wave_dissipation) then

    call get_param(param_file, mdl, "NIKURASHIN_TKE_INPUT_FILE", Niku_TKE_input_file, &
                 "The path to the file containing the TKE input from lee "//&
                 "wave driven mixing. Used with LEE_WAVE_DISSIPATION.", &
                 fail_if_missing=.true.)
    call get_param(param_file, mdl, "NIKURASHIN_SCALE", Niku_scale, &
                 "A non-dimensional factor by which to scale the lee-wave "//&
                 "driven TKE input. Used with LEE_WAVE_DISSIPATION.", &
                 units="nondim", default=1.0)

    filename = trim(CS%inputdir) // trim(Niku_TKE_input_file)
    call log_param(param_file, mdl, "INPUTDIR/NIKURASHIN_TKE_INPUT_FILE", filename)
    call get_param(param_file, mdl, "TKE_INPUT_VAR", TKE_input_var, &
                 "The name in the input file of the turbulent kinetic energy input variable.", &
                 default="TKE_input")
    allocate(CS%TKE_Niku(is:ie,js:je), source=0.)

    call MOM_read_data(filename, TKE_input_var, CS%TKE_Niku, G%domain, timelevel=1, &  ! ??? timelevel -aja
                       scale=Niku_scale*US%W_m2_to_RZ3_T3)

    call get_param(param_file, mdl, "GAMMA_NIKURASHIN", CS%Gamma_lee, &
                 "The fraction of the lee wave energy that is dissipated "//&
                 "locally with LEE_WAVE_DISSIPATION.", units="nondim", default=0.3333)
    call get_param(param_file, mdl, "DECAY_SCALE_FACTOR_LEE", CS%Decay_scale_factor_lee, &
                 "Scaling for the vertical decay scale of the local "//&
                 "dissipation of lee wave dissipation.", units="nondim", default=1.0)
  else
    CS%Decay_scale_factor_lee = -9.e99 ! This should never be used if CS%Lee_wave_dissipation = False
  endif

  ! Configure CVMix
  if (CS%use_CVMix_tidal) then

    ! Read in CVMix params
    !call openParameterBlock(param_file,'CVMix_TIDAL')
    call get_param(param_file, mdl, "TIDAL_MAX_COEF", CS%tidal_max_coef, &
                   "largest acceptable value for tidal diffusivity", &
                   units="m^2/s", default=50e-4, scale=US%m2_s_to_Z2_T) ! the default is 50e-4 in CVMix, 100e-4 in POP.
    call get_param(param_file, mdl, "TIDAL_DISS_LIM_TC", CS%tidal_diss_lim_tc, &
                   "Min allowable depth for dissipation for tidal-energy-constituent data. "//&
                   "No dissipation contribution is applied above TIDAL_DISS_LIM_TC.", &
                   units="m", default=0.0, scale=US%m_to_Z)
    call get_param(param_file, mdl, 'MIN_THICKNESS', CS%min_thickness, &
                   units="m", default=0.001, scale=US%m_to_Z, do_not_log=.True.)
    call get_param(param_file, mdl, "PRANDTL_TIDAL", prandtl_tidal, &
                   "Prandtl number used by CVMix tidal mixing schemes "//&
                   "to convert vertical diffusivities into viscosities.", &
                    units="nondim", default=1.0, do_not_log=.true.)
    call CVMix_put(CS%CVMix_glb_params, 'Prandtl', prandtl_tidal)

    call get_param(param_file, mdl, "TIDAL_ENERGY_TYPE", tidal_energy_type, &
                 "The type of input tidal energy flux dataset. Valid values are"//&
                   "\t Jayne\n"//&
                   "\t ER03 \n",&
                 fail_if_missing=.true.)
    ! Check whether tidal energy input format and CVMix tidal mixing scheme are consistent
    if ( .not. ( &
          (uppercase(tidal_energy_type(1:4)) == 'JAYN' .and. CS%CVMix_tidal_scheme == SIMMONS).or. &
          (uppercase(tidal_energy_type(1:4)) == 'ER03' .and. CS%CVMix_tidal_scheme == SCHMITTNER) ) )then
        call MOM_error(FATAL, "tidal_mixing_init: Tidal energy file type ("//&
                      trim(tidal_energy_type)//") is incompatible with CVMix tidal "//&
                      " mixing scheme: "//trim(CVMix_tidal_scheme_str) )
    endif
    CVMix_tidal_scheme_str = lowercase(CVMix_tidal_scheme_str)

    ! Set up CVMix
    call CVMix_init_tidal(CVmix_tidal_params_user = CS%CVMix_tidal_params,    &
                          mix_scheme              = CVMix_tidal_scheme_str,   &
                          efficiency              = CS%Mu_itides,             &
                          vertical_decay_scale    = CS%int_tide_decay_scale*US%Z_to_m,  &
                          max_coefficient         = CS%tidal_max_coef*US%Z2_T_to_m2_s,  &
                          local_mixing_frac       = CS%Gamma_itides,          &
                          depth_cutoff            = CS%min_zbot_itides*US%Z_to_m)

    call read_tidal_energy(G, GV, US, tidal_energy_type, param_file, CS)

    !call closeParameterBlock(param_file)

  endif ! CVMix on

  ! Register Diagnostics fields

  if (CS%Int_tide_dissipation .or. CS%Lee_wave_dissipation .or. &
      CS%Lowmode_itidal_dissipation) then

    CS%id_Kd_itidal = register_diag_field('ocean_model', 'Kd_itides', diag%axesTi, Time, &
         'Internal Tide Driven Diffusivity', 'm2 s-1', conversion=GV%HZ_T_to_m2_s)

    if (CS%use_CVMix_tidal) then
      CS%id_N2_int = register_diag_field('ocean_model', 'N2_int', diag%axesTi, Time, &
          'Bouyancy frequency squared, at interfaces', 's-2', conversion=US%s_to_T**2)
      !> TODO: add units
      if (CS%CVMix_tidal_scheme .eq. SIMMONS) then
        CS%id_Simmons_coeff = register_diag_field('ocean_model', 'Simmons_coeff', diag%axesT1, Time, &
             'time-invariant portion of the tidal mixing coefficient using the Simmons', '')
      else if (CS%CVMix_tidal_scheme .eq. SCHMITTNER) then
        CS%id_Schmittner_coeff = register_diag_field('ocean_model', 'Schmittner_coeff', diag%axesTL, Time, &
             'time-invariant portion of the tidal mixing coefficient using the Schmittner', '')
        CS%id_tidal_qe_md = register_diag_field('ocean_model', 'tidal_qe_md', diag%axesTL, Time, &
             'input tidal energy dissipated locally interpolated to model vertical coordinates', &
             'W m-2', conversion=US%RZ3_T3_to_W_m2)
      endif
      CS%id_vert_dep = register_diag_field('ocean_model', 'vert_dep', diag%axesTi, Time, &
           'vertical deposition function needed for Simmons et al tidal  mixing', '')
    else
      CS%id_TKE_itidal = register_diag_field('ocean_model', 'TKE_itidal', diag%axesT1, Time, &
          'Internal Tide Driven Turbulent Kinetic Energy', &
          'W m-2', conversion=US%RZ3_T3_to_W_m2)
      CS%id_Nb = register_diag_field('ocean_model', 'Nb', diag%axesT1, Time, &
           'Bottom Buoyancy Frequency', 's-1', conversion=US%s_to_T)

      CS%id_Kd_lowmode = register_diag_field('ocean_model', 'Kd_lowmode', diag%axesTi, Time, &
           'Internal Tide Driven Diffusivity (from propagating low modes)', &
           'm2 s-1', conversion=GV%HZ_T_to_m2_s)

      CS%id_Fl_itidal = register_diag_field('ocean_model', 'Fl_itides', diag%axesTi, Time, &
          'Vertical flux of tidal turbulent dissipation', &
          'm3 s-3', conversion=(GV%H_to_m*US%Z_to_m**2*US%s_to_T**3))

      CS%id_Fl_lowmode = register_diag_field('ocean_model', 'Fl_lowmode', diag%axesTi, Time, &
           'Vertical flux of tidal turbulent dissipation (from propagating low modes)', &
           'm3 s-3', conversion=(GV%H_to_m*US%Z_to_m**2*US%s_to_T**3))

      CS%id_Polzin_decay_scale = register_diag_field('ocean_model', 'Polzin_decay_scale', diag%axesT1, Time, &
           'Vertical decay scale for the tidal turbulent dissipation with Polzin scheme', &
           units='m', conversion=US%Z_to_m)

      CS%id_Polzin_decay_scale_scaled = register_diag_field('ocean_model', &
           'Polzin_decay_scale_scaled', diag%axesT1, Time, &
           'Vertical decay scale for the tidal turbulent dissipation with Polzin scheme, '// &
           'scaled by N2_bot/N2_meanz', units='m', conversion=US%Z_to_m)

      CS%id_N2_bot = register_diag_field('ocean_model', 'N2_b', diag%axesT1, Time, &
           'Bottom Buoyancy frequency squared', 's-2', conversion=US%s_to_T**2)

      CS%id_N2_meanz = register_diag_field('ocean_model', 'N2_meanz', diag%axesT1, Time, &
           'Buoyancy frequency squared averaged over the water column', 's-2', conversion=US%s_to_T**2)

      CS%id_Kd_Itidal_Work = register_diag_field('ocean_model', 'Kd_Itidal_Work', diag%axesTL, Time, &
           'Work done by Internal Tide Diapycnal Mixing', &
           'W m-2', conversion=US%RZ3_T3_to_W_m2)

      CS%id_Kd_Niku_Work = register_diag_field('ocean_model', 'Kd_Nikurashin_Work', diag%axesTL, Time, &
           'Work done by Nikurashin Lee Wave Drag Scheme', &
           'W m-2', conversion=US%RZ3_T3_to_W_m2)

      CS%id_Kd_Lowmode_Work = register_diag_field('ocean_model', 'Kd_Lowmode_Work', diag%axesTL, Time, &
           'Work done by Internal Tide Diapycnal Mixing (low modes)', &
           'W m-2', conversion=US%RZ3_T3_to_W_m2)

      if (CS%Lee_wave_dissipation) then
        CS%id_TKE_leewave = register_diag_field('ocean_model', 'TKE_leewave', diag%axesT1, Time, &
            'Lee wave Driven Turbulent Kinetic Energy', &
            'W m-2', conversion=US%RZ3_T3_to_W_m2)
        CS%id_Kd_Niku = register_diag_field('ocean_model', 'Kd_Nikurashin', diag%axesTi, Time, &
            'Lee Wave Driven Diffusivity', 'm2 s-1', conversion=GV%HZ_T_to_m2_s)
      endif
    endif ! S%use_CVMix_tidal
  endif

end function tidal_mixing_init


!> Depending on whether or not CVMix is active, calls the associated subroutine to compute internal
!! tidal dissipation and to add the effect of internal-tide-driven mixing to the layer or interface
!! diffusivities.
subroutine calculate_tidal_mixing(dz, j, N2_bot, Rho_bot, N2_lay, N2_int, TKE_to_Kd, max_TKE, &
                                  G, GV, US, CS, Kd_max, Kv, Kd_lay, Kd_int, VBF)
  type(ocean_grid_type),            intent(in)    :: G      !< The ocean's grid structure
  type(verticalGrid_type),          intent(in)    :: GV     !< The ocean's vertical grid structure
  type(unit_scale_type),            intent(in)    :: US     !< A dimensional unit scaling type
  real, dimension(SZI_(G),SZK_(GV)), intent(in)   :: dz     !< The vertical distance across layers [Z ~> m]
  integer,                          intent(in)    :: j      !< The j-index to work on
  real, dimension(SZI_(G)),         intent(in)    :: N2_bot !< The near-bottom squared buoyancy
                                                            !! frequency [T-2 ~> s-2].
  real, dimension(SZI_(G)),         intent(in)    :: Rho_bot !< The near-bottom in situ density [R ~> kg m-3]
  real, dimension(SZI_(G),SZK_(GV)), intent(in)   :: N2_lay !< The squared buoyancy frequency of the
                                                            !! layers [T-2 ~> s-2].
  real, dimension(SZI_(G),SZK_(GV)+1), intent(in) :: N2_int !< The squared buoyancy frequency at the
                                                            !! interfaces [T-2 ~> s-2].
  real, dimension(SZI_(G),SZK_(GV)), intent(in)   :: TKE_to_Kd !< The conversion rate between the TKE
                                                            !! dissipated within a layer and the
                                                            !! diapycnal diffusivity within that layer,
                                                            !! usually (~Rho_0 / (G_Earth * dRho_lay))
                                                            !! [T2 Z-1 ~> s2 m-1]
  real, dimension(SZI_(G),SZK_(GV)), intent(in)   :: max_TKE !< The energy required for a layer to
                                                            !! entrain to its maximum realizable
                                                            !! thickness [H Z2 T-3 ~> m3 s-3 or W m-2]
  type(tidal_mixing_cs),            intent(inout) :: CS     !< The control structure for this module
  real,                             intent(in)    :: Kd_max !< The maximum increment for diapycnal
                                                            !! diffusivity due to TKE-based processes,
                                                            !! [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
                                                            !! Set this to a negative value to have no limit.
  real, dimension(:,:,:),           pointer       :: Kv     !< The "slow" vertical viscosity at each interface
                                                            !! (not layer!) [H Z T-1 ~> m2 s-1 or Pa s]
  real, dimension(SZI_(G),SZK_(GV)), &
                          optional, intent(inout) :: Kd_lay !< The diapycnal diffusivity in layers
                                                            !! [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real, dimension(SZI_(G),SZK_(GV)+1), &
                          optional, intent(inout) :: Kd_int !< The diapycnal diffusivity at interfaces
                                                            !! [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  type(vbf_CS), pointer                           :: VBF    !< A diagnostic structure for vertical buoyancy fluxes

  if (CS%Int_tide_dissipation .or. CS%Lee_wave_dissipation .or. CS%Lowmode_itidal_dissipation) then
    if (CS%use_CVMix_tidal) then
      call calculate_CVMix_tidal(dz, j, N2_int, G, GV, US, CS, Kv, Kd_lay, Kd_int)
    else
      call add_int_tide_diffusivity(dz, j, N2_bot, Rho_bot, N2_lay, TKE_to_Kd, max_TKE, &
                                    G, GV, US, CS, Kd_max, Kd_lay, Kd_int, VBF)
    endif
  endif
end subroutine calculate_tidal_mixing


!> Calls the CVMix routines to compute tidal dissipation and to add the effect of internal-tide-driven
!! mixing to the interface diffusivities.
subroutine calculate_CVMix_tidal(dz, j, N2_int, G, GV, US, CS, Kv, Kd_lay, Kd_int)
  type(ocean_grid_type),   intent(in)    :: G     !< Grid structure.
  type(verticalGrid_type), intent(in)    :: GV    !< ocean vertical grid structure
  type(unit_scale_type),   intent(in)    :: US    !< A dimensional unit scaling type
  type(tidal_mixing_cs),   intent(inout) :: CS    !< This module's control structure.
  real, dimension(SZI_(G),SZK_(GV)),   intent(in) :: dz     !< The vertical distance across layers [Z ~> m]
  integer,                 intent(in)    :: j     !< The j-index to work on
  real, dimension(SZI_(G),SZK_(GV)+1), intent(in) :: N2_int !< The squared buoyancy
                                                  !! frequency at the interfaces [T-2 ~> s-2].
  real, dimension(:,:,:),  pointer       :: Kv    !< The "slow" vertical viscosity at each interface
                                                  !! (not layer!) [H Z T-1 ~> m2 s-1 or Pa s]
  real, dimension(SZI_(G),SZK_(GV)), &
                 optional, intent(inout) :: Kd_lay!< The diapycnal diffusivity in the layers
                                                  !! [H Z T-1 ~> m2 s-1 or kg m-1 s-1].
  real, dimension(SZI_(G),SZK_(GV)+1), &
                 optional, intent(inout) :: Kd_int!< The diapycnal diffusivity at interfaces
                                                  !! [H Z T-1 ~> m2 s-1 or kg m-1 s-1].
  ! Local variables
  real, dimension(SZK_(GV)+1) :: Kd_tidal    ! tidal diffusivity [m2 s-1]
  real, dimension(SZK_(GV)+1) :: Kv_tidal    ! tidal viscosity [m2 s-1]
  real, dimension(SZK_(GV)+1) :: vert_dep    ! vertical deposition [nondim]
  real, dimension(SZK_(GV)+1) :: iFaceHeight ! Height of interfaces [m]
  real, dimension(SZK_(GV)+1) :: SchmittnerSocn  ! A larger value of the Schmittner coefficint to
                                             ! use in the Southern Ocean [nondim].  If this is smaller
                                             ! than Schmittner_coeff, that standard value is used.
  real, dimension(SZK_(GV))   :: cellHeight  ! Height of cell centers [m]
  real, dimension(SZK_(GV))   :: tidal_qe_md ! Tidal dissipation energy interpolated from 3d input
                                             ! to model coordinates [R Z3 T-3 ~> W m-2]
  real, dimension(SZK_(GV)+1) :: N2_int_i    ! De-scaled interface buoyancy frequency [s-2]
  real, dimension(SZK_(GV))   :: Schmittner_coeff  ! A coefficient in the Schmittner et al (2014) mixing
                                             ! parameterization [nondim]
  real, dimension(SZK_(GV))   :: h_m         ! Cell thickness [m]
  real, allocatable, dimension(:,:) :: exp_hab_zetar ! A badly documented array that appears to be
                         ! related to the distribution of tidal mixing energy, with unusual array
                         ! extents that are not explained, that is set and used by the CVMix
                         ! tidal mixing schemes, perhaps in [m3 kg-1]?
  real :: dh, hcorr      ! Limited thicknesses and a cumulative correction [Z ~> m]
  real :: Simmons_coeff  ! A coefficient in the Simmons et al (2004) mixing parameterization [nondim]

  integer :: i, k, is, ie
  real, parameter :: rho_fw = 1000.0 ! fresh water density [kg m-3]
                                     ! TODO: when coupled, get this from CESM (SHR_CONST_RHOFW)

  is  = G%isc ; ie  = G%iec

  select case (CS%CVMix_tidal_scheme)
  case (SIMMONS)
    do i=is,ie

      if (G%mask2dT(i,j)<1) cycle

      iFaceHeight = 0.0 ! BBL is all relative to the surface
      hcorr = 0.0
      ! Compute cell center depth and cell bottom in meters (negative values in the ocean)
      do k=1,GV%ke
        dh = dz(i,k) ! Nominal thickness to use for increment, in the units of heights
        dh = dh + hcorr ! Take away the accumulated error (could temporarily make dh<0)
        hcorr = min( dh - CS%min_thickness, 0. ) ! If inflating then hcorr<0
        dh = max(dh, CS%min_thickness) ! Limited increment dh>=min_thickness
        cellHeight(k)    = iFaceHeight(k) - 0.5 * US%Z_to_m*dh
        iFaceHeight(k+1) = iFaceHeight(k) - US%Z_to_m*dh
      enddo

      call CVMix_compute_Simmons_invariant( nlev                    = GV%ke,               &
                                            energy_flux             = US%RZ3_T3_to_W_m2*CS%tidal_qe_2d(i,j), &
                                            rho                     = rho_fw,              &
                                            SimmonsCoeff            = Simmons_coeff,       &
                                            VertDep                 = vert_dep,            &
                                            zw                      = iFaceHeight,         &
                                            zt                      = cellHeight,          &
                                            CVMix_tidal_params_user = CS%CVMix_tidal_params)

      ! Since we pass tidal_qe_2d=(CS%Gamma_itides)*tidal_energy_flux_2d, and not tidal_energy_flux_2d in
      ! above subroutine call, we divide Simmons_coeff by CS%Gamma_itides as a corrective step:
      ! TODO: (CS%Gamma_itides)*tidal_energy_flux_2d is unnecessary, directly use tidal_energy_flux_2d
      Simmons_coeff = Simmons_coeff / CS%Gamma_itides


      ! XXX: Temporary de-scaling of N2_int(i,:) into a temporary variable
      do K=1,GV%ke+1
        N2_int_i(K) = US%s_to_T**2 * N2_int(i,K)
      enddo

      call CVMix_coeffs_tidal( Mdiff_out               = Kv_tidal,             &
                               Tdiff_out               = Kd_tidal,             &
                               Nsqr                    = N2_int_i,             &
                               OceanDepth              = -iFaceHeight(GV%ke+1),&
                               SimmonsCoeff            = Simmons_coeff,        &
                               vert_dep                = vert_dep,             &
                               nlev                    = GV%ke,                &
                               max_nlev                = GV%ke,                &
                               CVMix_params            = CS%CVMix_glb_params,  &
                               CVMix_tidal_params_user = CS%CVMix_tidal_params)

      ! Update diffusivity
      if (present(Kd_lay)) then
        do k=1,GV%ke
          Kd_lay(i,k) = Kd_lay(i,k) + 0.5 * GV%m2_s_to_HZ_T * (Kd_tidal(k) + Kd_tidal(k+1))
        enddo
      endif
      if (present(Kd_int)) then
        do K=1,GV%ke+1
          Kd_int(i,K) = Kd_int(i,K) + GV%m2_s_to_HZ_T * Kd_tidal(K)
        enddo
      endif
      ! Update viscosity with the proper unit conversion.
      if (associated(Kv)) then
        do K=1,GV%ke+1
          Kv(i,j,K) = Kv(i,j,K) + GV%m2_s_to_HZ_T * Kv_tidal(K)  ! Rescale from m2 s-1 to H Z T-1.
        enddo
      endif

      ! diagnostics
      if (allocated(CS%dd%Kd_itidal)) then
        CS%dd%Kd_itidal(i,j,:) = GV%m2_s_to_HZ_T * Kd_tidal(:)
      endif
      if (allocated(CS%dd%N2_int)) then
        CS%dd%N2_int(i,j,:) = N2_int(i,:)
      endif
      if (allocated(CS%dd%Simmons_coeff_2d)) then
        CS%dd%Simmons_coeff_2d(i,j) = Simmons_coeff
      endif
      if (allocated(CS%dd%vert_dep_3d)) then
        CS%dd%vert_dep_3d(i,j,:) = vert_dep(:)
      endif

    enddo ! i=is,ie

  case (SCHMITTNER)

    ! TODO: correct exp_hab_zetar shapes in CVMix_compute_Schmittner_invariant
    ! and CVMix_compute_SchmittnerCoeff low subroutines

    allocate(exp_hab_zetar(GV%ke+1,GV%ke+1))

    do i=is,ie

      if (G%mask2dT(i,j)<1) cycle

      iFaceHeight(:) = 0.0 ! BBL is all relative to the surface
      hcorr = 0.0
      ! Compute heights at cell center and interfaces, and rescale layer thicknesses
      do k=1,GV%ke
        h_m(k) = dz(i,k)*US%Z_to_m  ! Rescale thicknesses to m for use by CVmix.
        dh = dz(i,k) ! Nominal thickness to use for increment, in the units of heights
        dh = dh + hcorr ! Take away the accumulated error (could temporarily make dh<0)
        hcorr = min( dh - CS%min_thickness, 0. ) ! If inflating then hcorr<0
        dh = max(dh, CS%min_thickness) ! Limited increment dh>=min_thickness
        cellHeight(k)    = iFaceHeight(k) - 0.5 * US%Z_to_m*dh
        iFaceHeight(k+1) = iFaceHeight(k) - US%Z_to_m*dh
      enddo

      SchmittnerSocn = 0.0 ! TODO: compute this

      ! form the time-invariant part of Schmittner coefficient term
      call CVMix_compute_Schmittner_invariant(nlev                    = GV%ke,          &
                                              VertDep                 = vert_dep,       &
                                              efficiency              = CS%Mu_itides,   &
                                              rho                     = rho_fw,         &
                                              exp_hab_zetar           = exp_hab_zetar,  &
                                              zw                      = iFaceHeight,    &
                                              CVmix_tidal_params_user = CS%CVMix_tidal_params)
                  !TODO: in above call, there is no need to pass efficiency, since it gets
                  ! passed via CVMix_init_tidal and stored in CVMix_tidal_params. Change
                  ! CVMix API to prevent this redundancy.

      ! remap from input z coordinate to model coordinate:
      tidal_qe_md(:) = 0.0
      call remapping_core_h(CS%remap_cs, size(CS%h_src), CS%h_src, CS%tidal_qe_3d_in(i,j,:), &
                            GV%ke, h_m, tidal_qe_md)

      ! form the Schmittner coefficient that is based on 3D q*E, which is formed from
      ! summing q_i*TidalConstituent_i over the number of constituents.
      call CVMix_compute_SchmittnerCoeff( nlev                    = GV%ke,              &
                                          energy_flux             = US%RZ3_T3_to_W_m2*tidal_qe_md(:), &
                                          SchmittnerCoeff         = Schmittner_coeff,   &
                                          exp_hab_zetar           = exp_hab_zetar,      &
                                          CVmix_tidal_params_user = CS%CVMix_tidal_params)

      ! XXX: Temporary de-scaling of N2_int(i,:) into a temporary variable
      do k=1,GV%ke+1
        N2_int_i(k) = US%s_to_T**2 * N2_int(i,k)
      enddo

      call CVMix_coeffs_tidal_schmittner( Mdiff_out               = Kv_tidal,             &
                                          Tdiff_out               = Kd_tidal,             &
                                          Nsqr                    = N2_int_i,             &
                                          OceanDepth              = -iFaceHeight(GV%ke+1), &
                                          nlev                    = GV%ke,                &
                                          max_nlev                = GV%ke,                &
                                          SchmittnerCoeff         = Schmittner_coeff,     &
                                          SchmittnerSouthernOcean = SchmittnerSocn,       &
                                          CVmix_params            = CS%CVMix_glb_params,  &
                                          CVmix_tidal_params_user = CS%CVMix_tidal_params)

      ! Update diffusivity
      if (present(Kd_lay)) then
        do k=1,GV%ke
          Kd_lay(i,k) = Kd_lay(i,k) + 0.5 * GV%m2_s_to_HZ_T * (Kd_tidal(k) + Kd_tidal(k+1))
        enddo
      endif
      if (present(Kd_int)) then
        do K=1,GV%ke+1
          Kd_int(i,K) = Kd_int(i,K) +  (GV%m2_s_to_HZ_T * Kd_tidal(K))
        enddo
      endif

      ! Update viscosity
      if (associated(Kv)) then
        do K=1,GV%ke+1
          Kv(i,j,K) = Kv(i,j,K) + GV%m2_s_to_HZ_T * Kv_tidal(K)   ! Rescale from m2 s-1 to H Z T-1.
        enddo
      endif

      ! diagnostics
      if (allocated(CS%dd%Kd_itidal)) then
        CS%dd%Kd_itidal(i,j,:) = GV%m2_s_to_HZ_T*Kd_tidal(:)
      endif
      if (allocated(CS%dd%N2_int)) then
        CS%dd%N2_int(i,j,:) = N2_int(i,:)
      endif
      if (allocated(CS%dd%Schmittner_coeff_3d)) then
        CS%dd%Schmittner_coeff_3d(i,j,:) = Schmittner_coeff(:)
      endif
      if (allocated(CS%dd%tidal_qe_md)) then
        CS%dd%tidal_qe_md(i,j,:) = tidal_qe_md(:)
      endif
      if (allocated(CS%dd%vert_dep_3d)) then
        CS%dd%vert_dep_3d(i,j,:) = vert_dep(:)
      endif
    enddo ! i=is,ie

    deallocate(exp_hab_zetar)

  case default
    call MOM_error(FATAL, "tidal_mixing_init: Unrecognized setting "// &
         "#define CVMIX_TIDAL_SCHEME found in input file.")
  end select

end subroutine calculate_CVMix_tidal


!> This subroutine adds the effect of internal-tide-driven mixing to the layer diffusivities.
!! The mechanisms considered are (1) local dissipation of internal waves generated by the
!! barotropic flow ("itidal"), (2) local dissipation of internal waves generated by the propagating
!! low modes (rays) of the internal tide ("lowmode"), and (3) local dissipation of internal lee waves.
!! Will eventually need to add diffusivity due to other wave-breaking processes (e.g. Bottom friction,
!! Froude-number-depending breaking, PSI, etc.).
subroutine add_int_tide_diffusivity(dz, j, N2_bot, Rho_bot, N2_lay, TKE_to_Kd, max_TKE, &
                                    G, GV, US, CS, Kd_max, Kd_lay, Kd_int, VBF)
  type(ocean_grid_type),             intent(in)    :: G      !< The ocean's grid structure
  type(verticalGrid_type),           intent(in)    :: GV     !< The ocean's vertical grid structure
  type(unit_scale_type),             intent(in)    :: US     !< A dimensional unit scaling type
  real, dimension(SZI_(G),SZK_(GV)), intent(in)    :: dz     !< The vertical distance across layers [Z ~> m]
  integer,                           intent(in)    :: j      !< The j-index to work on
  real, dimension(SZI_(G)),          intent(in)    :: N2_bot !< The near-bottom squared buoyancy frequency
                                                             !! frequency [T-2 ~> s-2].
  real, dimension(SZI_(G)),          intent(in)    :: Rho_bot !< The near-bottom in situ density [R ~> kg m-3]
  real, dimension(SZI_(G),SZK_(GV)), intent(in)    :: N2_lay !< The squared buoyancy frequency of the
                                                             !! layers [T-2 ~> s-2].
  real, dimension(SZI_(G),SZK_(GV)), intent(in)    :: TKE_to_Kd !< The conversion rate between the TKE
                                                             !! dissipated within a layer and the
                                                             !! diapycnal diffusivity within that layer,
                                                             !! usually (~Rho_0 / (G_Earth * dRho_lay))
                                                             !! [T2 Z-1 ~> s2 m-1]
  real, dimension(SZI_(G),SZK_(GV)), intent(in)    :: max_TKE !< The energy required for a layer
                                                             !! to entrain to its maximum realizable
                                                             !! thickness [H Z2 T-3 ~> m3 s-3 or W m-2]
  type(tidal_mixing_cs),             intent(inout) :: CS     !< The control structure for this module
  real,                              intent(in)    :: Kd_max !< The maximum increment for diapycnal
                                                             !! diffusivity due to TKE-based processes
                                                             !! [H Z T-1 ~> m2 s-1 or kg m-1 s-1].
                                                             !! Set this to a negative value to have no limit.
  real, dimension(SZI_(G),SZK_(GV)), &
                           optional, intent(inout) :: Kd_lay !< The diapycnal diffusivity in layers
                                                             !! [H Z T-1 ~> m2 s-1 or kg m-1 s-1].
  real, dimension(SZI_(G),SZK_(GV)+1), &
                           optional, intent(inout) :: Kd_int !< The diapycnal diffusivity at interfaces
                                                             !! [H Z T-1 ~> m2 s-1 or kg m-1 s-1].
  type(vbf_CS), pointer                            :: VBF    !< A diagnostics structure for vertical buoyancy fluxes

  ! local

  real, dimension(SZI_(G)) :: &
    dztot,            & ! Vertical distance between the top and bottom of the ocean [Z ~> m]
    dztot_WKB,        & ! WKB scaled distance from top to bottom [Z ~> m]
    TKE_itidal_bot,   & ! internal tide TKE at ocean bottom [H Z2 T-3 ~> m3 s-3 or W m-2]
    TKE_Niku_bot,     & ! lee-wave TKE at ocean bottom [H Z2 T-3 ~> m3 s-3 or W m-2]
    TKE_lowmode_bot,  & ! internal tide TKE at ocean bottom lost from all remote low modes [H Z2 T-3 ~> m3 s-3 or W m-2]
    Inv_int,          & ! inverse of TKE decay for int tide over the depth of the ocean [nondim]
    Inv_int_lee,      & ! inverse of TKE decay for lee waves over the depth of the ocean [nondim]
    Inv_int_low,      & ! inverse of TKE decay for low modes over the depth of the ocean [nondim]
    z0_Polzin,        & ! TKE decay scale in Polzin formulation [Z ~> m]
    z0_Polzin_scaled, & ! TKE decay scale in Polzin formulation [Z ~> m].
                        ! multiplied by N2_bot/N2_meanz to be coherent with the WKB scaled z
                        ! z*=int(N2/N2_bot) * N2_bot/N2_meanz = int(N2/N2_meanz)
                        ! z0_Polzin_scaled = z0_Polzin * N2_bot/N2_meanz
    N2_meanz,         & ! vertically averaged squared buoyancy frequency [T-2 ~> s-2] for WKB scaling
    TKE_itidal_rem,   & ! remaining internal tide TKE (from barotropic source) [H Z2 T-3 ~> m3 s-3 or W m-2]
    TKE_Niku_rem,     & ! remaining lee-wave TKE [H Z2 T-3 ~> m3 s-3 or W m-2]
    TKE_lowmode_rem,  & ! remaining internal tide TKE (from propagating low mode source) [H Z2 T-3 ~> m3 s-3 or W m-2]
    TKE_frac_top,     & ! fraction of bottom TKE that should appear at top of a layer [nondim]
    TKE_frac_top_lee, & ! fraction of bottom TKE that should appear at top of a layer [nondim]
    TKE_frac_top_lowmode, &
                        ! fraction of bottom TKE that should appear at top of a layer [nondim]
    z_from_bot,       & ! distance from bottom [Z ~> m]
    z_from_bot_WKB      ! WKB scaled distance from bottom [Z ~> m]

  real :: Kd_add        ! Diffusivity to add in a layer [H Z T-1 ~> m2 s-1 or kg m-1 s-1]
  real :: TKE_itide_lay ! internal tide TKE imparted to a layer (from barotropic) [H Z2 T-3 ~> m3 s-3 or W m-2]
  real :: TKE_Niku_lay  ! lee-wave TKE imparted to a layer [H Z2 T-3 ~> m3 s-3 or W m-2]
  real :: TKE_lowmode_lay ! internal tide TKE imparted to a layer (from low mode) [H Z2 T-3 ~> m3 s-3 or W m-2]
  real :: frac_used     ! fraction of TKE that can be used in a layer [nondim]
  real :: Izeta         ! inverse of TKE decay scale [Z-1 ~> m-1]
  real :: Izeta_lee     ! inverse of TKE decay scale for lee waves [Z-1 ~> m-1]
  real :: z0Ps_num      ! The numerator of the unlimited z0_Polzin_scaled [Z T-3 ~> m s-3]
  real :: z0Ps_denom    ! The denominator of the unlimited z0_Polzin_scaled [T-3 ~> s-3].
  real :: z0_psl        ! temporary variable [Z ~> m]
  real :: TKE_lowmode_tot ! TKE from all low modes [R Z3 T-3 ~> W m-2]

  logical :: use_Polzin, use_Simmons
  integer :: i, k, is, ie, nz

  is = G%isc ; ie = G%iec ; nz = GV%ke

  if (.not.(CS%Int_tide_dissipation .or. CS%Lee_wave_dissipation)) return

  do i=is,ie ; dztot(i) = 0.0 ; Inv_int(i) = 0.0 ; Inv_int_lee(i) = 0.0 ; Inv_int_low(i) = 0.0 ; enddo
  do k=1,nz ; do i=is,ie
    dztot(i) = dztot(i) + dz(i,k)
  enddo ; enddo

  use_Polzin = ((CS%Int_tide_dissipation .and. (CS%int_tide_profile == POLZIN_09)) .or. &
                (CS%lee_wave_dissipation .and. (CS%lee_wave_profile == POLZIN_09)) .or. &
                (CS%Lowmode_itidal_dissipation .and. (CS%int_tide_profile == POLZIN_09)))
  use_Simmons = ((CS%Int_tide_dissipation .and. (CS%int_tide_profile == STLAURENT_02)) .or. &
                 (CS%lee_wave_dissipation .and. (CS%lee_wave_profile == STLAURENT_02)) .or. &
                 (CS%Lowmode_itidal_dissipation .and. (CS%int_tide_profile == STLAURENT_02)))

  ! Calculate parameters for vertical structure of dissipation
  ! Simmons:
  if ( use_Simmons ) then
    Izeta = 1.0 / max(CS%Int_tide_decay_scale, GV%dz_subroundoff)
    Izeta_lee = 1.0 / max(CS%Int_tide_decay_scale*CS%Decay_scale_factor_lee, GV%dz_subroundoff)
    do i=is,ie
      CS%Nb(i,j) = sqrt(N2_bot(i))
      if (allocated(CS%dd%N2_bot)) &
        CS%dd%N2_bot(i,j) = N2_bot(i)
      if ( CS%Int_tide_dissipation ) then
        if (Izeta*dztot(i) > 1.0e-14) then ! L'Hospital's version of Adcroft's reciprocal rule.
          Inv_int(i) = 1.0 / (1.0 - exp(-Izeta*dztot(i)))
        endif
      endif
      if ( CS%Lee_wave_dissipation ) then
        if (Izeta_lee*dztot(i) > 1.0e-14) then  ! L'Hospital's version of Adcroft's reciprocal rule.
          Inv_int_lee(i) = 1.0 / (1.0 - exp(-Izeta_lee*dztot(i)))
        endif
      endif
      if ( CS%Lowmode_itidal_dissipation) then
        if (Izeta*dztot(i) > 1.0e-14) then ! L'Hospital's version of Adcroft's reciprocal rule.
          Inv_int_low(i) = 1.0 / (1.0 - exp(-Izeta*dztot(i)))
        endif
      endif
      z_from_bot(i) = dz(i,nz)
    enddo
  endif ! Simmons

  ! Polzin:
  if ( use_Polzin ) then
    ! WKB scaling of the vertical coordinate
    do i=is,ie ; N2_meanz(i) = 0.0 ; enddo
    do k=1,nz ; do i=is,ie
      N2_meanz(i) = N2_meanz(i) + N2_lay(i,k) * dz(i,k)
    enddo ; enddo
    do i=is,ie
      N2_meanz(i) = N2_meanz(i) / (dztot(i) + GV%dz_subroundoff)
      if (allocated(CS%dd%N2_meanz)) &
        CS%dd%N2_meanz(i,j) = N2_meanz(i)
    enddo

    ! WKB scaled z*(z=H) z* at the surface using the modified Polzin WKB scaling
    do i=is,ie ; dztot_WKB(i) = dztot(i) ; enddo
!    do i=is,ie ; dztot_WKB(i) = 0.0 ; enddo
!    do k=1,nz ; do i=is,ie
!      dztot_WKB(i) = dztot_WKB(i) + dz(i,k) * N2_lay(i,k) / N2_meanz(i)
!    enddo ; enddo
    ! dztot_WKB(i) = dztot(i) ! Nearly equivalent and simpler

    do i=is,ie
      CS%Nb(i,j) = sqrt(N2_bot(i))
      if (CS%tidal_answer_date < 20190101) then
        if ((CS%tideamp(i,j) > 0.0) .and. &
            (CS%kappa_itides**2 * CS%h2(i,j) * CS%Nb(i,j)**3 > 1.0e-14*US%T_to_s**3) ) then
          z0_Polzin(i) = CS%Polzin_decay_scale_factor * CS%Nu_Polzin * &
                         CS%Nbotref_Polzin**2 * CS%tideamp(i,j) / &
                       ( CS%kappa_itides**2 * CS%h2(i,j) * CS%Nb(i,j)**3 )
          if (z0_Polzin(i) < CS%Polzin_min_decay_scale) &
            z0_Polzin(i) = CS%Polzin_min_decay_scale
          if (N2_meanz(i) > 1.0e-14*US%T_to_s**2  ) then
            z0_Polzin_scaled(i) = z0_Polzin(i)*CS%Nb(i,j)**2 / N2_meanz(i)
          else
            z0_Polzin_scaled(i) = CS%Polzin_decay_scale_max_factor * dztot(i)
          endif
          if (z0_Polzin_scaled(i) > (CS%Polzin_decay_scale_max_factor * dztot(i)) ) &
            z0_Polzin_scaled(i) = CS%Polzin_decay_scale_max_factor * dztot(i)
        else
          z0_Polzin(i) = CS%Polzin_decay_scale_max_factor * dztot(i)
          z0_Polzin_scaled(i) = CS%Polzin_decay_scale_max_factor * dztot(i)
        endif
      else
        z0Ps_num = (CS%Polzin_decay_scale_factor * CS%Nu_Polzin * CS%Nbotref_Polzin**2) * CS%tideamp(i,j)
        z0Ps_denom = ( CS%kappa_itides**2 * CS%h2(i,j) * CS%Nb(i,j) * N2_meanz(i) )
        if ((CS%tideamp(i,j) > 0.0) .and. &
            (z0Ps_num < z0Ps_denom * CS%Polzin_decay_scale_max_factor * dztot(i))) then
          z0_Polzin_scaled(i) = z0Ps_num / z0Ps_denom

          if (abs(N2_meanz(i) * z0_Polzin_scaled(i)) < &
              CS%Nb(i,j)**2 * (CS%Polzin_decay_scale_max_factor * dztot(i))) then
            z0_Polzin(i) = z0_Polzin_scaled(i) * (N2_meanz(i) / CS%Nb(i,j)**2)
          else
            z0_Polzin(i) = CS%Polzin_decay_scale_max_factor * dztot(i)
          endif
        else
          z0_Polzin(i) = CS%Polzin_decay_scale_max_factor * dztot(i)
          z0_Polzin_scaled(i) = CS%Polzin_decay_scale_max_factor * dztot(i)
        endif
      endif

      if (allocated(CS%dd%Polzin_decay_scale)) &
        CS%dd%Polzin_decay_scale(i,j) = z0_Polzin(i)
      if (allocated(CS%dd%Polzin_decay_scale_scaled)) &
        CS%dd%Polzin_decay_scale_scaled(i,j) = z0_Polzin_scaled(i)
      if (allocated(CS%dd%N2_bot)) &
        CS%dd%N2_bot(i,j) = CS%Nb(i,j)*CS%Nb(i,j)

      if (CS%tidal_answer_date < 20190101) then
        ! These expressions use dimensional constants to avoid NaN values.
        if ( CS%Int_tide_dissipation .and. (CS%int_tide_profile == POLZIN_09) ) then
          if (dztot_WKB(i) > 1.0e-14*US%m_to_Z) &
            Inv_int(i) = ( z0_Polzin_scaled(i) / dztot_WKB(i) ) + 1.0
        endif
        if ( CS%lee_wave_dissipation .and. (CS%lee_wave_profile == POLZIN_09) ) then
          if (dztot_WKB(i) > 1.0e-14*US%m_to_Z) &
            Inv_int_lee(i) = ( z0_Polzin_scaled(i)*CS%Decay_scale_factor_lee / dztot_WKB(i) ) + 1.0
        endif
        if ( CS%Lowmode_itidal_dissipation .and. (CS%int_tide_profile == POLZIN_09) ) then
          if (dztot_WKB(i) > 1.0e-14*US%m_to_Z) &
            Inv_int_low(i) = ( z0_Polzin_scaled(i) / dztot_WKB(i) ) + 1.0
        endif
      else
        ! These expressions give values of Inv_int < 10^14 using a variant of Adcroft's reciprocal rule.
        Inv_int(i) = 0.0 ; Inv_int_lee(i) = 0.0 ; Inv_int_low(i) = 0.0
        if ( CS%Int_tide_dissipation .and. (CS%int_tide_profile == POLZIN_09) ) then
          if (z0_Polzin_scaled(i) < 1.0e14 * dztot_WKB(i)) &
            Inv_int(i) = ( z0_Polzin_scaled(i) / dztot_WKB(i) ) + 1.0
        endif
        if ( CS%lee_wave_dissipation .and. (CS%lee_wave_profile == POLZIN_09) ) then
          if (z0_Polzin_scaled(i) < 1.0e14 * dztot_WKB(i)) &
            Inv_int_lee(i) = ( z0_Polzin_scaled(i)*CS%Decay_scale_factor_lee / dztot_WKB(i) ) + 1.0
        endif
        if ( CS%Lowmode_itidal_dissipation .and. (CS%int_tide_profile == POLZIN_09) ) then
          if (z0_Polzin_scaled(i) < 1.0e14 * dztot_WKB(i)) &
            Inv_int_low(i) = ( z0_Polzin_scaled(i) / dztot_WKB(i) ) + 1.0
        endif
      endif

      z_from_bot(i) = dz(i,nz)
      ! Use the new formulation for WKB scaling.  N2 is referenced to its vertical mean.
      if (CS%tidal_answer_date < 20190101) then
        if (N2_meanz(i) > 1.0e-14*US%T_to_s**2 ) then
          z_from_bot_WKB(i) = dz(i,nz) * N2_lay(i,nz) / N2_meanz(i)
        else ; z_from_bot_WKB(i) = 0 ; endif
      else
        if (dz(i,nz) * N2_lay(i,nz) < N2_meanz(i) * (1.0e14 * dztot_WKB(i))) then
          z_from_bot_WKB(i) = dz(i,nz) * N2_lay(i,nz) / N2_meanz(i)
        else ; z_from_bot_WKB(i) = 0 ; endif
      endif
    enddo
  endif  ! Polzin

  ! Calculate/get dissipation values at bottom
  ! Both Polzin and Simmons:
  do i=is,ie
    ! Dissipation of locally trapped internal tide (non-propagating high modes)
    if (GV%Boussinesq .or. GV%semi_Boussinesq) then
      TKE_itidal_bot(i) = min(GV%Z_to_H*CS%TKE_itidal(i,j)*CS%Nb(i,j), CS%TKE_itide_max)
    else
      TKE_itidal_bot(i) = min(GV%RZ_to_H*Rho_bot(i) * (CS%TKE_itidal(i,j)*CS%Nb(i,j)), &
                              CS%TKE_itide_max)
    endif
    if (allocated(CS%dd%TKE_itidal_used)) &
      CS%dd%TKE_itidal_used(i,j) = TKE_itidal_bot(i)
    TKE_itidal_bot(i) = (GV%RZ_to_H * CS%Mu_itides * CS%Gamma_itides) * TKE_itidal_bot(i)
    ! Dissipation of locally trapped lee waves
    TKE_Niku_bot(i) = 0.0
    if (CS%Lee_wave_dissipation) then
      TKE_Niku_bot(i) = (GV%RZ_to_H * CS%Mu_itides * CS%Gamma_lee) * CS%TKE_Niku(i,j)
    endif
    ! Dissipation of propagating internal tide (baroclinic low modes; rays) (BDM)
    TKE_lowmode_tot    = 0.0
    TKE_lowmode_bot(i) = 0.0
    if (CS%Lowmode_itidal_dissipation) then
      ! get loss rate due to wave drag on low modes (already multiplied by q)
      call get_lowmode_loss(i, j, G, CS%int_tide_CSp, "WaveDrag", TKE_lowmode_tot)
      TKE_lowmode_bot(i) = CS%Mu_itides * GV%RZ_to_H * TKE_lowmode_tot
    endif
    ! Vertical energy flux at bottom
    TKE_itidal_rem(i)  = Inv_int(i)     * TKE_itidal_bot(i)
    TKE_Niku_rem(i)    = Inv_int_lee(i) * TKE_Niku_bot(i)
    TKE_lowmode_rem(i) = Inv_int_low(i) * TKE_lowmode_bot(i)

    if (allocated(CS%dd%Fl_itidal)) &
      CS%dd%Fl_itidal(i,j,nz) = TKE_itidal_rem(i) !why is this here? BDM
  enddo

  ! Estimate the work that would be done by mixing in each layer.
  ! Simmons:
  if ( use_Simmons ) then
    do k=nz-1,2,-1 ; do i=is,ie
      if (max_TKE(i,k) <= 0.0) cycle
      z_from_bot(i) = z_from_bot(i) + dz(i,k)

      ! Fraction of bottom flux predicted to reach top of this layer
      TKE_frac_top(i)         = Inv_int(i)     * exp(-Izeta * z_from_bot(i))
      TKE_frac_top_lee(i)     = Inv_int_lee(i) * exp(-Izeta_lee * z_from_bot(i))
      TKE_frac_top_lowmode(i) = Inv_int_low(i) * exp(-Izeta * z_from_bot(i))

      ! Actual influx at bottom of layer minus predicted outflux at top of layer to give
      ! predicted power expended
      TKE_itide_lay   = TKE_itidal_rem(i)  - TKE_itidal_bot(i) * TKE_frac_top(i)
      TKE_Niku_lay    = TKE_Niku_rem(i)    - TKE_Niku_bot(i)   * TKE_frac_top_lee(i)
      TKE_lowmode_lay = TKE_lowmode_rem(i) - TKE_lowmode_bot(i)* TKE_frac_top_lowmode(i)

      ! Actual power expended may be less than predicted if stratification is weak; adjust
      if (TKE_itide_lay + TKE_Niku_lay + TKE_lowmode_lay > max_TKE(i,k)) then
        frac_used = (max_TKE(i,k)) / (TKE_itide_lay + TKE_Niku_lay + TKE_lowmode_lay)
        TKE_itide_lay   = frac_used * TKE_itide_lay
        TKE_Niku_lay    = frac_used * TKE_Niku_lay
        TKE_lowmode_lay = frac_used * TKE_lowmode_lay
      endif

      ! Calculate vertical flux available to bottom of layer above
      TKE_itidal_rem(i)  = TKE_itidal_rem(i)  - TKE_itide_lay
      TKE_Niku_rem(i)    = TKE_Niku_rem(i)    - TKE_Niku_lay
      TKE_lowmode_rem(i) = TKE_lowmode_rem(i) - TKE_lowmode_lay

      ! Convert power to diffusivity
      Kd_add  = TKE_to_Kd(i,k) * (TKE_itide_lay + TKE_Niku_lay + TKE_lowmode_lay)

      if (Kd_max >= 0.0) Kd_add = min(Kd_add, Kd_max)
      if (present(Kd_lay)) then
        Kd_lay(i,k) = Kd_lay(i,k) + Kd_add
      endif

      if (present(Kd_int)) then
        Kd_int(i,K)   = Kd_int(i,K)   + 0.5 * Kd_add
        Kd_int(i,K+1) = Kd_int(i,K+1) + 0.5 * Kd_add
      endif

      ! diagnostics
      if (allocated(CS%dd%Kd_itidal).or.(associated(VBF%Kd_itides))) then
        ! If at layers, CS%dd%Kd_itidal is just TKE_to_Kd(i,k) * TKE_itide_lay
        ! The following sets the interface diagnostics.
        Kd_add = TKE_to_Kd(i,k) * TKE_itide_lay
        if (Kd_max >= 0.0) Kd_add = min(Kd_add, Kd_max)
        if (allocated(CS%dd%Kd_itidal)) then
          if (k>1)  CS%dd%Kd_itidal(i,j,K)   = CS%dd%Kd_itidal(i,j,K)   + 0.5*Kd_add
          if (k<nz) CS%dd%Kd_itidal(i,j,K+1) = CS%dd%Kd_itidal(i,j,K+1) + 0.5*Kd_add
        endif
        if (associated(VBF%Kd_itides)) then
          !Not to be confused w/ Kd_itidal (this is to be consistent w/ output parameter names)
          if (k>1)  VBF%Kd_itides(i,j,K)   = VBF%Kd_itides(i,j,K)   + 0.5*Kd_add
          if (k<nz) VBF%Kd_itides(i,j,K+1) = VBF%Kd_itides(i,j,K+1) + 0.5*Kd_add
        endif
      endif
      if (allocated(CS%dd%Kd_Itidal_work)) &
        CS%dd%Kd_itidal_work(i,j,k) = GV%H_to_RZ * TKE_itide_lay
      if (allocated(CS%dd%Fl_itidal)) &
        CS%dd%Fl_itidal(i,j,k) = TKE_itidal_rem(i)

      if (allocated(CS%dd%Kd_Niku).or.(associated(VBF%Kd_Niku))) then
        ! If at layers, CS%dd%Kd_Niku(i,j,K) is just TKE_to_Kd(i,k) * TKE_Niku_lay
        ! The following sets the interface diagnostics.
        Kd_add = TKE_to_Kd(i,k) * TKE_Niku_lay
        if (Kd_max >= 0.0) Kd_add = min(Kd_add, Kd_max)
        if (allocated(CS%dd%Kd_Niku)) then
          if (k>1) CS%dd%Kd_Niku(i,j,K)    = CS%dd%Kd_Niku(i,j,K)   + 0.5*Kd_add
          if (k<nz) CS%dd%Kd_Niku(i,j,K+1) = CS%dd%Kd_Niku(i,j,K+1) + 0.5*Kd_add
        endif
        if (associated(VBF%Kd_Niku)) then
          if (k>1) VBF%Kd_Niku(i,j,K)    = VBF%Kd_Niku(i,j,K)   + 0.5*Kd_add
          if (k<nz) VBF%Kd_Niku(i,j,K+1) = VBF%Kd_Niku(i,j,K+1) + 0.5*Kd_add
        endif
      endif
!     if (associated(CS%dd%Kd_Niku)) CS%dd%Kd_Niku(i,j,K) = TKE_to_Kd(i,k) * TKE_Niku_lay
      if (allocated(CS%dd%Kd_Niku_work)) &
        CS%dd%Kd_Niku_work(i,j,k) = GV%H_to_RZ * TKE_Niku_lay

      if (allocated(CS%dd%Kd_lowmode).or.(associated(VBF%Kd_lowmode))) then
        ! If at layers, CS%dd%Kd_lowmode is just TKE_to_Kd(i,k) * TKE_lowmode_lay
        ! The following sets the interface diagnostics.
        Kd_add = TKE_to_Kd(i,k) * TKE_lowmode_lay
        if (Kd_max >= 0.0) Kd_add = min(Kd_add, Kd_max)
        if (allocated(CS%dd%Kd_lowmode)) then
          if (k>1)  CS%dd%Kd_lowmode(i,j,K)   = CS%dd%Kd_lowmode(i,j,K)   + 0.5*Kd_add
          if (k<nz) CS%dd%Kd_lowmode(i,j,K+1) = CS%dd%Kd_lowmode(i,j,K+1) + 0.5*Kd_add
        endif
        if (associated(VBF%Kd_lowmode)) then
          if (k>1)  VBF%Kd_lowmode(i,j,K)   = VBF%Kd_lowmode(i,j,K)   + 0.5*Kd_add
          if (k<nz) VBF%Kd_lowmode(i,j,K+1) = VBF%Kd_lowmode(i,j,K+1) + 0.5*Kd_add
        endif
      endif
      if (allocated(CS%dd%Kd_lowmode_work)) &
        CS%dd%Kd_lowmode_work(i,j,k) = GV%H_to_RZ * TKE_lowmode_lay
      if (allocated(CS%dd%Fl_lowmode)) &
        CS%dd%Fl_lowmode(i,j,k) = TKE_lowmode_rem(i)
    enddo ; enddo
  endif ! Simmons

  ! Polzin:
  if ( use_Polzin ) then
    do k=nz-1,2,-1 ; do i=is,ie
      if (max_TKE(i,k) <= 0.0) cycle
      z_from_bot(i) = z_from_bot(i) + dz(i,k)
      if (CS%tidal_answer_date < 20190101) then
        if (N2_meanz(i) > 1.0e-14*US%T_to_s**2 ) then
          z_from_bot_WKB(i) = z_from_bot_WKB(i) + dz(i,k) * N2_lay(i,k) / N2_meanz(i)
        else ; z_from_bot_WKB(i) = 0 ; endif
      else
        if (dz(i,k) * N2_lay(i,k) < (1.0e14 * dztot_WKB(i)) * N2_meanz(i)) then
          z_from_bot_WKB(i) = z_from_bot_WKB(i) + dz(i,k) * N2_lay(i,k) / N2_meanz(i)
        endif
      endif

      ! Fraction of bottom flux predicted to reach top of this layer
      TKE_frac_top(i)     = ( Inv_int(i) * z0_Polzin_scaled(i) ) / &
                            ( z0_Polzin_scaled(i) + z_from_bot_WKB(i) )
      z0_psl = z0_Polzin_scaled(i)*CS%Decay_scale_factor_lee
      TKE_frac_top_lee(i) = (Inv_int_lee(i) * z0_psl) / (z0_psl + z_from_bot_WKB(i))
      TKE_frac_top_lowmode(i) = ( Inv_int_low(i) * z0_Polzin_scaled(i) ) / &
                            ( z0_Polzin_scaled(i) + z_from_bot_WKB(i) )

      ! Actual influx at bottom of layer minus predicted outflux at top of layer to give
      ! predicted power expended
      TKE_itide_lay   = TKE_itidal_rem(i)  - TKE_itidal_bot(i) *TKE_frac_top(i)
      TKE_Niku_lay    = TKE_Niku_rem(i)    - TKE_Niku_bot(i)   * TKE_frac_top_lee(i)
      TKE_lowmode_lay = TKE_lowmode_rem(i) - TKE_lowmode_bot(i)*TKE_frac_top_lowmode(i)

      ! Actual power expended may be less than predicted if stratification is weak; adjust
      if (TKE_itide_lay + TKE_Niku_lay + TKE_lowmode_lay > max_TKE(i,k)) then
        frac_used = max_TKE(i,k) / (TKE_itide_lay + TKE_Niku_lay + TKE_lowmode_lay)
        TKE_itide_lay   = frac_used * TKE_itide_lay
        TKE_Niku_lay    = frac_used * TKE_Niku_lay
        TKE_lowmode_lay = frac_used * TKE_lowmode_lay
      endif

      ! Calculate vertical flux available to bottom of layer above
      TKE_itidal_rem(i)  = TKE_itidal_rem(i)  - TKE_itide_lay
      TKE_Niku_rem(i)    = TKE_Niku_rem(i)    - TKE_Niku_lay
      TKE_lowmode_rem(i) = TKE_lowmode_rem(i) - TKE_lowmode_lay

      ! Convert power to diffusivity
      Kd_add  = TKE_to_Kd(i,k) * (TKE_itide_lay + TKE_Niku_lay + TKE_lowmode_lay)

      if (Kd_max >= 0.0) Kd_add = min(Kd_add, Kd_max)
      if (present(Kd_lay)) then
        Kd_lay(i,k) = Kd_lay(i,k) + Kd_add
      endif

      if (present(Kd_int)) then
        Kd_int(i,K)   = Kd_int(i,K)   + 0.5 * Kd_add
        Kd_int(i,K+1) = Kd_int(i,K+1) + 0.5 * Kd_add
      endif

      ! diagnostics
      if (allocated(CS%dd%Kd_itidal).or.(associated(VBF%Kd_itides))) then
        ! If at layers, this is just CS%dd%Kd_itidal(i,j,K) = TKE_to_Kd(i,k) * TKE_itide_lay
        ! The following sets the interface diagnostics.
        Kd_add = TKE_to_Kd(i,k) * TKE_itide_lay
        if (Kd_max >= 0.0) Kd_add = min(Kd_add, Kd_max)
        if (allocated(CS%dd%Kd_itidal)) then
          if (k>1)  CS%dd%Kd_itidal(i,j,K)   = CS%dd%Kd_itidal(i,j,K)   + 0.5*Kd_add
          if (k<nz) CS%dd%Kd_itidal(i,j,K+1) = CS%dd%Kd_itidal(i,j,K+1) + 0.5*Kd_add
        endif
        if (associated(VBF%Kd_itides)) then
          !Not to be confused w/ Kd_itidal (this is to be consistent w/ output parameter names)
          if (k>1)  VBF%Kd_itides(i,j,K)   = VBF%Kd_itides(i,j,K)   + 0.5*Kd_add
          if (k<nz) VBF%Kd_itides(i,j,K+1) = VBF%Kd_itides(i,j,K+1) + 0.5*Kd_add
        endif
      endif
      if (allocated(CS%dd%Kd_Itidal_work)) &
        CS%dd%Kd_itidal_work(i,j,k) = GV%H_to_RZ * TKE_itide_lay
      if (allocated(CS%dd%Fl_itidal)) CS%dd%Fl_itidal(i,j,k) = TKE_itidal_rem(i)

      if (allocated(CS%dd%Kd_Niku).or.(associated(VBF%Kd_Niku))) then
        ! If at layers, this is just CS%dd%Kd_Niku(i,j,K) = TKE_to_Kd(i,k) * TKE_Niku_lay
        ! The following sets the interface diagnostics.
        Kd_add = TKE_to_Kd(i,k) * TKE_Niku_lay
        if (Kd_max >= 0.0) Kd_add = min(Kd_add, Kd_max)
        if (allocated(CS%dd%Kd_Niku)) then
          if (k>1) CS%dd%Kd_Niku(i,j,K)    = CS%dd%Kd_Niku(i,j,K)   + 0.5*Kd_add
          if (k<nz) CS%dd%Kd_Niku(i,j,K+1) = CS%dd%Kd_Niku(i,j,K+1) + 0.5*Kd_add
        endif
        if (associated(VBF%Kd_Niku)) then
          if (k>1) VBF%Kd_Niku(i,j,K)    = VBF%Kd_Niku(i,j,K)   + 0.5*Kd_add
          if (k<nz) VBF%Kd_Niku(i,j,K+1) = VBF%Kd_Niku(i,j,K+1) + 0.5*Kd_add
        endif
      endif
   !  if (associated(CS%dd%Kd_Niku)) CS%dd%Kd_Niku(i,j,K) = TKE_to_Kd(i,k) * TKE_Niku_lay
      if (allocated(CS%dd%Kd_Niku_work)) CS%dd%Kd_Niku_work(i,j,k) = GV%H_to_RZ * TKE_Niku_lay

      if (allocated(CS%dd%Kd_lowmode).or.(associated(VBF%Kd_lowmode))) then
        ! If at layers, CS%dd%Kd_lowmode is just TKE_to_Kd(i,k) * TKE_lowmode_lay
        ! The following sets the interface diagnostics.
        Kd_add = TKE_to_Kd(i,k) * TKE_lowmode_lay
        if (Kd_max >= 0.0) Kd_add = min(Kd_add, Kd_max)
        if (allocated(CS%dd%Kd_lowmode)) then
          if (k>1)  CS%dd%Kd_lowmode(i,j,K)   = CS%dd%Kd_lowmode(i,j,K)   + 0.5*Kd_add
          if (k<nz) CS%dd%Kd_lowmode(i,j,K+1) = CS%dd%Kd_lowmode(i,j,K+1) + 0.5*Kd_add
        endif
        if (associated(VBF%Kd_lowmode)) then
          if (k>1)  VBF%Kd_lowmode(i,j,K)   = VBF%Kd_lowmode(i,j,K)   + 0.5*Kd_add
          if (k<nz) VBF%Kd_lowmode(i,j,K+1) = VBF%Kd_lowmode(i,j,K+1) + 0.5*Kd_add
        endif
      endif
      if (allocated(CS%dd%Kd_lowmode_work)) &
        CS%dd%Kd_lowmode_work(i,j,k) = GV%H_to_RZ * TKE_lowmode_lay
      if (allocated(CS%dd%Fl_lowmode)) CS%dd%Fl_lowmode(i,j,k) = TKE_lowmode_rem(i)

    enddo ; enddo
  endif ! Polzin

end subroutine add_int_tide_diffusivity

!> Sets up diagnostics arrays for tidal mixing.
subroutine setup_tidal_diagnostics(G, GV, CS)
  type(ocean_grid_type),   intent(in) :: G  !< The ocean's grid structure
  type(verticalGrid_type), intent(in) :: GV !< The ocean's vertical grid structure
  type(tidal_mixing_cs),   intent(inout) :: CS !< The control structure for this module

  ! local
  integer :: isd, ied, jsd, jed, nz

  isd = G%isd ; ied = G%ied ; jsd = G%jsd ; jed = G%jed ; nz = GV%ke

  if ((CS%id_Kd_itidal > 0) .or. (CS%id_Kd_Itidal_work > 0)) &
    allocate(CS%dd%Kd_itidal(isd:ied,jsd:jed,nz+1), source=0.0)
  if ((CS%id_Kd_lowmode > 0) .or. (CS%id_Kd_lowmode_work > 0)) &
    allocate(CS%dd%Kd_lowmode(isd:ied,jsd:jed,nz+1), source=0.0)
  if (CS%id_Fl_itidal > 0) allocate(CS%dd%Fl_itidal(isd:ied,jsd:jed,nz+1), source=0.0)
  if (CS%id_Fl_lowmode > 0) allocate(CS%dd%Fl_lowmode(isd:ied,jsd:jed,nz+1), source=0.0)
  if (CS%id_Polzin_decay_scale > 0) allocate(CS%dd%Polzin_decay_scale(isd:ied,jsd:jed), source=0.0)
  if (CS%id_N2_bot > 0) allocate(CS%dd%N2_bot(isd:ied,jsd:jed), source=0.0)
  if (CS%id_N2_meanz > 0) allocate(CS%dd%N2_meanz(isd:ied,jsd:jed), source=0.0)
  if (CS%id_Polzin_decay_scale_scaled > 0) &
    allocate(CS%dd%Polzin_decay_scale_scaled(isd:ied,jsd:jed), source=0.0)
  if ((CS%id_Kd_Niku > 0) .or. (CS%id_Kd_Niku_work > 0)) &
    allocate(CS%dd%Kd_Niku(isd:ied,jsd:jed,nz+1), source=0.0)
  if (CS%id_Kd_Niku_work > 0) allocate(CS%dd%Kd_Niku_work(isd:ied,jsd:jed,nz), source=0.0)
  if (CS%id_Kd_Itidal_work > 0) allocate(CS%dd%Kd_Itidal_work(isd:ied,jsd:jed,nz), source=0.0)
  if (CS%id_Kd_Lowmode_Work > 0) allocate(CS%dd%Kd_Lowmode_Work(isd:ied,jsd:jed,nz), source=0.0)
  if (CS%id_TKE_itidal > 0) allocate(CS%dd%TKE_Itidal_used(isd:ied,jsd:jed), source=0.)
  ! additional diags for CVMix
  if (CS%id_N2_int > 0) allocate(CS%dd%N2_int(isd:ied,jsd:jed,nz+1), source=0.0)
  if (CS%id_Simmons_coeff > 0) then
    if (CS%CVMix_tidal_scheme /= SIMMONS) then
      call MOM_error(FATAL, "setup_tidal_diagnostics: Simmons_coeff diagnostics is available "//&
                            "only when CVMix_tidal_scheme is Simmons")
    endif
    allocate(CS%dd%Simmons_coeff_2d(isd:ied,jsd:jed), source=0.0)
  endif
  if (CS%id_vert_dep > 0) allocate(CS%dd%vert_dep_3d(isd:ied,jsd:jed,nz+1), source=0.0)
  if (CS%id_Schmittner_coeff > 0) then
    if (CS%CVMix_tidal_scheme /= SCHMITTNER) then
      call MOM_error(FATAL, "setup_tidal_diagnostics: Schmittner_coeff diagnostics is available "//&
                            "only when CVMix_tidal_scheme is Schmittner.")
    endif
    allocate(CS%dd%Schmittner_coeff_3d(isd:ied,jsd:jed,nz), source=0.0)
  endif
  if (CS%id_tidal_qe_md > 0) then
    if (CS%CVMix_tidal_scheme /= SCHMITTNER) then
      call MOM_error(FATAL, "setup_tidal_diagnostics: tidal_qe_md diagnostics is available "//&
                            "only when CVMix_tidal_scheme is Schmittner.")
    endif
    allocate(CS%dd%tidal_qe_md(isd:ied,jsd:jed,nz), source=0.0)
  endif
end subroutine setup_tidal_diagnostics

!> This subroutine offers up diagnostics of the tidal mixing.
subroutine post_tidal_diagnostics(G, GV, h ,CS)
  type(ocean_grid_type),    intent(in)   :: G   !< The ocean's grid structure
  type(verticalGrid_type),  intent(in)   :: GV  !< The ocean's vertical grid structure.
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)),  &
                            intent(in)   :: h   !< Layer thicknesses [H ~> m or kg m-2].
  type(tidal_mixing_cs),    intent(inout) :: CS !< The control structure for this module

  if (CS%Int_tide_dissipation .or. CS%Lee_wave_dissipation .or. CS%Lowmode_itidal_dissipation) then
    if (CS%id_TKE_itidal  > 0) call post_data(CS%id_TKE_itidal,  CS%dd%TKE_itidal_used, CS%diag)
    if (CS%id_TKE_leewave > 0) call post_data(CS%id_TKE_leewave, CS%TKE_Niku,        CS%diag)
    if (CS%id_Nb          > 0) call post_data(CS%id_Nb,      CS%Nb,      CS%diag)
    if (CS%id_N2_bot      > 0) call post_data(CS%id_N2_bot,  CS%dd%N2_bot,  CS%diag)
    if (CS%id_N2_meanz    > 0) call post_data(CS%id_N2_meanz, CS%dd%N2_meanz, CS%diag)

    if (CS%id_Fl_itidal > 0) call post_data(CS%id_Fl_itidal, CS%dd%Fl_itidal, CS%diag)
    if (CS%id_Kd_itidal > 0) call post_data(CS%id_Kd_itidal, CS%dd%Kd_itidal, CS%diag)
    if (CS%id_Kd_Niku   > 0) call post_data(CS%id_Kd_Niku,   CS%dd%Kd_Niku,   CS%diag)
    if (CS%id_Kd_lowmode> 0) call post_data(CS%id_Kd_lowmode, CS%dd%Kd_lowmode, CS%diag)
    if (CS%id_Fl_lowmode> 0) call post_data(CS%id_Fl_lowmode, CS%dd%Fl_lowmode, CS%diag)

    if (CS%id_N2_int> 0)        call post_data(CS%id_N2_int, CS%dd%N2_int, CS%diag)
    if (CS%id_vert_dep> 0)      call post_data(CS%id_vert_dep, CS%dd%vert_dep_3d, CS%diag)
    if (CS%id_Simmons_coeff> 0) call post_data(CS%id_Simmons_coeff, CS%dd%Simmons_coeff_2d, CS%diag)
    if (CS%id_Schmittner_coeff> 0) call post_data(CS%id_Schmittner_coeff, CS%dd%Schmittner_coeff_3d, CS%diag)
    if (CS%id_tidal_qe_md> 0) call post_data(CS%id_tidal_qe_md, CS%dd%tidal_qe_md, CS%diag)

    if (CS%id_Kd_Itidal_Work > 0) &
      call post_data(CS%id_Kd_Itidal_Work, CS%dd%Kd_Itidal_Work, CS%diag)
    if (CS%id_Kd_Niku_Work > 0) call post_data(CS%id_Kd_Niku_Work, CS%dd%Kd_Niku_Work, CS%diag)
    if (CS%id_Kd_Lowmode_Work > 0) &
      call post_data(CS%id_Kd_Lowmode_Work, CS%dd%Kd_Lowmode_Work, CS%diag)

    if (CS%id_Polzin_decay_scale > 0 ) &
      call post_data(CS%id_Polzin_decay_scale, CS%dd%Polzin_decay_scale, CS%diag)
    if (CS%id_Polzin_decay_scale_scaled > 0 ) &
      call post_data(CS%id_Polzin_decay_scale_scaled, CS%dd%Polzin_decay_scale_scaled, CS%diag)
  endif

  if (allocated(CS%dd%Kd_itidal)) deallocate(CS%dd%Kd_itidal)
  if (allocated(CS%dd%Kd_lowmode)) deallocate(CS%dd%Kd_lowmode)
  if (allocated(CS%dd%Fl_itidal)) deallocate(CS%dd%Fl_itidal)
  if (allocated(CS%dd%Fl_lowmode)) deallocate(CS%dd%Fl_lowmode)
  if (allocated(CS%dd%Polzin_decay_scale)) deallocate(CS%dd%Polzin_decay_scale)
  if (allocated(CS%dd%Polzin_decay_scale_scaled)) deallocate(CS%dd%Polzin_decay_scale_scaled)
  if (allocated(CS%dd%N2_bot)) deallocate(CS%dd%N2_bot)
  if (allocated(CS%dd%N2_meanz)) deallocate(CS%dd%N2_meanz)
  if (allocated(CS%dd%Kd_Niku)) deallocate(CS%dd%Kd_Niku)
  if (allocated(CS%dd%Kd_Niku_work)) deallocate(CS%dd%Kd_Niku_work)
  if (allocated(CS%dd%Kd_Itidal_Work))  deallocate(CS%dd%Kd_Itidal_Work)
  if (allocated(CS%dd%Kd_Lowmode_Work)) deallocate(CS%dd%Kd_Lowmode_Work)
  if (allocated(CS%dd%TKE_itidal_used)) deallocate(CS%dd%TKE_itidal_used)
  if (allocated(CS%dd%N2_int)) deallocate(CS%dd%N2_int)
  if (allocated(CS%dd%vert_dep_3d)) deallocate(CS%dd%vert_dep_3d)
  if (allocated(CS%dd%Simmons_coeff_2d)) deallocate(CS%dd%Simmons_coeff_2d)
  if (allocated(CS%dd%Schmittner_coeff_3d)) deallocate(CS%dd%Schmittner_coeff_3d)
  if (allocated(CS%dd%tidal_qe_md)) deallocate(CS%dd%tidal_qe_md)
end subroutine post_tidal_diagnostics

!> This subroutine returns a zonal slice of the topographic roughness amplitudes
subroutine tidal_mixing_h_amp(h_amp, G, j, CS)
  type(ocean_grid_type),    intent(in)  :: G     !< The ocean's grid structure
  real, dimension(SZI_(G)), intent(out) :: h_amp !< The topographic roughness amplitude [Z ~> m]
  integer,                  intent(in)  :: j     !< j-index of the row to work on
  type(tidal_mixing_cs),    intent(in)  :: CS    !< The control structure for this module

  integer :: i

  h_amp(:) = 0.0
  if ( CS%Int_tide_dissipation .and. .not. CS%use_CVMix_tidal ) then
    do i=G%isc,G%iec
      h_amp(i) = sqrt(CS%h2(i,j))
    enddo
  endif

end subroutine tidal_mixing_h_amp

! TODO: move this subroutine to MOM_internal_tide_input module (?)
!> This subroutine read tidal energy inputs from a file.
subroutine read_tidal_energy(G, GV, US, tidal_energy_type, param_file, CS)
  type(ocean_grid_type),   intent(in) :: G    !< The ocean's grid structure
  type(verticalGrid_type), intent(in) :: GV   !< Vertical grid structure
  type(unit_scale_type),   intent(in) :: US   !< A dimensional unit scaling type
  character(len=20),       intent(in) :: tidal_energy_type !< The type of tidal energy inputs to read
  type(param_file_type),   intent(in)    :: param_file !< Run-time parameter file handle
  type(tidal_mixing_cs),   intent(inout) :: CS   !< The control structure for this module

  ! local variables
  character(len=200) :: tidal_energy_file  ! Input file names or paths
  character(len=200) :: tidal_input_var    ! Input file variable name
  character(len=40)  :: mdl = "MOM_tidal_mixing"     !< This module's name.
  integer :: i, j, isd, ied, jsd, jed
  real, allocatable, dimension(:,:) :: &
    tidal_energy_flux_2d  ! Input tidal energy flux at T-grid points [R Z3 T-3 ~> W m-2]

  isd = G%isd ; ied = G%ied ; jsd = G%jsd ; jed = G%jed

  call get_param(param_file, mdl, "TIDAL_ENERGY_FILE", tidal_energy_file, &
                 "The path to the file containing tidal energy dissipation. "//&
                 "Used with CVMix tidal mixing schemes.", fail_if_missing=.true.)
  tidal_energy_file = trim(CS%inputdir) // trim(tidal_energy_file)

  select case (uppercase(tidal_energy_type(1:4)))
  case ('JAYN') ! Jayne 2009
    if (.not. allocated(CS%tidal_qe_2d)) allocate(CS%tidal_qe_2d(isd:ied,jsd:jed))
    allocate(tidal_energy_flux_2d(isd:ied,jsd:jed))
    call get_param(param_file, mdl, "TIDAL_DISSIPATION_VAR", tidal_input_var, &
                 "The name in the input file of the tidal energy source for mixing.", &
                 default="wave_dissipation")
    call MOM_read_data(tidal_energy_file, tidal_input_var, tidal_energy_flux_2d, G%domain, scale=US%W_m2_to_RZ3_T3)
    do j=G%jsc,G%jec ; do i=G%isc,G%iec
      CS%tidal_qe_2d(i,j) = CS%Gamma_itides * tidal_energy_flux_2d(i,j)
    enddo ; enddo
    deallocate(tidal_energy_flux_2d)
  case ('ER03') ! Egbert & Ray 2003
    call read_tidal_constituents(G, GV, US, tidal_energy_file, param_file, CS)
  case default
    call MOM_error(FATAL, "read_tidal_energy: Unknown tidal energy file type.")
  end select

end subroutine read_tidal_energy

!> This subroutine reads tidal input energy from a file by constituent.
subroutine read_tidal_constituents(G, GV, US, tidal_energy_file, param_file, CS)
  type(ocean_grid_type), intent(in) :: G    !< The ocean's grid structure
  type(verticalGrid_type), intent(in) :: GV !< Vertical grid structure
  type(unit_scale_type), intent(in) :: US   !< A dimensional unit scaling type
  character(len=200),    intent(in) :: tidal_energy_file !< The file from which to read tidal energy inputs
  type(param_file_type), intent(in)    :: param_file !< Run-time parameter file handle
  type(tidal_mixing_cs), intent(inout) :: CS   !< The control structure for this module

  ! local variables
  real, parameter :: C1_3 = 1.0/3.0  ! A rational constant [nondim]
  real, dimension(SZI_(G),SZJ_(G)) :: &
    tidal_qk1, &  ! qk1 coefficient used in Schmittner & Egbert [nondim]
    tidal_qo1     ! qo1 coefficient used in Schmittner & Egbert [nondim]
  real, allocatable, dimension(:) :: &
    z_t, &        ! depth from surface to midpoint of input layer [Z ~> m]
    z_w           ! depth from surface to top of input layer [Z ~> m]
  real, allocatable, dimension(:,:,:) :: &
    tc_m2, &      ! input lunar semidiurnal tidal energy flux [R Z3 T-3 ~> W m-2]
    tc_s2, &      ! input solar semidiurnal tidal energy flux [R Z3 T-3 ~> W m-2]
    tc_k1, &      ! input lunar diurnal tidal energy flux [R Z3 T-3 ~> W m-2]
    tc_o1         ! input lunar diurnal tidal energy flux [R Z3 T-3 ~> W m-2]
  integer, dimension(4) :: nz_in
  integer               :: k, is, ie, js, je, isd, ied, jsd, jed, i, j

  is = G%isc ; ie = G%iec ; js = G%jsc ; je = G%jec
  isd = G%isd ; ied = G%ied ; jsd = G%jsd ; jed = G%jed

  ! get number of input levels:
  call field_size(tidal_energy_file, 'z_t', nz_in)

  ! allocate local variables
  allocate(z_t(nz_in(1)), z_w(nz_in(1)) )
  allocate(tc_m2(isd:ied,jsd:jed,nz_in(1)), &
           tc_s2(isd:ied,jsd:jed,nz_in(1)), &
           tc_k1(isd:ied,jsd:jed,nz_in(1)), &
           tc_o1(isd:ied,jsd:jed,nz_in(1)) )

  ! allocate CS variables associated with 3d tidal energy dissipation
  if (.not. allocated(CS%tidal_qe_3d_in)) allocate(CS%tidal_qe_3d_in(isd:ied,jsd:jed,nz_in(1)))
  if (.not. allocated(CS%h_src))          allocate(CS%h_src(nz_in(1)))

  ! read in tidal constituents
  call MOM_read_data(tidal_energy_file, 'M2', tc_m2, G%domain, scale=US%W_m2_to_RZ3_T3)
  call MOM_read_data(tidal_energy_file, 'S2', tc_s2, G%domain, scale=US%W_m2_to_RZ3_T3)
  call MOM_read_data(tidal_energy_file, 'K1', tc_k1, G%domain, scale=US%W_m2_to_RZ3_T3)
  call MOM_read_data(tidal_energy_file, 'O1', tc_o1, G%domain, scale=US%W_m2_to_RZ3_T3)
  ! Note the hard-coded assumption that z_t and z_w in the file are in centimeters.
  call MOM_read_data(tidal_energy_file, 'z_t', z_t, scale=0.01*US%m_to_Z)
  call MOM_read_data(tidal_energy_file, 'z_w', z_w, scale=0.01*US%m_to_Z)

  do j=js,je ; do i=is,ie
    if (abs(G%geoLatT(i,j)) < 30.0) then
      tidal_qk1(i,j) = C1_3
      tidal_qo1(i,j) = C1_3
    else
      tidal_qk1(i,j) = 1.0
      tidal_qo1(i,j) = 1.0
    endif
  enddo ; enddo

  CS%tidal_qe_3d_in(:,:,:) = 0.0
  do k=1,nz_in(1)
    ! Store the input cell thickness in m for use with CVmix.
    CS%h_src(k) = US%Z_to_m*(z_t(k)-z_w(k))*2.0
    ! form tidal_qe_3d_in from weighted tidal constituents
    do j=js,je ; do i=is,ie
      if ((z_t(k) <= G%bathyT(i,j) + G%Z_ref) .and. (z_w(k) > CS%tidal_diss_lim_tc)) &
        CS%tidal_qe_3d_in(i,j,k) = C1_3*tc_m2(i,j,k) + C1_3*tc_s2(i,j,k) + &
                tidal_qk1(i,j)*tc_k1(i,j,k) + tidal_qo1(i,j)*tc_o1(i,j,k)
    enddo ; enddo
  enddo

  ! test if qE is positive
  if (any(CS%tidal_qe_3d_in<0.0)) then
    call MOM_error(FATAL, "read_tidal_constituents: Negative tidal_qe_3d_in terms.")
  endif

  !! collapse 3D q*E to 2D q*E
  !CS%tidal_qe_2d(:,:) = 0.0
  !do k=1,nz_in(1) ; do j=js,je ; do i=is,ie
  !  if (z_t(k) <= G%bathyT(i,j) + G%Z_ref) &
  !    CS%tidal_qe_2d(i,j) = CS%tidal_qe_2d(i,j) + CS%tidal_qe_3d_in(i,j,k)
  !enddo ; enddo ; enddo

  ! initialize input remapping:
  call initialize_remapping(CS%remap_cs, remapping_scheme="PLM", &
                            boundary_extrapolation=.false., check_remapping=CS%debug, &
                            answer_date=CS%remap_answer_date, &
                            h_neglect=GV%H_subroundoff, h_neglect_edge=GV%H_subroundoff)

  deallocate(tc_m2)
  deallocate(tc_s2)
  deallocate(tc_k1)
  deallocate(tc_o1)
  deallocate(z_t)
  deallocate(z_w)

end subroutine read_tidal_constituents

!> Deallocate fields
subroutine tidal_mixing_end(CS)
  type(tidal_mixing_cs), intent(inout) :: CS !< This module's control structure, which
                                             !! will be deallocated in this routine.

  ! TODO: deallocate all the dynamically allocated members here ...
  if (allocated(CS%tidal_qe_2d))    deallocate(CS%tidal_qe_2d)
  if (allocated(CS%tidal_qe_3d_in)) deallocate(CS%tidal_qe_3d_in)
  if (allocated(CS%h_src))          deallocate(CS%h_src)
end subroutine tidal_mixing_end

end module MOM_tidal_mixing
