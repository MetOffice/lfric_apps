!-----------------------------------------------------------------------------
! (c) Crown copyright 2023 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
! Some content in this file was generated or refactored with assistance from
! - Met Office Claude Code via AI Foundry (Opus 5); #709
! - Met Office Github Copilot Enterprise
!-----------------------------------------------------------------------------
!> @brief Interface to CASIM microphysics scheme.

module casim_kernel_mod

use argument_mod,      only: arg_type,                  &
                             GH_FIELD, GH_REAL,         &
                             GH_READ, GH_WRITE,         &
                             GH_READWRITE,              &
                             ANY_DISCONTINUOUS_SPACE_1, &
                             ANY_DISCONTINUOUS_SPACE_2, &
                             CELL_COLUMN
use fs_continuity_mod, only: WTHETA, W3
use kernel_mod,        only: kernel_type
use empty_data_mod,    only: empty_real_data
use aerosol_config_mod, only: murk_prognostic
use microphysics_config_mod, only: casim_cdnc_opt, casim_cdnc_opt_external, &
                                   casim_cdnc_opt_fixed

implicit none

private

!-------------------------------------------------------------------------------
! Public types
!-------------------------------------------------------------------------------
!> The type declaration for the kernel.
!> Contains the metadata needed by the Psy layer

type, public, extends(kernel_type) :: casim_kernel_type
  private
  type(arg_type) :: meta_args(73) = (/                                      &
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! mv_wth
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! ml_wth
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! mi_wth
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! mr_wth
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! mg_wth
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! ms_wth
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! cfl_wth
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! cff_wth
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! bcf_wth
       arg_type(GH_FIELD, GH_REAL, GH_READWRITE,  WTHETA),                  & ! nl_mphys
       arg_type(GH_FIELD, GH_REAL, GH_READWRITE,  WTHETA),                  & ! nr_mphys
       arg_type(GH_FIELD, GH_REAL, GH_READWRITE,  WTHETA),                  & ! ni_mphys
       arg_type(GH_FIELD, GH_REAL, GH_READWRITE,  WTHETA),                  & ! ns_mphys
       arg_type(GH_FIELD, GH_REAL, GH_READWRITE,  WTHETA),                  & ! ng_mphys
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! w_phys
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! theta_in_wth
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! exner_in_wth
       arg_type(GH_FIELD, GH_REAL, GH_READ,  W3),                           & ! wetrho_in_w3
       arg_type(GH_FIELD, GH_REAL, GH_READ,  W3),                           & ! dry_rho_in_w3
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! dry_rho_in_wth
       arg_type(GH_FIELD, GH_REAL, GH_READ,  W3),                           & ! u_in_w3
       arg_type(GH_FIELD, GH_REAL, GH_READ,  W3),                           & ! v_in_w3
       arg_type(GH_FIELD, GH_REAL, GH_READ,  W3),                           & ! height_w3
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! height_wth
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! dmv_wth
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! dml_wth
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! dmi_wth
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! dmr_wth
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! dmg_wth
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! dms_wth
       arg_type(GH_FIELD, GH_REAL, GH_READWRITE,  WTHETA),                  & ! dcfl_wth
       arg_type(GH_FIELD, GH_REAL, GH_READWRITE,  WTHETA),                  & ! dcff_wth
       arg_type(GH_FIELD, GH_REAL, GH_READWRITE,  WTHETA),                  & ! dbcf_wth
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE_1),    & ! ls_rain_2d
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE_1),    & ! ls_snow_2d
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE_1),    & ! ls_graup_2d
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE_1),    & ! lsca_2d
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! ls_rain_3d
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! ls_snow_3d
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! autoconv
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! accretion
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! rim_cry
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! rim_agg
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! ls_graup_3d
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! theta_inc
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! cloud_drop_no_conc
       arg_type(GH_FIELD, GH_REAL, GH_READWRITE,  WTHETA),                  & ! murk
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! refl_tot
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE_1),    & ! refl_1km
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! superc_liq
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, WTHETA),                       & ! superc_rain
       arg_type(GH_FIELD, GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE_1),    & ! conv_ppn_frac
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! n_ait_sol
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! ait_sol_su
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! ait_sol_bc
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! ait_sol_om
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! n_acc_sol
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! acc_sol_su
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! acc_sol_bc
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! acc_sol_om
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! acc_sol_ss
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! n_cor_sol
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! cor_sol_su
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! cor_sol_bc
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! cor_sol_om
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! cor_sol_ss
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! n_ait_ins
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! ait_ins_bc
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! ait_ins_om
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! n_acc_ins
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! acc_ins_du
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA),                       & ! n_cor_ins
       arg_type(GH_FIELD, GH_REAL, GH_READ,  WTHETA)                        & ! cor_ins_du
       /)
   integer :: operates_on = CELL_COLUMN
contains
  procedure, nopass :: casim_code
end type

public :: casim_code

contains

!> @brief Interface to the CASIM microphysics scheme
!>@details The CASIM Microphysics scheme calculates:
!>             1) Precipitation rates output to the surface
!>                and other physics schemes.
!>             2) Increments to the large scale prognostics
!>                due to cloud microphysical processes
!>                (e.g. latent heating and cooling).
!>         See UMDP50 for full scheme details
!> @param[in]     nlayers             Number of layers
!> @param[in]     mv_wth              Vapour mass mixing ratio
!> @param[in]     ml_wth              Liquid cloud mass mixing ratio
!> @param[in]     mi_wth              Ice cloud mass mixing ratio
!> @param[in]     mr_wth              Rain mass mixing ratio
!> @param[in]     mg_wth              Graupel mass mixing ratio
!> @param[in]     ms_wth              Snow mass mixing ratio
!> @param[in]     cfl_wth             Liquid cloud fraction
!> @param[in]     cff_wth             Ice cloud fraction
!> @param[in]     bcf_wth             Bulk cloud fraction
!> @param[in,out] nl_mphys            CASIM cloud-droplet number concentration
!> @param[in,out] nr_mphys            CASIM rain-drop number concentration
!> @param[in,out] ni_mphys            CASIM cloud-ice number concentration
!> @param[in,out] ns_mphys            CASIM snow number concentration
!> @param[in,out] ng_mphys            CASIM graupel number concentration
!> @param[in]     w_phys              'Vertical' wind in theta space
!> @param[in]     theta_in_wth        Potential temperature field
!> @param[in]     exner_in_wth        Exner pressure in potential temperature space
!> @param[in]     wetrho_in_w3        Wet density in density space
!> @param[in]     dry_rho_in_w3       Dry density in density space
!> @param[in]     dry_rho_in_wth      Dry density in potential temperature space
!> @param[in]     u_in_w3             'Zonal' wind in density space
!> @param[in]     v_in_w3             'Meridional' wind in density space
!> @param[in]     height_w3           Height of density space levels above surface
!> @param[in]     height_wth          Height of theta levels above surface
!> @param[in,out] dmv_wth             Increment to vapour mass mixing ratio
!> @param[in,out] dml_wth             Increment to liquid cloud mass mixing ratio
!> @param[in,out] dmi_wth             Increment to ice cloud mass mixing ratio
!> @param[in,out] dmr_wth             Increment to rain mass mixing ratio
!> @param[in,out] dmg_wth             Increment to graupel mass mixing ratio
!> @param[in,out] dms_wth             Increment to snow mass mixing ratio
!> @param[in,out] dcfl_wth            Increment to liquid cloud fraction
!> @param[in,out] dcff_wth            Increment to ice cloud fraction
!> @param[in,out] dbcf_wth            Increment to bulk cloud fraction
!> @param[in,out] ls_rain_2d          Large scale rain from twod_fields
!> @param[in,out] ls_snow_2d          Large scale snow from twod_fields
!> @param[in,out] ls_graup_2d         Large scale graupel from twod_fields
!> @param[in,out] lsca_2d             Large scale cloud amount (2d)
!> @param[in,out] ls_rain_3d          Large scale rain on model layers
!> @param[in,out] ls_snow_3d          Large scale snow on model layers
!> @param[in,out] ls_graup_3d         Large scale graupel on model layers
!> @param[in,out] autoconv            Rain autoconversion rate (kg kg-1 s-1)
!> @param[in,out] accretion           Rain accretion rate (kg kg-1 s-1)
!> @param[in,out] rim_cry             Riming rate for ice crystals (kg kg-1 s-1)
!> @param[in,out] rim_agg             Riming rate for ice aggregates (kg kg-1 s-1)
!> @param[in,out] theta_inc           Increment to theta
!> @param[in,out] cloud_drop_no_conc  In-cloud drop number for radiation
!> @param[in,out] refl_tot            Total radar reflectivity for diagnostic
!!                                     on all levels (dBZ)
!> @param[in,out] refl_1km            Radar reflectivity (dBZ) at 1km above the
!!                                     surface
!> @param[in,out] superc_liq          Supercooled liquid cloud mass mixing ratio
!> @param[in,out] superc_rain         Supercooled rain mass mixing ratio
!> @param[in]     n_ait_sol           Soluble Aitken mode number mixing ratio
!> @param[in]     ait_sol_su          Soluble Aitken mode H2SO4 mass mixing ratio
!> @param[in]     ait_sol_bc          Soluble Aitken mode black carbon m.m.r.
!> @param[in]     ait_sol_om          Soluble Aitken mode organic m.m.r.
!> @param[in]     n_acc_sol           Soluble accumulation mode number m.r.
!> @param[in]     acc_sol_su          Soluble accumulation mode H2SO4 m.m.r.
!> @param[in]     acc_sol_bc          Soluble accumulation mode black carbon m.m.r.
!> @param[in]     acc_sol_om          Soluble accumulation mode organic m.m.r.
!> @param[in]     acc_sol_ss          Soluble accumulation mode sea salt m.m.r.
!> @param[in]     n_cor_sol           Soluble coarse mode number mixing ratio
!> @param[in]     cor_sol_su          Soluble coarse mode H2SO4 mass mixing ratio
!> @param[in]     cor_sol_bc          Soluble coarse mode black carbon m.m.r.
!> @param[in]     cor_sol_om          Soluble coarse mode organic m.m.r.
!> @param[in]     cor_sol_ss          Soluble coarse mode sea salt m.m.r.
!> @param[in]     n_ait_ins           Insoluble Aitken mode number mixing ratio
!> @param[in]     ait_ins_bc          Insoluble Aitken mode black carbon m.m.r.
!> @param[in]     ait_ins_om          Insoluble Aitken mode organic m.m.r.
!> @param[in]     n_acc_ins           Insoluble accumulation mode number m.r.
!> @param[in]     acc_ins_du          Insoluble accumulation mode dust m.m.r.
!> @param[in]     n_cor_ins           Insoluble coarse mode number mixing ratio
!> @param[in]     cor_ins_du          Insoluble coarse mode dust m.m.r.
!> @param[in]     ndf_wth             Number of degrees of freedom per cell for
!!                                     potential temperature space
!> @param[in]     undf_wth            Number unique of degrees of freedom for
!!                                     potential temperature space
!> @param[in]     map_wth             Dofmap for the cell at the base of the
!!                                     column for potential temperature space
!> @param[in]     ndf_w3              Number of degrees of freedom per cell for
!!                                     density space
!> @param[in]     undf_w3             Number unique of degrees of freedom for
!!                                     density space
!> @param[in]     map_w3              Dofmap for the cell at the base of the
!!                                     column for density space
!> @param[in]     ndf_2d              Number of degrees of freedom per cell for
!!                                     2D fields
!> @param[in]     undf_2d             Number unique of degrees of freedom for
!!                                     2D fields
!> @param[in]     map_2d              Dofmap for the cell at the base of the
!!                                     column for 2D fields

subroutine casim_code( nlayers,                     &
                       mv_wth,   ml_wth,   mi_wth,  &
                       mr_wth,   mg_wth,   ms_wth,  &
                       cfl_wth,  cff_wth,  bcf_wth, &
                       nl_mphys, nr_mphys,          &
                       ni_mphys, ns_mphys, ng_mphys,&
                       w_phys,                      &
                       theta_in_wth,                &
                       exner_in_wth, wetrho_in_w3,  &
                       dry_rho_in_w3,               &
                       dry_rho_in_wth,              &
                       u_in_w3, v_in_w3,            &
                       height_w3, height_wth,       &
                       dmv_wth,  dml_wth,  dmi_wth, &
                       dmr_wth,  dmg_wth,  dms_wth, &
                       dcfl_wth, dcff_wth, dbcf_wth,&
                       ls_rain_2d, ls_snow_2d,      &
                       ls_graup_2d, lsca_2d,        &
                       ls_rain_3d, ls_snow_3d,      &
                       ls_graup_3d,                 &
                       autoconv, accretion,         &
                       rim_cry, rim_agg,            &
                       theta_inc,                   &
                       cloud_drop_no_conc, murk,    &
                       refl_tot, refl_1km,          &
                       superc_liq, superc_rain,     &
                       conv_ppn_frac,               &
                       n_ait_sol, ait_sol_su,       &
                       ait_sol_bc, ait_sol_om,      &
                       n_acc_sol, acc_sol_su,       &
                       acc_sol_bc, acc_sol_om,      &
                       acc_sol_ss,                  &
                       n_cor_sol, cor_sol_su,       &
                       cor_sol_bc, cor_sol_om,      &
                       cor_sol_ss,                  &
                       n_ait_ins, ait_ins_bc,       &
                       ait_ins_om,                  &
                       n_acc_ins, acc_ins_du,       &
                       n_cor_ins, cor_ins_du,       &
                       ndf_wth, undf_wth, map_wth,  &
                       ndf_w3,  undf_w3,  map_w3,   &
                       ndf_2d,  undf_2d,  map_2d    )

    use constants_mod,              only: r_def, i_def, r_um, i_um
    use casim_diagnostics_mod,      only: ls_graup_3d_flag

    !---------------------------------------
    ! UM modules
    !---------------------------------------

    use timestep_mod,               only: timestep, recip_timestep

    use atm_fields_bounds_mod,      only: pdims

    use nlsizes_namelist_mod,       only: tr_ukca
    use mphys_inputs_mod,           only: casim_aerosol_option,               &
                                          casim_iopt_act, fixed_number
    use aerosol_extract_convert_mod, only: aerosol_extract_convert
    use casim_ukca_tracer_mod,      only: casim_ukca_tracer_column

    use planet_constants_mod,       only: p_zero, kappa, planet_radius, lcrcp
    use water_constants_mod,        only: tm

    use micro_main,                 only: shipway_microphysics
    use casim_switches,             only: its, ite, jts, jte, kts, kte, &
                                          ils, ile, jls, jle,           &
                                          l_ukca_aerosol
    use generic_diagnostic_variables,                                  &
                                    only: allocate_diagnostic_space,   &
                                          deallocate_diagnostic_space, &
                                          casdiags
    use number_droplet_mod,         only: min_cdnc_sea_ice
    use mphys_air_density_mod,      only: mphys_air_density
    use mphys_radar_mod,            only: ref_lim
    use mphys_diags_mod,            only: l_praut_diag, l_pracw_diag, &
                                          l_piacw_diag, l_psacw_diag
    use variable_precision,         only: wp
    use thresholds,                 only: ql_tidy, qi_tidy, cfliq_small

    ! Needed for the PC2 cloud fraction response to the CASIM increments
    use cderived_mod,               only: delta_lambda, delta_phi
    use cloud_inputs_mod,           only: i_cld_vn, cff_spread_rate
    use pc2_constants_mod,          only: i_cld_pc2
    use qsat_mod,                   only: qsat_mix

    implicit none

    ! Arguments
    integer(kind=i_def), intent(in) :: nlayers
    integer(kind=i_def), intent(in) :: ndf_wth,  ndf_w3,  ndf_2d
    integer(kind=i_def), intent(in) :: undf_wth, undf_w3, undf_2d

    real(kind=r_def), intent(in),  dimension(undf_wth) :: mv_wth
    real(kind=r_def), intent(in),  dimension(undf_wth) :: ml_wth
    real(kind=r_def), intent(in),  dimension(undf_wth) :: mi_wth
    real(kind=r_def), intent(in),  dimension(undf_wth) :: mr_wth
    real(kind=r_def), intent(in),  dimension(undf_wth) :: mg_wth
    real(kind=r_def), intent(in),  dimension(undf_wth) :: ms_wth
    real(kind=r_def), intent(in),  dimension(undf_wth) :: cfl_wth
    real(kind=r_def), intent(in),  dimension(undf_wth) :: cff_wth
    real(kind=r_def), intent(in),  dimension(undf_wth) :: bcf_wth
    real(kind=r_def), intent(in),  dimension(undf_wth) :: w_phys
    real(kind=r_def), intent(in),  dimension(undf_wth) :: theta_in_wth
    real(kind=r_def), intent(in),  dimension(undf_wth) :: exner_in_wth
    real(kind=r_def), intent(in),  dimension(undf_wth) :: height_wth
    real(kind=r_def), intent(in),  dimension(undf_w3)  :: wetrho_in_w3
    real(kind=r_def), intent(in),  dimension(undf_w3)  :: dry_rho_in_w3
    real(kind=r_def), intent(in),  dimension(undf_w3)  :: u_in_w3
    real(kind=r_def), intent(in),  dimension(undf_w3)  :: v_in_w3
    real(kind=r_def), intent(in),  dimension(undf_w3)  :: height_w3
    real(kind=r_def), intent(in),  dimension(undf_wth) :: dry_rho_in_wth
    real(kind=r_def), intent(in),  dimension(undf_wth) :: n_ait_sol
    real(kind=r_def), intent(in),  dimension(undf_wth) :: ait_sol_su
    real(kind=r_def), intent(in),  dimension(undf_wth) :: ait_sol_bc
    real(kind=r_def), intent(in),  dimension(undf_wth) :: ait_sol_om
    real(kind=r_def), intent(in),  dimension(undf_wth) :: n_acc_sol
    real(kind=r_def), intent(in),  dimension(undf_wth) :: acc_sol_su
    real(kind=r_def), intent(in),  dimension(undf_wth) :: acc_sol_bc
    real(kind=r_def), intent(in),  dimension(undf_wth) :: acc_sol_om
    real(kind=r_def), intent(in),  dimension(undf_wth) :: acc_sol_ss
    real(kind=r_def), intent(in),  dimension(undf_wth) :: n_cor_sol
    real(kind=r_def), intent(in),  dimension(undf_wth) :: cor_sol_su
    real(kind=r_def), intent(in),  dimension(undf_wth) :: cor_sol_bc
    real(kind=r_def), intent(in),  dimension(undf_wth) :: cor_sol_om
    real(kind=r_def), intent(in),  dimension(undf_wth) :: cor_sol_ss
    real(kind=r_def), intent(in),  dimension(undf_wth) :: n_ait_ins
    real(kind=r_def), intent(in),  dimension(undf_wth) :: ait_ins_bc
    real(kind=r_def), intent(in),  dimension(undf_wth) :: ait_ins_om
    real(kind=r_def), intent(in),  dimension(undf_wth) :: n_acc_ins
    real(kind=r_def), intent(in),  dimension(undf_wth) :: acc_ins_du
    real(kind=r_def), intent(in),  dimension(undf_wth) :: n_cor_ins
    real(kind=r_def), intent(in),  dimension(undf_wth) :: cor_ins_du

    real(kind=r_def), intent(inout), dimension(undf_wth) :: nl_mphys
    real(kind=r_def), intent(inout), dimension(undf_wth) :: nr_mphys
    real(kind=r_def), intent(inout), dimension(undf_wth) :: ni_mphys
    real(kind=r_def), intent(inout), dimension(undf_wth) :: ns_mphys
    real(kind=r_def), intent(inout), dimension(undf_wth) :: ng_mphys
    real(kind=r_def), intent(inout), dimension(undf_wth) :: dmv_wth
    real(kind=r_def), intent(inout), dimension(undf_wth) :: dml_wth
    real(kind=r_def), intent(inout), dimension(undf_wth) :: dmi_wth
    real(kind=r_def), intent(inout), dimension(undf_wth) :: dmr_wth
    real(kind=r_def), intent(inout), dimension(undf_wth) :: dmg_wth
    real(kind=r_def), intent(inout), dimension(undf_wth) :: dms_wth
    real(kind=r_def), intent(inout), dimension(undf_wth) :: dcfl_wth
    real(kind=r_def), intent(inout), dimension(undf_wth) :: dcff_wth
    real(kind=r_def), intent(inout), dimension(undf_wth) :: dbcf_wth
    real(kind=r_def), intent(inout), dimension(undf_2d)  :: ls_rain_2d
    real(kind=r_def), intent(inout), dimension(undf_2d)  :: ls_snow_2d
    real(kind=r_def), intent(inout), dimension(undf_2d)  :: ls_graup_2d
    real(kind=r_def), intent(inout), dimension(undf_2d)  :: lsca_2d
    real(kind=r_def), intent(inout), dimension(undf_wth) :: theta_inc
    real(kind=r_def), intent(inout), dimension(undf_wth) :: cloud_drop_no_conc
    real(kind=r_def), intent(inout), dimension(undf_wth) :: murk

    real(kind=r_def), intent(inout), dimension(undf_wth) :: ls_rain_3d
    real(kind=r_def), intent(inout), dimension(undf_wth) :: ls_snow_3d
    real(kind=r_def), intent(inout), dimension(undf_wth) :: autoconv
    real(kind=r_def), intent(inout), dimension(undf_wth) :: accretion
    real(kind=r_def), intent(inout), dimension(undf_wth) :: rim_cry
    real(kind=r_def), intent(inout), dimension(undf_wth) :: rim_agg

    real(kind=r_def), pointer, intent(inout) :: refl_tot(:)
    real(kind=r_def), pointer, intent(inout) :: refl_1km(:)

    real(kind=r_def), pointer, intent(inout) :: superc_liq(:)
    real(kind=r_def), pointer, intent(inout) :: superc_rain(:)
    real(kind=r_def), pointer, intent(inout) :: ls_graup_3d(:)
    real(kind=r_def), pointer, intent(inout) :: conv_ppn_frac(:)

    integer(kind=i_def), intent(in), dimension(ndf_wth) :: map_wth
    integer(kind=i_def), intent(in), dimension(ndf_w3)  :: map_w3
    integer(kind=i_def), intent(in), dimension(ndf_2d)  :: map_2d

    ! Local variables for the kernel
    real(r_def) :: dqw

    real(wp), dimension(nlayers,1,1) ::                                        &
         qv_casim, qc_casim, qr_casim, nc_casim, nr_casim,                     &
         m3r_casim, qi_casim, qs_casim, qg_casim, ni_casim,                    &
         ns_casim, ng_casim, m3s_casim, m3g_casim,                             &
         th_casim,                                                             &
         aitken_sol_mass, aitken_sol_number, accum_sol_mass,                   &
         accum_sol_number, coarse_sol_mass, coarse_sol_number,                 &
         act_sol_liq_casim, act_sol_rain_casim, coarse_dust_mass,              &
         coarse_dust_number, act_insol_ice_casim,                              &
         act_sol_ice_casim, act_insol_liq_casim, accum_dust_mass,              &
         accum_dust_number, act_sol_number_casim,                              &
         act_insol_number_casim, aitken_sol_bk, accum_sol_bk,                  &
         coarse_sol_bk, pii_casim, p_casim,                                    &
         rho_casim, w_casim, tke_casim,                                        &
         dz_casim,                                                             &
         cfliq_casim, cfice_casim, cfsnow_casim,                               &
         cfrain_casim, cfgr_casim,                                             &
         dqv_casim, dqc_casim,  dqr_casim, dnc_casim,                          &
         dnr_casim, dm3r_casim, dqi_casim, dqs_casim,                          &
         dqg_casim, dni_casim, dns_casim,  dng_casim,                          &
         dm3s_casim, dm3g_casim, dth_casim,                                    &
         daitken_sol_mass, daitken_sol_number,                                 &
         daccum_sol_mass, daccum_sol_number,                                   &
         dcoarse_sol_mass, dcoarse_sol_number,                                 &
         dact_sol_liq_casim,   dact_sol_rain_casim,                            &
         dcoarse_dust_mass,    dcoarse_dust_number,                            &
         dact_insol_ice_casim, dact_sol_ice_casim,                             &
         dact_insol_liq_casim, daccum_dust_mass,                               &
         daccum_dust_number,   dact_sol_number_casim,                          &
         dact_insol_number_casim


    ! Local variables for the kernel
    real(r_um), parameter :: alt_1km = 1000.0_r_um ! metres

    real(r_um) :: t_work ! Local working temperature
    real(r_um) :: rrain, rsnow
    ! Scavenging rates, given in units of hr/mm
    real(r_um), parameter :: krain=2.0e-5_r_um, ksnow=2.0e-5_r_um

    logical :: l_refl_tot, l_refl_1km

    real(r_um), dimension(1,1,nlayers) ::                     &
         q_work, qcl_work, qcf_work, qrain_work, qcf2_work, qgraup_work,       &
         deltaz, rhodz_dry, rhodz_moist, rho_r2, dry_rho, r_rho_levels
    real(r_um), dimension(1,1,0:nlayers) :: r_theta_levels

    ! Pressure and temperature on theta levels, shaped as the UM aerosol
    ! extraction routine expects them
    real(r_um), dimension(1,1,0:nlayers) :: p_layer_centres
    real(r_um), dimension(1,1,nlayers)   :: t_layer_centres

    ! UKCA tracer array holding the GLOMAP modes for this column
    real(r_um), allocatable :: tracer_ukca(:,:,:,:)

    integer(i_um) :: k

    logical :: supercooled_layer(nlayers)

    !-------------------------------------------------------------------------
    ! PC2 cloud fraction response to the CASIM increments
    !-------------------------------------------------------------------------
    ! Use the PC2 shear method to generate an ice cloud fraction increment
    ! (the same increment code as in lsp_fall).
    logical, parameter :: l_use_pc2_iceshear = .true.
    ! Use Wood and Field (2000, JAS) to provide an initial increment to the ice
    ! cloud fraction if the current fraction is zero but ice or snow is present.
    logical, parameter :: l_use_wf2000_inc = .true.
    ! Take the ice cloud fraction back down again where CASIM has sublimated
    ! ice or snow (the same response lsp_deposition makes in Wilson-Ballard).
    logical, parameter :: l_use_pc2_icesub = .true.
    ! Take the ice cloud fraction down where CASIM has melted ice or snow (the
    ! same response lsp_melting makes in Wilson-Ballard).
    logical, parameter :: l_use_pc2_icemelt = .true.
    ! Take the ice that CASIM deposits within the liquid cloud from the liquid
    ! rather than the vapour, and shrink the liquid cloud fraction to match
    ! (the Bergeron-Findeisen response lsp_deposition makes in Wilson-Ballard).
    logical, parameter :: l_use_pc2_bergeron = .true.
    ! Turn the liquid cloud fraction over to ice cloud where CASIM has frozen
    ! the liquid homogeneously (the response lsp_nucleation makes in
    ! Wilson-Ballard).
    logical, parameter :: l_use_pc2_homfrz = .true.

    ! Relative humidity limits for the Wood and Field cloud fraction: the upper
    ! limit is the point at which the cloud fraction reaches one, the lower is
    ! the onset of cloud fraction formation.
    real(r_def), parameter :: rh_cfrac_upper = 1.15_r_def
    real(r_def), parameter :: rh_cfrac_lower = 0.95_r_def
    real(r_def), parameter :: rcp_rhcfrac_upper_lower =                        &
                                  1.0_r_def / (rh_cfrac_upper - rh_cfrac_lower)

    ! The horizontal grid is quasi-uniform, so the metric term that the UM
    ! applies when converting a grid spacing in radians to a length is one.
    real(r_def), parameter :: fv_cos_theta_latitude = 1.0_r_def

    real(r_def) :: mwfv          ! Mass weighted fallspeed from the level above
    real(r_def) :: ice_above     ! Frozen water content of the level above
    real(r_def) :: frac_dep      ! Fraction of the layer depth fallen through
    real(r_def) :: overhang      ! Ice cloud overhang between levels
    real(r_def) :: dudz, dvdz    ! Wind differences across the layer
    real(r_def) :: shear         ! Magnitude of the vertical wind shear
    real(r_def) :: horiz_scale   ! Horizontal grid box scale
    real(r_def) :: lateral_disp  ! Lateral displacement of the falling ice
    real(r_def) :: cff_perimeter ! Perimeter of the ice cloud edge
    real(r_def) :: deltacff      ! Change in ice cloud fraction
    real(r_def) :: deltacf       ! Change in bulk cloud fraction
    real(r_def) :: dqi_sub       ! Frozen water sublimated over the timestep
    real(r_def) :: ice_presub    ! Frozen water content before sublimating
    real(r_def) :: dqi_melt      ! Frozen water melted over the timestep
    real(r_def) :: ice_premelt   ! Frozen water content before melting
    real(r_def) :: dqi_dep       ! Frozen water deposited over the timestep
    real(r_def) :: dqil          ! Liquid taken by the deposition
    real(r_def) :: qcl_now       ! Liquid water content after CASIM
    real(r_def) :: liq_mix       ! Liquid water in the mixed phase region
    real(r_def) :: area_mix      ! Area holding both liquid and ice cloud
    real(r_def) :: cfl_temp      ! Estimate of the liquid cloud fraction
    real(r_def) :: dq_hom        ! Liquid frozen homogeneously over the timestep
    real(r_def) :: frac_frozen   ! Share of the liquid cloud frozen
    real(r_def) :: x_cff         ! Frozen plus vapour content over saturation
    real(r_def) :: qsi           ! Saturation mixing ratio with respect to ice
    real(r_def) :: t_pc2         ! Temperature after the CASIM increments

    real(r_def) :: cff_new       ! Ice cloud fraction made by Wood and Field
    real(r_def) :: cff_now       ! Ice cloud fraction with increments so far
    real(r_def) :: cfl_now       ! Liquid cloud fraction with increments so far
    real(r_def) :: cf_now        ! Bulk cloud fraction with increments so far

    logical :: l_pc2_response   ! PC2 is the active cloud scheme

    !-------------------------------------------------------------------------
    ! End of Declarations
    !-------------------------------------------------------------------------

    l_pc2_response = ( i_cld_vn == i_cld_pc2 )

    ! Configure optional diagnostics
    casdiags % l_graupfall_3d = ls_graup_3d_flag

    ! Set CDNC for radiation here as we need the start of timestep value.
    ! The mechanistic activation options always work the cloud number out from
    ! the aerosol, so the in-cloud number for radiation comes from CASIM too.
    if (casim_iopt_act > fixed_number .or.                                    &
        casim_cdnc_opt == casim_cdnc_opt_fixed) then
      do k = 0, nlayers
        if (cfl_wth(map_wth(1) + k) > 0.001_r_def) then
          cloud_drop_no_conc(map_wth(1) + k) = max(nl_mphys(map_wth(1) + k) * &
                                              dry_rho_in_wth(map_wth(1) + k)/ &
                                                   cfl_wth(map_wth(1) + k),   &
                                                   min_cdnc_sea_ice)
        else
          cloud_drop_no_conc(map_wth(1) + k) = min_cdnc_sea_ice
        end if
      end do
    else if (casim_cdnc_opt == casim_cdnc_opt_external) then
      ! If we are getting the drop number from Glomap-clim or UKCA, then
      ! set the Casim drop number from this here. Ideally this would be done
      ! in casim_activate_kernel, but Glomap-clim and UKCA are both called
      ! after that has happened, hence why it needs to happen here.
      do k = 1, nlayers
        if (ml_wth(map_wth(1) + k) > ql_tidy) then
          nl_mphys( map_wth(1) + k) = cloud_drop_no_conc(map_wth(1) + k)  &
                                      * cfl_wth(map_wth(1) + k)           &
                                      / dry_rho_in_wth(map_wth(1) + k)
        else
          nl_mphys( map_wth(1) + k) = 0.0_r_def
        end if
      end do
    end if

    !-----------------------------------------------------------------------
    ! Initialisation of non-prognostic variables and arrays
    !-----------------------------------------------------------------------
    r_theta_levels(1,1,0) = height_wth(map_wth(1))+planet_radius
    do k = 1, nlayers
      ! height of levels from centre of planet
      r_rho_levels(1,1,k)   = height_w3(map_w3(1) + k-1) + planet_radius
      r_theta_levels(1,1,k) = height_wth(map_wth(1) + k) + planet_radius

      rho_r2(1,1,k)  = wetrho_in_w3(map_w3(1) + k-1) *                     &
                            ( r_rho_levels(1,1,k)**2 )
      dry_rho(1,1,k) = dry_rho_in_w3(map_w3(1) + k-1)
      ! Compulsory moist prognostics
      q_work(1,1,k)    = mv_wth(map_wth(1) + k)
      qcl_work(1,1,k)  = ml_wth(map_wth(1) + k)
      qcf_work(1,1,k)  = ms_wth(map_wth(1) + k)
      qcf2_work(1,1,k) = mi_wth(map_wth(1) + k)
      qrain_work(1,1,k) = mr_wth(map_wth(1) + k)
      qgraup_work(1,1,k) = mg_wth(map_wth(1) + k)
    end do     ! k

    ! calculate air density rhodz
    call mphys_air_density( r_theta_levels, r_rho_levels,                      &
                            dry_rho, rho_r2, pdims,                            &
                        q_work, qcl_work, qcf_work, qcf2_work,                 &
                        qrain_work, qgraup_work,                               &
                        rhodz_dry, rhodz_moist, deltaz )

    do k = 1, nlayers
      qv_casim(k,1,1) = mv_wth(map_wth(1) + k)
      qc_casim(k,1,1) = ml_wth(map_wth(1) + k)
      qr_casim(k,1,1) = mr_wth(map_wth(1) + k)
      nc_casim(k,1,1) = nl_mphys(map_wth(1) + k)
      nr_casim(k,1,1) = nr_mphys(map_wth(1) + k)
      m3r_casim(k,1,1) = 0.0_wp
      qi_casim(k,1,1) = mi_wth(map_wth(1) + k)
      qs_casim(k,1,1) = ms_wth(map_wth(1) + k)
      qg_casim(k,1,1) = mg_wth(map_wth(1) + k)
      ni_casim(k,1,1) = ni_mphys(map_wth(1) + k)
      ns_casim(k,1,1) = ns_mphys(map_wth(1) + k)
      ng_casim(k,1,1) = ng_mphys(map_wth(1) + k)
      m3s_casim(k,1,1) = 0.0_wp
      m3g_casim(k,1,1) = 0.0_wp
      th_casim(k,1,1) = theta_in_wth(map_wth(1) + k)
      aitken_sol_mass(k,1,1) = 0.0_wp
      aitken_sol_number(k,1,1) = 0.0_wp
      accum_sol_mass(k,1,1) =  0.0_wp
      accum_sol_number(k,1,1) = 0.0_wp
      coarse_sol_mass(k,1,1) = 0.0_wp
      coarse_sol_number(k,1,1) =  0.0_wp
      act_sol_liq_casim(k,1,1) = 0.0_wp
      act_sol_rain_casim(k,1,1) = 0.0_wp
      coarse_dust_mass(k,1,1) =  0.0_wp
      coarse_dust_number(k,1,1) = 0.0_wp
      act_insol_ice_casim(k,1,1) = 0.0_wp
      act_sol_ice_casim(k,1,1) = 0.0_wp
      act_insol_liq_casim(k,1,1) = 0.0_wp
      accum_dust_mass(k,1,1) =  0.0_wp
      accum_dust_number(k,1,1) =  0.0_wp
      act_sol_number_casim(k,1,1) =   0.0_wp
      act_insol_number_casim(k,1,1) = 0.0_wp
      aitken_sol_bk(k,1,1) = 0.0_wp
      accum_sol_bk(k,1,1) =   0.0_wp
      coarse_sol_bk(k,1,1) = 0.0_wp
      pii_casim(k,1,1) = exner_in_wth(map_wth(1) + k)
      p_casim(k,1,1) = p_zero*(exner_in_wth(map_wth(1) + k))               &
                                          **(1.0_wp/kappa)
      dz_casim(k,1,1)  = deltaz(1,1,k)
      rho_casim(k,1,1) = rhodz_dry(1,1,k) / dz_casim(k,1,1)
      w_casim(k,1,1) = w_phys(map_wth(1) + k)
      tke_casim(k,1,1) = 0.1_wp
      cfliq_casim(k,1,1) = cfl_wth(map_wth(1) + k)
      cfsnow_casim(k,1,1) = cff_wth(map_wth(1) + k)
      cfice_casim(k,1,1) = cfsnow_casim(k,1,1)

      dqv_casim(k,1,1) = 0.0_wp
      dqc_casim(k,1,1) = 0.0_wp
      dqr_casim(k,1,1) = 0.0_wp
      dnc_casim(k,1,1)  = 0.0_wp
      dnr_casim(k,1,1)  = 0.0_wp
      dm3r_casim(k,1,1) = 0.0_wp
      dqi_casim(k,1,1) = 0.0_wp
      dqs_casim(k,1,1) = 0.0_wp
      dqg_casim(k,1,1)  = 0.0_wp
      dni_casim(k,1,1) = 0.0_wp
      dns_casim(k,1,1)  = 0.0_wp
      dng_casim(k,1,1)  = 0.0_wp
      dm3s_casim(k,1,1) = 0.0_wp
      dm3g_casim(k,1,1) = 0.0_wp
      dth_casim(k,1,1) = 0.0_wp
      daitken_sol_mass(k,1,1) = 0.0_wp
      daitken_sol_number(k,1,1) = 0.0_wp
      daccum_sol_mass(k,1,1) = 0.0_wp
      daccum_sol_number(k,1,1) = 0.0_wp
      dcoarse_sol_mass(k,1,1) = 0.0_wp
      dcoarse_sol_number(k,1,1) = 0.0_wp
      dact_sol_liq_casim(k,1,1) = 0.0_wp
      dact_sol_rain_casim(k,1,1) = 0.0_wp
      dcoarse_dust_mass(k,1,1) = 0.0_wp
      dcoarse_dust_number(k,1,1) = 0.0_wp
      dact_insol_ice_casim(k,1,1) = 0.0_wp
      dact_sol_ice_casim(k,1,1) = 0.0_wp
      dact_insol_liq_casim(k,1,1) = 0.0_wp
      daccum_dust_mass(k,1,1) = 0.0_wp
      daccum_dust_number(k,1,1) = 0.0_wp
      dact_sol_number_casim(k,1,1) = 0.0_wp
      dact_insol_number_casim(k,1,1) = 0.0_wp
    end do     ! k

    !-----------------------------------------------------------------------
    ! Overwrite the zeroed aerosol above with the GLOMAP modal aerosol
    !-----------------------------------------------------------------------
    if ( l_ukca_aerosol .and. casim_aerosol_option > 0 ) then

      allocate( tracer_ukca(1,1,0:nlayers,tr_ukca) )

      call casim_ukca_tracer_column( nlayers, undf_wth, map_wth(1),            &
                                     n_ait_sol, ait_sol_su, ait_sol_bc,        &
                                     ait_sol_om,                               &
                                     n_acc_sol, acc_sol_su, acc_sol_bc,        &
                                     acc_sol_om, acc_sol_ss,                   &
                                     n_cor_sol, cor_sol_su, cor_sol_bc,        &
                                     cor_sol_om, cor_sol_ss,                   &
                                     n_ait_ins, ait_ins_bc, ait_ins_om,        &
                                     n_acc_ins, acc_ins_du,                    &
                                     n_cor_ins, cor_ins_du,                    &
                                     tracer_ukca )

      do k = 0, nlayers
        p_layer_centres(1,1,k) = p_zero *                                      &
                          ( exner_in_wth(map_wth(1) + k) )**(1.0_r_um / kappa)
      end do

      do k = 1, nlayers
        t_layer_centres(1,1,k) = exner_in_wth(map_wth(1) + k) *                &
                                 theta_in_wth(map_wth(1) + k)
      end do

      call aerosol_extract_convert( p_layer_centres, t_layer_centres,          &
                                    rho_casim, tracer_ukca,                    &
                                    aitken_sol_mass, aitken_sol_number,        &
                                    accum_sol_mass,  accum_sol_number,         &
                                    coarse_sol_mass, coarse_sol_number,        &
                                    accum_dust_mass, accum_dust_number,        &
                                    coarse_dust_mass, coarse_dust_number,      &
                                    aitken_sol_bk, accum_sol_bk,               &
                                    coarse_sol_bk )

      deallocate( tracer_ukca )

    end if

    cfrain_casim(nlayers,:,:)=0.0_wp
    cfgr_casim(nlayers,:,:)=0.0_wp
    do k =  nlayers-1, 1, -1
      !make cfrain the max of cfl in column
      cfrain_casim(k,1,1)=max(cfrain_casim(k+1,1,1),cfliq_casim(k,1,1),cfsnow_casim(k,1,1))
      !make graupel fraction
      cfgr_casim(k,1,1)=cfrain_casim(k,1,1)
    end do

    ! Set up diagnostic flags for CASIM
    l_refl_tot = .not. associated(refl_tot, empty_real_data)
    l_refl_1km = .not. associated(refl_1km, empty_real_data)

    if (l_refl_tot .or. l_refl_1km) casdiags % l_radar = .true.

    ! UKCA fields
    casdiags % l_praut = l_praut_diag
    casdiags % l_pracw = l_pracw_diag
    casdiags % l_piacw = l_piacw_diag
    casdiags % l_psacw = l_psacw_diag

    ! The cloud fraction response below needs the rates at which CASIM
    ! sublimates, melts and deposits onto ice and snow, and freezes liquid.
    casdiags % l_pisub = l_pc2_response
    casdiags % l_pssub = l_pc2_response
    casdiags % l_pimlt = l_pc2_response
    casdiags % l_psmlt = l_pc2_response
    casdiags % l_pidep = l_pc2_response
    casdiags % l_psdep = l_pc2_response
    casdiags % l_phomc = l_pc2_response
    casdiags % l_snowonly_3d = l_pc2_response

    call allocate_diagnostic_space(its, ite, jts, jte, kts, kte)

    ! --------------------------------------------------------------------------
    ! this is the call to the CASIM microphysics
    ! Returns microphysical process rates
    ! --------------------------------------------------------------------------
    CALL shipway_microphysics( its, ite, jts, jte, kts, kte,  timestep,       &
                            qv_casim, qc_casim, qr_casim, nc_casim, nr_casim, &
                            m3r_casim, qi_casim, qs_casim, qg_casim, ni_casim,&
                            ns_casim, ng_casim, m3s_casim, m3g_casim,         &
                            th_casim,                                         &
                            aitken_sol_mass, aitken_sol_number,               &
                            accum_sol_mass,                                   &
                            accum_sol_number, coarse_sol_mass,                &
                            coarse_sol_number,                                &
                            act_sol_liq_casim, act_sol_rain_casim,            &
                            coarse_dust_mass,                                 &
                            coarse_dust_number, act_insol_ice_casim,          &
                            act_sol_ice_casim, act_insol_liq_casim,           &
                            accum_dust_mass,                                  &
                            accum_dust_number, act_sol_number_casim,          &
                            act_insol_number_casim, aitken_sol_bk,            &
                            accum_sol_bk,                                     &
                            coarse_sol_bk, pii_casim, p_casim,                &
                            rho_casim, w_casim, tke_casim,                    &
                            dz_casim,                                         &
                            cfliq_casim, cfice_casim, cfsnow_casim,           &
                            cfrain_casim, cfgr_casim,                         &
    !!                input variables above  || in/out variables below
                            dqv_casim, dqc_casim,  dqr_casim, dnc_casim,      &
                            dnr_casim, dm3r_casim, dqi_casim, dqs_casim,      &
                            dqg_casim, dni_casim, dns_casim,  dng_casim,      &
                            dm3s_casim, dm3g_casim, dth_casim,                &
                            daitken_sol_mass, daitken_sol_number,             &
                            daccum_sol_mass, daccum_sol_number,               &
                            dcoarse_sol_mass, dcoarse_sol_number,             &
                            dact_sol_liq_casim, dact_sol_rain_casim,          &
                            dcoarse_dust_mass,    dcoarse_dust_number,        &
                            dact_insol_ice_casim, dact_sol_ice_casim,         &
                            dact_insol_liq_casim, daccum_dust_mass,           &
                            daccum_dust_number,   dact_sol_number_casim,      &
                            dact_insol_number_casim,                          &
                            ils, ile,  jls, jle )

    ! Update murk for scavenging washout
    if (murk_prognostic) then
      ! Calculate scavenging rate in units of s/mm, to multiply by
      ! precip rate (mm/s)
      rrain = krain * timestep * 3600.0_r_um
      rsnow = ksnow * timestep * 3600.0_r_um
      do k = 1, nlayers
        murk(map_wth(1)+k) = murk(map_wth(1)+k) / &
             (1.0_r_um + rrain * casdiags%rainfall_3d(1,1,k) + &
                         rsnow * casdiags%snowfall_3d(1,1,k) )
      end do
      murk(map_wth(1)) = murk(map_wth(1)+1)
    end if

    ! CASIM Update theta and compulsory prognostic variables
    do k = 1, nlayers
      theta_inc(map_wth(1) + k) = dth_casim(k,1,1)
      dmv_wth(map_wth(1) + k ) = dqv_casim(k,1,1)
      dml_wth(map_wth(1) + k ) = dqc_casim(k,1,1)
      dmi_wth(map_wth(1) + k ) = dqi_casim(k,1,1)
      dms_wth(map_wth(1) + k ) = dqs_casim(k,1,1)
      dmr_wth( map_wth(1) + k) = dqr_casim(k,1,1)
      dmg_wth( map_wth(1) + k) = dqg_casim(k,1,1)
      nl_mphys( map_wth(1) + k) = nc_casim(k,1,1) +dnc_casim(k,1,1)
      nr_mphys( map_wth(1) + k) = nr_casim(k,1,1) +dnr_casim(k,1,1)
      ni_mphys( map_wth(1) + k) = ni_casim(k,1,1) +dni_casim(k,1,1)
      ns_mphys( map_wth(1) + k) = ns_casim(k,1,1) +dns_casim(k,1,1)
      ng_mphys( map_wth(1) + k) = ng_casim(k,1,1) +dng_casim(k,1,1)
    end do ! k (nlayers)

    ! Increment level 0 the same as level 1
    !  (as done in the UM)
    theta_inc(map_wth(1) + 0) = theta_inc(map_wth(1) + 1)
    dmv_wth(map_wth(1) + 0 ) = dmv_wth(map_wth(1) + 1 )
    dml_wth(map_wth(1) + 0 ) = dml_wth(map_wth(1) + 1 )
    dmi_wth(map_wth(1) + 0 ) = dmi_wth(map_wth(1) + 1 )
    dms_wth(map_wth(1) + 0 ) = dms_wth(map_wth(1) + 1 )
    dmr_wth( map_wth(1) + 0) = dmr_wth( map_wth(1) + 1)
    dmg_wth( map_wth(1) + 0) = dmg_wth( map_wth(1) + 1)
    nl_mphys( map_wth(1) + 0) = nl_mphys( map_wth(1) + 1)
    nr_mphys( map_wth(1) + 0) = nr_mphys( map_wth(1) + 1)
    ni_mphys( map_wth(1) + 0) = ni_mphys( map_wth(1) + 1)
    ns_mphys( map_wth(1) + 0) = ns_mphys( map_wth(1) + 1)
    ng_mphys( map_wth(1) + 0) = ng_mphys( map_wth(1) + 1)

    !-------------------------------------------------------------------------
    ! Calculation of increments to the PC2 cloud scheme
    !-------------------------------------------------------------------------
    ! Note that the UM species qcf, qcf2 and qgraup map onto the LFRic snow,
    ! ice and graupel mixing ratios respectively.
    if (l_pc2_response) then

      !---------------------------------------------------------------------
      ! Increment ice cloud fractions
      !---------------------------------------------------------------------
      if (l_use_pc2_iceshear) then
        ! use the same method as in lsp_fall to compute an
        ! ice cloud fraction increment based on wind shear

        do k = nlayers-1, 1, -1  ! start 1 level below the top

          ice_above = ms_wth(map_wth(1) + k+1) + mi_wth(map_wth(1) + k+1) +    &
                      dms_wth(map_wth(1) + k+1) + dmi_wth(map_wth(1) + k+1)

          ! mwfv is fallspeed from above.
          if (ice_above > qi_tidy) then
            mwfv = casdiags % snowonly_3d(1,1,k+1) / ice_above
          else
            mwfv = 0.0_r_def
          end if
          frac_dep = mwfv * timestep / deltaz(1,1,k)

          ! Ensure frac_dep is positive and <=1
          frac_dep = min(max(frac_dep, 0.0_r_def), 1.0_r_def)

          !--------------------------------------------------------------
          ! Calculate the amount of cloud overhang between levels
          !--------------------------------------------------------------
          overhang = max(cff_wth(map_wth(1) + k+1) +  &
                         dcff_wth(map_wth(1) + k+1) - &
                         cff_wth(map_wth(1) + k),     &
                         0.0_r_def)

          ! using real shear method from lsp_fall_ice
          ! Increase the overhang depending on the vertical
          ! shear of the model wind.

          ! Magnitude of vertical shear of the horizontal wind.
          ! |dU/dz| = SQRT( dudz^2 + dvdz^2 )
          dudz = ( u_in_w3(map_w3(1) + k) - u_in_w3(map_w3(1) + k-1) )
          dvdz = ( v_in_w3(map_w3(1) + k) - v_in_w3(map_w3(1) + k-1) )
          shear = sqrt( (dudz*dudz) + (dvdz*dvdz) )

          ! The horizontal scale is taken as the square root
          ! of the area of the grid box.
          horiz_scale = sqrt (   r_theta_levels(1,1,k) * delta_lambda          &
                               * r_theta_levels(1,1,k) * delta_phi             &
                               * fv_cos_theta_latitude     )

          ! Calculate the horizontal distance (in metres) the ice
          ! has moved across
          lateral_disp = shear * timestep

          ! Convert the lateral displacement of the falling ice
          ! cloud fraction to an increase in ice cloud fraction
          ! overhang by considering the size of the grid-box.
          overhang = overhang + ( lateral_disp / horiz_scale )

          !--------------------------------------------------------------
          ! Calculate change in ice cloud fraction
          !--------------------------------------------------------------
          ! The overhanging cloud gets advected down a
          ! certain fraction of the depth of the layer. Now assume the
          ! cloud fills the whole depth of the layer and
          ! reduce the lateral extent while conserving cloud volume.
          deltacff = min(frac_dep * overhang, &
                         1.0_r_def - cff_wth(map_wth(1) + k))

          ! Augment the change in ice cloud fraction to account
          ! for the lateral spreading out of ice cloud (e.g. cirrus).
          ! This will increase CFF while keeping IWC the same.
          !
          ! Cloud can only spread out from its edges, so work out the
          ! perimeter of the cloud edge as a function of cloud fraction.
          cff_perimeter = ( 2.0_r_def * cff_wth(map_wth(1) + k) )              &
                        - ( 2.0_r_def * cff_wth(map_wth(1) + k)                &
                                      * cff_wth(map_wth(1) + k) )

          deltacff = deltacff + (cff_spread_rate * cff_perimeter * timestep)
          deltacff = min(deltacff, 1.0_r_def - cff_wth(map_wth(1) + k))

          if (cff_wth(map_wth(1) + k) < 1.0_r_def) then
            !------------------------------------------------------------
            ! Total cloud fraction will be increased, assuming minimum
            ! overlap
            !------------------------------------------------------------
            deltacf = min(deltacff, 1.0_r_def - bcf_wth(map_wth(1) + k))
          else
            deltacf = 0.0_r_def
          end if

          dcff_wth(map_wth(1) + k) = dcff_wth(map_wth(1) + k) + deltacff
          dbcf_wth(map_wth(1) + k) = dbcf_wth(map_wth(1) + k) + deltacf

        end do ! k
      end if ! l_use_pc2_iceshear

      if (l_use_pc2_icesub) then
        ! shrink the ice cloud fraction in step with the ice that CASIM has
        ! sublimated, the same response lsp_deposition makes

        do k = 1, nlayers

          ! Ice and snow lost to sublimation over the timestep.  CASIM only
          ! fills these rates in where the layer is subsaturated with respect
          ! to ice, so they are sinks, but the latent heat given up by
          ! collection can tip the calculation the other way and leave a
          ! small rate of the opposite sign behind.
          dqi_sub = ( casdiags % pisub(1,1,k)                                  &
                    + casdiags % pssub(1,1,k) ) * timestep
          dqi_sub = max( dqi_sub, 0.0_r_def )

          ! Frozen water the sublimation acted on: what CASIM has left plus
          ! what it took away.  Graupel is left out of both this and the
          ! rates above, as it is everywhere else in this response.
          ice_presub = ms_wth(map_wth(1) + k) + mi_wth(map_wth(1) + k) +       &
                       dms_wth(map_wth(1) + k) + dmi_wth(map_wth(1) + k) +     &
                       dqi_sub

          if (dqi_sub > 0.0_r_def .and. ice_presub > qi_tidy) then

            !--------------------------------------------------------------
            ! Calculate change in ice cloud fraction
            !--------------------------------------------------------------
            ! PC2 holds the ice cloud fraction proportional to the square
            ! root of the ice content, so taking dqi_sub out of ice_presub
            ! scales the fraction by the square root of the part left
            ! behind.  Written this way the fraction can only be scaled by
            ! something between zero and one, which is what the separate
            ! limits on the increment in lsp_deposition are there for.  The
            ! square root is still floored, as CASIM is free to return a
            ! frozen water content slightly below zero.
            deltacff = ( cff_wth(map_wth(1) + k) + dcff_wth(map_wth(1) + k) )  &
                     * ( sqrt( max( 1.0_r_def - dqi_sub/ice_presub,            &
                                    0.0_r_def ) ) - 1.0_r_def )

            !--------------------------------------------------------------
            ! Total cloud fraction is reduced by the same amount
            !--------------------------------------------------------------
            ! Sublimating ice sits in the part of the gridbox that holds no
            ! liquid cloud, so the bulk fraction gives up the same area, but
            ! not so much that it falls below the liquid or the remaining
            ! ice fraction.
            cfl_now = cfl_wth(map_wth(1) + k) + dcfl_wth(map_wth(1) + k)
            cf_now  = bcf_wth(map_wth(1) + k) + dbcf_wth(map_wth(1) + k)
            deltacf = min( 0.0_r_def,                                          &
                           max( deltacff,                                      &
                                cfl_now - cf_now,                              &
                                cff_wth(map_wth(1) + k)                        &
                                + dcff_wth(map_wth(1) + k) + deltacff          &
                                - cf_now ) )

            dcff_wth(map_wth(1) + k) = dcff_wth(map_wth(1) + k) + deltacff
            dbcf_wth(map_wth(1) + k) = dbcf_wth(map_wth(1) + k) + deltacf

          end if

        end do ! k
      end if ! l_use_pc2_icesub

      !---------------------------------------------------------------------
      ! Increment liquid cloud fraction
      !---------------------------------------------------------------------
      if (l_use_pc2_bergeron) then
        ! Bergeron-Findeisen, following lsp_deposition.  Where ice and liquid
        ! cloud overlap, the liquid holds the vapour at liquid saturation, so
        ! the ice grows at the expense of the liquid.  CASIM deposits onto ice
        ! from the vapour alone (its condensation is left to PC2), so the
        ! part of the deposition that falls in the mixed phase region is
        ! moved over to come from the liquid here, and the liquid cloud
        ! fraction is reduced to match.

        do k = 1, nlayers

          ! Ice and snow gained by deposition over the timestep.  Graupel is
          ! left out, as it is everywhere else in this response.
          dqi_dep = ( casdiags % pidep(1,1,k)                                  &
                    + casdiags % psdep(1,1,k) ) * timestep
          dqi_dep = max( dqi_dep, 0.0_r_def )

          ! Liquid water content after CASIM, and the area of overlap
          ! between the liquid and ice cloud CASIM deposited within
          qcl_now  = ml_wth(map_wth(1) + k) + dml_wth(map_wth(1) + k)
          cfl_now  = cfl_wth(map_wth(1) + k) + dcfl_wth(map_wth(1) + k)
          area_mix = min( cfl_wth(map_wth(1) + k), cff_wth(map_wth(1) + k),   &
                          max( cfl_wth(map_wth(1) + k)                         &
                             + cff_wth(map_wth(1) + k)                         &
                             - bcf_wth(map_wth(1) + k), 0.0_r_def ) )

          if (dqi_dep > 0.0_r_def .and. qcl_now > ql_tidy .and.                &
              cfl_now > 0.0_r_def .and. area_mix > 0.0_r_def) then

            ! Liquid water in the mixed phase region, which is the most the
            ! deposition there can take
            liq_mix = qcl_now * area_mix / cfl_now

            ! First estimate of the liquid removed is explicit.  CASIM
            ! deposits over the whole ice cloud, so the mixed phase region
            ! takes area_mix / cff of it.
            dqil = max( min( dqi_dep * area_mix / cff_wth(map_wth(1) + k),     &
                             liq_mix ), 0.0_r_def )

            ! First estimate of the liquid cloud fraction is based on this
            ! explicit estimate of liquid lost by deposition
            cfl_temp = cfl_now * sqrt( max( 1.0_r_def - dqil/qcl_now,         &
                                            0.0_r_def ) )

            ! Now form a half timestep estimate of the proportion of the
            ! depositing volume which contains liquid cloud
            cfl_temp = 0.5_r_def * max( area_mix - (cfl_now - cfl_temp),      &
                                        0.0_r_def ) / cff_wth(map_wth(1) + k) &
                     + 0.5_r_def * area_mix / cff_wth(map_wth(1) + k)

            ! Recalculate an estimate of the liquid water removed
            dqil = max( min( dqi_dep * cfl_temp, liq_mix ), 0.0_r_def )

            !--------------------------------------------------------------
            ! Move the liquid taken over to the vapour
            !--------------------------------------------------------------
            ! CASIM has already taken all of dqi_dep from the vapour and
            ! warmed by the latent heat of sublimation.  Taking dqil of it
            ! from the liquid instead returns that much to the vapour and
            ! leaves only the latent heat of freezing for it, so cools by
            ! the latent heat of condensation.  The cloud drops in the part
            ! of the liquid cloud lost go with the liquid.
            dml_wth(map_wth(1) + k) = dml_wth(map_wth(1) + k) - dqil
            dmv_wth(map_wth(1) + k) = dmv_wth(map_wth(1) + k) + dqil
            theta_inc(map_wth(1) + k) = theta_inc(map_wth(1) + k)              &
                                      - real(lcrcp, r_def) * dqil              &
                                      / exner_in_wth(map_wth(1) + k)
            nl_mphys(map_wth(1) + k) = nl_mphys(map_wth(1) + k)                &
                                     * ( 1.0_r_def - dqil/qcl_now )

            !--------------------------------------------------------------
            ! Calculate change in liquid cloud fraction
            !--------------------------------------------------------------
            ! The liquid lost was all within the ice cloud, so the bulk
            ! cloud fraction is unchanged.
            dcfl_wth(map_wth(1) + k) = dcfl_wth(map_wth(1) + k)                &
                                     + cfl_now * ( sqrt( max( 1.0_r_def       &
                                       - dqil/qcl_now, 0.0_r_def ) )          &
                                       - 1.0_r_def )

          end if

        end do ! k
      end if ! l_use_pc2_bergeron

      if (l_use_pc2_homfrz) then
        ! Homogeneous freezing, following lsp_nucleation, which freezes all
        ! the liquid below its threshold and so sets the ice cloud fraction
        ! to the bulk fraction and the liquid cloud fraction to zero.  CASIM
        ! freezes the liquid below its own threshold, but only as much as
        ! brings the temperature back up to it, so it can leave some liquid
        ! behind.  The liquid cloud fraction is therefore turned over to ice
        ! in step with the share of the liquid frozen, which comes to the
        ! same thing as lsp_nucleation once all of it has frozen.  CASIM
        ! freezes rain to graupel, which this response leaves out, so the
        ! freezing of rain in lsp_nucleation has no counterpart here.

        do k = 1, nlayers

          ! Liquid frozen homogeneously over the timestep
          dq_hom = casdiags % phomc(1,1,k) * timestep
          dq_hom = max( dq_hom, 0.0_r_def )

          ! Liquid the freezing acted on: what is left plus what was frozen
          qcl_now = max( ml_wth(map_wth(1) + k) + dml_wth(map_wth(1) + k),    &
                         0.0_r_def ) + dq_hom

          if (dq_hom > 0.0_r_def .and. qcl_now > ql_tidy) then

            !--------------------------------------------------------------
            ! Calculate the share of the liquid cloud frozen
            !--------------------------------------------------------------
            ! PC2 holds the liquid cloud fraction proportional to the square
            ! root of the liquid content.  dq_hom can be no more than
            ! qcl_now, so the share lies between zero and one, and is one
            ! where all the liquid has frozen.
            frac_frozen = 1.0_r_def - sqrt( max( 1.0_r_def - dq_hom/qcl_now,  &
                                                 0.0_r_def ) )

            cff_now = cff_wth(map_wth(1) + k) + dcff_wth(map_wth(1) + k)
            cfl_now = cfl_wth(map_wth(1) + k) + dcfl_wth(map_wth(1) + k)
            cf_now  = bcf_wth(map_wth(1) + k) + dbcf_wth(map_wth(1) + k)

            !--------------------------------------------------------------
            ! Turn the frozen liquid cloud over to ice cloud
            !--------------------------------------------------------------
            ! The part of the frozen liquid cloud that already held ice
            ! adds nothing to the ice cloud fraction, so the ice cloud
            ! fraction gains the same share of the cloud that held only
            ! liquid.  The bulk cloud fraction is unchanged.
            dcfl_wth(map_wth(1) + k) = dcfl_wth(map_wth(1) + k)                &
                                     - frac_frozen * cfl_now
            dcff_wth(map_wth(1) + k) = dcff_wth(map_wth(1) + k)                &
                                     + frac_frozen                             &
                                     * max( cf_now - cff_now, 0.0_r_def )

          end if

        end do ! k
      end if ! l_use_pc2_homfrz

      if (l_use_pc2_icemelt) then
        ! shrink the ice cloud fraction in step with the ice that CASIM has
        ! melted, the same response lsp_melting makes.  CASIM only melts
        ! above freezing and only sublimates below it, so this never acts on
        ! a level the sublimation response above has touched.

        do k = 1, nlayers

          ! Ice and snow melted into rain over the timestep.  Graupel is
          ! left out, as it is everywhere else in this response.
          dqi_melt = ( casdiags % pimlt(1,1,k)                                 &
                     + casdiags % psmlt(1,1,k) ) * timestep
          dqi_melt = max( dqi_melt, 0.0_r_def )

          ! Frozen water the melting acted on: what CASIM has left plus what
          ! it took away, with the part left floored at zero as CASIM is
          ! free to return a frozen water content slightly below it.
          ice_premelt = max( ms_wth(map_wth(1) + k) + mi_wth(map_wth(1) + k)  &
                           + dms_wth(map_wth(1) + k)                           &
                           + dmi_wth(map_wth(1) + k), 0.0_r_def ) + dqi_melt

          cff_now = cff_wth(map_wth(1) + k) + dcff_wth(map_wth(1) + k)

          if (dqi_melt > 0.0_r_def .and. ice_premelt > qi_tidy .and.           &
              cff_now > 0.0_r_def) then

            !--------------------------------------------------------------
            ! Calculate change in ice cloud fraction
            !--------------------------------------------------------------
            ! The ice cloud fraction is reduced in proportion to the mass
            ! melted.  dqi_melt can be no more than ice_premelt, so this
            ! takes away at most the whole fraction.
            deltacff = -cff_now * dqi_melt / ice_premelt

            !--------------------------------------------------------------
            ! Calculate change in total cloud fraction
            !--------------------------------------------------------------
            ! The ice cloud removed is assumed to overlap the liquid cloud
            ! randomly, so the bulk fraction only gives up the share of it
            ! that lies outside the liquid.  This keeps the bulk fraction
            ! at or above both the liquid and the remaining ice fraction.
            cfl_now = cfl_wth(map_wth(1) + k) + dcfl_wth(map_wth(1) + k)
            cf_now  = bcf_wth(map_wth(1) + k) + dbcf_wth(map_wth(1) + k)
            deltacf = deltacff * max( cf_now - cfl_now, 0.0_r_def ) / cff_now

            dcff_wth(map_wth(1) + k) = dcff_wth(map_wth(1) + k) + deltacff
            dbcf_wth(map_wth(1) + k) = dbcf_wth(map_wth(1) + k) + deltacf

          end if

        end do ! k
      end if ! l_use_pc2_icemelt

      if (l_use_wf2000_inc) then
        ! if ice cloud fraction is zero and there is
        ! ice then compute an increment

        do k = 1, nlayers

          ! Ice cloud fraction as it stands after the responses above
          cff_now = cff_wth(map_wth(1) + k) + dcff_wth(map_wth(1) + k)

          ! Work out ice increments
          if ( ms_wth(map_wth(1) + k) + mi_wth(map_wth(1) + k) +               &
               dms_wth(map_wth(1) + k) + dmi_wth(map_wth(1) + k)               &
               > qi_tidy ) then

            if (cff_now < cfliq_small) then
              ! if no ice cloud fraction then make some.
              t_pc2 = exner_in_wth(map_wth(1) + k) *                           &
                      ( theta_in_wth(map_wth(1) + k)                           &
                      + theta_inc(map_wth(1) + k) )

              ! LFRic runs with mixing ratio physics throughout
              call qsat_mix( qsi, t_pc2, real(p_casim(k,1,1), r_def) )

              x_cff = ( ms_wth(map_wth(1) + k) + mi_wth(map_wth(1) + k) +      &
                        dms_wth(map_wth(1) + k) + dmi_wth(map_wth(1) + k) +    &
                        mv_wth(map_wth(1) + k) + dmv_wth(map_wth(1) + k) ) / qsi

              if (x_cff <= rh_cfrac_lower) cff_new = 0.0_r_def
              if ((x_cff > rh_cfrac_lower) .and. (x_cff < rh_cfrac_upper))     &
                  cff_new = (x_cff - rh_cfrac_lower) * rcp_rhcfrac_upper_lower
              if (x_cff >= rh_cfrac_upper) cff_new = 1.0_r_def

              deltacff = cff_new - cff_now

              !------------------------------------------------------------
              ! Total cloud fraction changes by the same amount
              !------------------------------------------------------------
              ! The ice cloud fraction is assumed to have minimum overlap
              ! with the liquid, as in the ice shear response, so the bulk
              ! fraction goes up with it, kept between the larger of the
              ! liquid and new ice fractions and one.
              cfl_now = cfl_wth(map_wth(1) + k) + dcfl_wth(map_wth(1) + k)
              cf_now  = bcf_wth(map_wth(1) + k) + dbcf_wth(map_wth(1) + k)
              deltacf = min( 1.0_r_def,                                        &
                             max( cf_now + deltacff, cfl_now, cff_new ) )      &
                      - cf_now

              dcff_wth(map_wth(1) + k) = dcff_wth(map_wth(1) + k) + deltacff
              dbcf_wth(map_wth(1) + k) = dbcf_wth(map_wth(1) + k) + deltacf

            end if  ! no ice cloud fraction present - make some

          else if (cff_now > 0.0_r_def) then
            ! no ice left, so remove the ice cloud fraction, and take the
            ! same area off the bulk fraction without letting it fall below
            ! the liquid fraction
            cfl_now = cfl_wth(map_wth(1) + k) + dcfl_wth(map_wth(1) + k)
            cf_now  = bcf_wth(map_wth(1) + k) + dbcf_wth(map_wth(1) + k)
            deltacf = min( 0.0_r_def, max( -cff_now, cfl_now - cf_now ) )

            dcff_wth(map_wth(1) + k) = dcff_wth(map_wth(1) + k) - cff_now
            dbcf_wth(map_wth(1) + k) = dbcf_wth(map_wth(1) + k) + deltacf

          end if

        end do ! k
      end if  ! l_use_wf2000_inc

      ! Increment level 0 the same as level 1
      !  (as done for the other increments above, which the Bergeron-Findeisen
      !   response has since altered)
      theta_inc(map_wth(1) + 0) = theta_inc(map_wth(1) + 1)
      dmv_wth(map_wth(1) + 0) = dmv_wth(map_wth(1) + 1)
      dml_wth(map_wth(1) + 0) = dml_wth(map_wth(1) + 1)
      nl_mphys(map_wth(1) + 0) = nl_mphys(map_wth(1) + 1)
      dcfl_wth(map_wth(1) + 0) = dcfl_wth(map_wth(1) + 1)
      dcff_wth(map_wth(1) + 0) = dcff_wth(map_wth(1) + 1)
      dbcf_wth(map_wth(1) + 0) = dbcf_wth(map_wth(1) + 1)

    end if  ! l_pc2_response

    ! Copy ls_rain, ls_snow and ls_graup
    ls_rain_2d(map_2d(1))  = casdiags % SurfaceRainR(1,1)
    ls_snow_2d(map_2d(1))  = casdiags % SurfaceSnowR(1,1)
    ls_graup_2d(map_2d(1)) = casdiags % SurfaceGraupR(1,1)

    ! Copy 3D precipitation rate quantities
    do k = 1, nlayers
      ls_rain_3d(map_wth(1) + k)  = casdiags % rainfall_3d(1,1,k)
      ls_snow_3d(map_wth(1) + k)  = casdiags % snowfall_3d(1,1,k)
      if (ls_graup_3d_flag) then
        ls_graup_3d(map_wth(1) + k) = casdiags % graupfall_3d(1,1,k)
      end if
    end do

    ! Copy lsca_2d - like mphys_kernel_mod, use rain fraction
    ! from lowest model level
    lsca_2d(map_2d(1)) = cfrain_casim(1,1,1)

    if (l_refl_1km) then
      do k = 1, nlayers
        ! Select the first altitude above 1km (following what the UM does).
        if (height_wth(map_wth(1) + k) >= alt_1km ) then
          refl_1km(map_2d(1)) = casdiags % dbz_tot(1,1,k)
          exit
        end if
      end do
    end if

    if (l_refl_tot) then
      refl_tot(map_wth(1)) = ref_lim ! Set 0 level to -35 dBZ.
      do k = 1, nlayers
        refl_tot(map_wth(1) + k) = casdiags % dbz_tot(1,1,k)
      end do
    end if

    if (.not. associated(superc_liq, empty_real_data) .or.                     &
        .not. associated(superc_rain, empty_real_data) ) then
      do k = 1, nlayers
        t_work = exner_in_wth(map_wth(1) + k) * theta_in_wth(map_wth(1) + k)
        if (t_work < tm) then
          supercooled_layer(k) = .true.
        else
          supercooled_layer(k) = .false.
        end if
      end do

      if (.not. associated(superc_liq, empty_real_data) ) then
        do k = 1, nlayers
          if (supercooled_layer(k)) then
            superc_liq( map_wth(1) + k ) = ml_wth(map_wth(1) + k)
          else
            superc_liq( map_wth(1) + k ) = 0.0_r_um
          end if
        end do ! nlayers
      end if ! not assoc. superc_liq

      if (.not. associated(superc_rain, empty_real_data) ) then
        do k = 1, nlayers
          if (supercooled_layer(k)) then
            superc_rain( map_wth(1) + k ) = mr_wth(map_wth(1) + k)
          else
            superc_rain( map_wth(1) + k ) = 0.0_r_um
          end if
        end do ! nlayers
      end if ! not assoc. superc_rain
    end if ! not assoc. either superc species

    if (l_praut_diag) then
      do k = 1, nlayers
        autoconv(map_wth(1) + k) = casdiags%praut(1,1,k)
      end do
    end if
    if (l_pracw_diag) then
      do k = 1, nlayers
        accretion(map_wth(1) + k) = casdiags%pracw(1,1,k)
      end do
    end if
    if (l_piacw_diag) then
      do k = 1, nlayers
        rim_cry(map_wth(1) + k) = casdiags%piacw(1,1,k)
      end do
    end if
    if (l_psacw_diag) then
      do k = 1, nlayers
        rim_agg(map_wth(1) + k) = casdiags%psacw(1,1,k)
      end do
    end if

    ! Vertical integral of qw sink - written to conv_ppn_frac field for
    ! further use in comorph_kernel
    if (.not. associated(conv_ppn_frac, empty_real_data)) then
      conv_ppn_frac(map_2d(1)) = 0.0_r_def
      do k = 1, nlayers
        dqw = (dmv_wth(map_wth(1)+k)+dml_wth(map_wth(1)+k))*rhodz_dry(1,1,k)
        conv_ppn_frac(map_2d(1)) = conv_ppn_frac(map_2d(1)) + max(-dqw, 0.0_r_def)
      end do
      conv_ppn_frac(map_2d(1)) = conv_ppn_frac(map_2d(1)) * recip_timestep
    end if

    ! CASIM deallocate diagnostics
    call deallocate_diagnostic_space()
    ! (The above subroutine call sets casdiags % l_radar = .false.)

end subroutine casim_code

end module casim_kernel_mod
