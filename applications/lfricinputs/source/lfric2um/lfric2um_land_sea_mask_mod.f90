!-----------------------------------------------------------------------------
! (C) Crown copyright Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
! Some content in this file was generated or refactored with assistance from
! - Met Office Github Copilot Enterprise (Claude Opus 5.5)
!> @brief   Optional masking of land and sea fields using the UM land fraction
module lfric2um_land_sea_mask_mod

use, intrinsic :: iso_fortran_env, only: int64, real64

! LFRic modules
use log_mod, only: log_event,         &
                   log_scratch_space, &
                   LOG_LEVEL_INFO,    &
                   LOG_LEVEL_DEBUG,   &
                   LOG_LEVEL_ERROR

implicit none

private

public :: lfric2um_read_land_fraction, &
          lfric2um_apply_land_sea_mask, &
          lfric2um_write_land_sea_mask

! UM P-grid land fraction, only allocated on rank 0
! (Passing the land fraction as a module-level variable is unpleasant,
! but it is the lfricinputs way)
real(kind=real64), allocatable :: um_land_fraction(:,:)

contains

!> @brief Read the UM land fraction (stash 505) from a UM file
!> @param[in] fname UM fieldsfile/ancillary containing the land fraction
subroutine lfric2um_read_land_fraction(fname)

! lfricinputs modules
use lfricinp_check_shumlib_status_mod, only: shumlib
use lfricinp_stashmaster_mod,          only: stashcode_land_frac
use lfricinp_um_grid_mod,              only: um_grid
use lfricinp_um_parameters_mod,        only: fnamelen

! Shumlib modules
use f_shum_file_mod,  only: shum_file_type
use f_shum_field_mod, only: shum_field_type

implicit none

character(len=fnamelen), intent(in) :: fname

character(len=*), parameter :: routinename = 'lfric2um_read_land_fraction'
type(shum_file_type) :: land_frac_file
type(shum_field_type), allocatable :: land_frac_fields(:)

call log_event('Loading UM land fraction from '//trim(fname), LOG_LEVEL_INFO)
call shumlib(routinename//'::open_file', land_frac_file%open_file(fname))
call shumlib(routinename//'::read_header', land_frac_file%read_header())
call shumlib(routinename//'::find_fields_in_file',                &
             land_frac_file%find_fields_in_file(land_frac_fields, &
                                           stashcode=stashcode_land_frac))

if (.not. allocated(land_frac_fields(1)%rdata)) then
  call log_event('No data found for UM land fraction in '//trim(fname), &
                 LOG_LEVEL_ERROR)
end if
um_land_fraction = land_frac_fields(1)%rdata

call shumlib(routinename//'::close_file', land_frac_file%close_file())

if (size(um_land_fraction, 1) /= um_grid%num_p_points_x .or. &
    size(um_land_fraction, 2) /= um_grid%num_p_points_y) then
  write(log_scratch_space, '(A,4(I0,A))')                           &
       'UM land fraction shape (', size(um_land_fraction, 1), ',',  &
       size(um_land_fraction, 2), ') does not match UM P grid (',   &
       um_grid%num_p_points_x, ',', um_grid%num_p_points_y, ')'
  call log_event(log_scratch_space, LOG_LEVEL_ERROR)
end if

write(log_scratch_space, '(A,2(I0,A))') 'UM land fraction has ',       &
     count(um_land_fraction > 0.0_real64), ' points with some land and ', &
     count(um_land_fraction < 1.0_real64), ' points with some sea'
call log_event(log_scratch_space, LOG_LEVEL_INFO)

end subroutine lfric2um_read_land_fraction

!> @brief Set points with no land in land-compressed fields, and points
!>        with no sea in sea-only fields, to missing data
!> @param[in]     stashcode Stashcode of the field
!> @param[in,out] field     Regridded field on the UM P grid
subroutine lfric2um_apply_land_sea_mask(stashcode, field)

! lfricinputs modules
use lfricinp_stashmaster_mod,   only: get_stashmaster_item, grid, &
                                      land_compressed,            &
                                      p_points_values_over_sea
use lfricinp_um_parameters_mod, only: um_rmdi

implicit none

integer(kind=int64), intent(in)   :: stashcode
real(kind=real64),   intent(in out) :: field(:,:)

! If there is no land fraction, just return
if (.not. allocated(um_land_fraction)) return

! Having an explicit loop would be more OpenMP friendly, but as we don't
! use OpenMP in lfricinputs, this is probably the most efficient method
select case (get_stashmaster_item(stashcode, grid))
case (land_compressed)
  write(log_scratch_space, "(A,I0)") &
    'Masking out all non-land points in output stashcode: ',stashcode
  call log_event(log_scratch_space, LOG_LEVEL_INFO)
  where (.not. (um_land_fraction > 0.0_real64)) field = um_rmdi
case (p_points_values_over_sea)
  write(log_scratch_space, "(A,I0)") &
    'Masking out all non-sea points in output stashcode: ',stashcode
  call log_event(log_scratch_space, LOG_LEVEL_INFO)
  where (.not. (um_land_fraction < 1.0_real64)) field = um_rmdi
end select

end subroutine lfric2um_apply_land_sea_mask

!> @brief Add the UM land-sea mask (stash 30), derived from the land
!>        fraction, and the land fraction itself (stash 505) to the output
!>        file and set the number of land points in the integer constants
!>        to match
!> @param[in,out] um_file UM output file
subroutine lfric2um_write_land_sea_mask(um_file)

! lfricinputs modules
use lfricinp_add_um_field_to_file_mod, only: lfricinp_add_um_field_to_file
use lfricinp_check_shumlib_status_mod, only: shumlib
use lfricinp_stashmaster_mod,          only: stashcode_lsm, stashcode_land_frac
use lfricinp_um_grid_mod,              only: um_grid
use lfricinp_um_parameters_mod,        only: ih_land_points

! Shumlib modules
use f_shum_file_mod, only: shum_file_type

implicit none

type(shum_file_type), intent(in out) :: um_file

character(len=*), parameter :: routinename = 'lfric2um_write_land_sea_mask'
integer(kind=int64), parameter :: level = 1_int64
integer(kind=int64), parameter :: lbtim = 0_int64
integer(kind=int64), parameter :: lbproc = 0_int64
integer(kind=int64) :: i_field, num_land_points

! If there is no land fraction, there are no masks to write
if (.not. allocated(um_land_fraction)) then
  call log_event(                                                           &
    'No land-fraction field exists, so cannot output the mask or fraction', &
    LOG_LEVEL_DEBUG)
  return
endif

call lfricinp_add_um_field_to_file(um_file, stashcode_lsm, level, um_grid, &
                                   lbtim, lbproc)
i_field = um_file%num_fields

! Consistent with land-compressed masking: land is any point with some land
! (Setting with a where is the fastest method and apparently, using elsewhere
! is more efficient than blanket setting everything to zero, before starting)
where (um_land_fraction > 0.0_real64)
  um_file%fields(i_field)%idata = 1_int64
elsewhere
  um_file%fields(i_field)%idata = 0_int64
end where
num_land_points = count(um_land_fraction > 0.0_real64, kind=int64)

call shumlib(routinename//'::write_field', um_file%write_field(i_field))
call shumlib(routinename//'::unload_field', um_file%unload_field(i_field))

call lfricinp_add_um_field_to_file(um_file, stashcode_land_frac, level, &
                                   um_grid, lbtim, lbproc)
i_field = um_file%num_fields
um_file%fields(i_field)%rdata = um_land_fraction

call shumlib(routinename//'::write_field', um_file%write_field(i_field))
call shumlib(routinename//'::unload_field', um_file%unload_field(i_field))

call shumlib(routinename//'::set_integer_constants_by_index',   &
             um_file%set_integer_constants_by_index(ih_land_points, &
                                                    num_land_points))

call log_event('Land-sea mask and land fraction added to the output file', &
               LOG_LEVEL_DEBUG)

end subroutine lfric2um_write_land_sea_mask

end module lfric2um_land_sea_mask_mod
