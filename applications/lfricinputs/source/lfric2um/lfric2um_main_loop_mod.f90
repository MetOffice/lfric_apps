! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file LICENCE
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************
! Some content in this file was generated or refactored with assistance from
! - Met Office Github Copilot Enterprise (Claude Opus 5.5)
module lfric2um_main_loop_mod

! Intrinsic modules
use, intrinsic :: iso_fortran_env, only: int64, real64

! lfric2um modules
use lfric2um_conv_exner_mod,        only: lfric2um_conv_p_exner,            &
                                          lfric2um_conv_exner_p
use lfric2um_exner_above_top_mod,   only: lfric2um_exner_above_top
use lfric2um_initialise_um_mod,     only: um_output_file
use lfric2um_land_sea_mask_mod,     only: lfric2um_apply_land_sea_mask, &
                                          lfric2um_write_land_sea_mask
use lfric2um_namelists_mod,         only: lfric2um_config
use lfric2um_regrid_weights_mod,    only: get_weights

! lfricinp modules
use lfricinp_add_um_field_to_file_mod, only: lfricinp_add_um_field_to_file
use lfricinp_check_shumlib_status_mod, only: shumlib
use lfricinp_gather_lfric_field_mod,   only: lfricinp_gather_lfric_field
use lfricinp_lfric_driver_mod,         only: lfric_fields, local_rank, comm,   &
                                             twod_mesh
use lfricinp_regrid_weights_type_mod,  only: lfricinp_regrid_weights_type
use lfricinp_stash_to_lfric_map_mod,   only: get_field_name,                   &
                                             get_lfric_field_kind,             &
                                             w2h_field, w3_field, w3_field_2d, &
                                             w3_soil_field, wtheta_field
use lfricinp_stashmaster_mod,          only: get_stashmaster_item, levelt,     &
                                             pseudt, rho_levels, single_level, &
                                             stashcode_exner, stashcode_p,     &
                                             stashcode_q, stashcode_theta,     &
                                             theta_levels
use lfricinp_um_grid_mod,              only: um_grid
use lfricinp_um_level_codes_mod,       only: lfricinp_get_num_levels,          &
                                             lfricinp_get_first_level_num,     &
                                             lfricinp_get_num_pseudo_levels

! lfric modules
use field_mod,  only: field_type
use log_mod,    only: log_event, log_scratch_space,   &
                      LOG_LEVEL_INFO, LOG_LEVEL_ERROR

implicit none

private
public :: lfric2um_main_loop

contains

subroutine lfric2um_main_loop()
! Description:
!  Main processing field loop in lfric2um. Loops over requested fields,
!  reads field on all ranks, loops over levels, gather full level data
!  onto rank 0, perform regridding and write to disk.

implicit none

integer(kind=int64) :: i_stash, level, i_field
integer(kind=int64) :: stashcode, lfric_field_kind
! Number of levels in UM field
integer(kind=int64) :: n_um_levels
integer(kind=int64) :: um_first_level
integer(kind=int64) :: um_level_type
! Set to identify fields where first LFRic level is ignored
integer(kind=int64) :: lfric_level_offset
character(len=*), parameter :: routinename='lfric2um_main_loop'
type(field_type), pointer :: lfric_field
type(lfricinp_regrid_weights_type), pointer :: weights
real(kind=real64), allocatable :: global_field_array(:)
real(kind=real64), allocatable :: q_top_buffer(:,:)      ! Buffer arrays for
real(kind=real64), allocatable :: theta_top_buffer(:,:)  ! computing Exner pressure
real(kind=real64), allocatable :: exner_top_buffer(:,:)  ! above the top level
real(kind=real64), allocatable :: p_top_buffer(:,:)      ! above the top level
logical :: l_conv_p_exner, l_q_top_buffer, l_theta_top_buffer

if (local_rank == 0) then
  allocate( q_top_buffer(um_grid%num_p_points_x,um_grid%num_p_points_y) )
  allocate( theta_top_buffer(um_grid%num_p_points_x,um_grid%num_p_points_y) )
  allocate( exner_top_buffer(um_grid%num_p_points_x,um_grid%num_p_points_y) )
  allocate( p_top_buffer(um_grid%num_p_points_x,um_grid%num_p_points_y) )
end if

l_q_top_buffer = .false.
l_theta_top_buffer = .false.

!---------------------------------------------------------------------------
! Main loop over requested stashcodes
!---------------------------------------------------------------------------
do i_stash = 1, lfric2um_config%num_fields
  stashcode = lfric2um_config%stash_list(i_stash)
  write(log_scratch_space, '(A,I0)') "Processing stashcode ", stashcode
  call log_event(log_scratch_space, LOG_LEVEL_INFO)

  um_first_level = lfricinp_get_first_level_num(stashcode)
  um_level_type = get_stashmaster_item(stashcode, levelt)
  lfric_level_offset = 0
  if (um_level_type == 2 .and. um_first_level == 1) then
    ! UM data will be on theta levels, but without a value at the first level
    ! Therefore, first LFRic layer needs to be ignored
    lfric_level_offset = 1
    write(log_scratch_space,'(A)')'First LFRic level ignored for this stashcode'
    call log_event(log_scratch_space, log_level_info)
  end if

  !---------------------------------------------------------------------------
  ! Identify if field uses pseudo levels
  !---------------------------------------------------------------------------
  lfric_field_kind = get_lfric_field_kind(stashcode)
  select case (lfric_field_kind)

    !---------------------------------------------------------------------------
    ! Stashcodes that map to W2h (i.e. winds), W3/rho, Wtheta
    !---------------------------------------------------------------------------
    case(w2h_field,w3_field,wtheta_field)
      n_um_levels = lfricinp_get_num_levels(um_output_file, stashcode)

    !---------------------------------------------------------------------------
    ! Stashcodes that need 2D mesh, inc non-soil_levels pseudo levels
    !---------------------------------------------------------------------------
    case(w3_field_2d)
      if ( get_stashmaster_item(stashcode, pseudt) == 0 ) then
        ! Field has no pseudo levels
        n_um_levels = lfricinp_get_num_levels(um_output_file, stashcode)
      else
        ! Get number of pseudo levels
        n_um_levels = lfricinp_get_num_pseudo_levels(um_grid, stashcode)
      end if

    !---------------------------------------------------------------------------
    ! Stashcodes that are soil fields
    !---------------------------------------------------------------------------
    case(w3_soil_field)
      n_um_levels = lfricinp_get_num_levels(um_output_file, stashcode)

    case DEFAULT
      write(log_scratch_space, '(A,I0,A)')                                     &
         "LFRic field kind code ", lfric_field_kind, " not recognised"
      call log_event(log_scratch_space, LOG_LEVEL_ERROR)

  end select

  !---------------------------------------------------------------------------
  ! Get pointer to lfric field + read
  !---------------------------------------------------------------------------
  call lfric_fields%get_field(get_field_name(stashcode), lfric_field)
  call lfric_field%read_field("read_"//lfric_field%get_name())

  !---------------------------------------------------------------------------
  ! Allocate space for global data and get weights. Only on rank 0
  !---------------------------------------------------------------------------
  if (allocated(global_field_array)) deallocate(global_field_array)
  if (local_rank == 0) then
    !---------------------------------------------------------------------------
    ! Select appropriate weights
    !---------------------------------------------------------------------------
    weights => get_weights(stashcode)
    allocate(global_field_array(weights%num_points_src))
  else
    nullify(weights)
    allocate(global_field_array(1))
  end if

  l_conv_p_exner = .false.

  !---------------------------------------------------------------------------
  ! Loop over number of levels in field
  !---------------------------------------------------------------------------
  do level = 1, n_um_levels
    global_field_array(:) = 0.0_real64

    !---------------------------------------------------------------------------
    ! Gather local lfric fields into global array on base rank
    !---------------------------------------------------------------------------
    call lfricinp_gather_lfric_field( lfric_field, global_field_array, comm, &
         level + lfric_level_offset, twod_mesh )
    if (local_rank == 0 ) then

      !-------------------------------------------------------------------------
      ! Create UM field in output file
      !-------------------------------------------------------------------------
      call lfricinp_add_um_field_to_file(um_output_file, stashcode, &
           level, um_grid, lfric2um_config%lbtim_list(i_stash),     &
           lfric2um_config%lbproc_list(i_stash))

      !-------------------------------------------------------------------------
      ! Adding a 2D UM field to the file increments num_fields by 1 each time
      ! Get the index of the last field added, which is just num_fields
      !-------------------------------------------------------------------------
      i_field = um_output_file%num_fields
      call weights%validate_dst(size(um_output_file%fields(i_field)%rdata))

      !-------------------------------------------------------------------------
      ! Perform the regridding from lfric to um
      !-------------------------------------------------------------------------
      call weights%regrid_src_1d_dst_2d(global_field_array(:), &
           um_output_file%fields(i_field)%rdata(:,:))

      !-------------------------------------------------------------------------
      ! Apply the UM land-sea mask to the output data if appropriate
      !-------------------------------------------------------------------------
      call lfric2um_apply_land_sea_mask(stashcode, &
           um_output_file%fields(i_field)%rdata(:,:))

      !-------------------------------------------------------------------------
      ! Copy the pointers for the top-level fields needed to compute the
      ! Exner pressure at the half level immediately above the model top
      !-------------------------------------------------------------------------
      if (stashcode == stashcode_q .and. level == n_um_levels) then
        call log_event("Creating q top buffer", LOG_LEVEL_INFO)
        q_top_buffer(:,:) = um_output_file%fields(i_field)%rdata(:,:)
        l_q_top_buffer = .true.
      else if (stashcode == stashcode_theta .and. level == n_um_levels) then
        call log_event("Creating theta top buffer", LOG_LEVEL_INFO)
        theta_top_buffer(:,:) = um_output_file%fields(i_field)%rdata(:,:)
        l_theta_top_buffer = .true.
      else if (stashcode == stashcode_exner .and. level == n_um_levels) then
        call log_event("Creating exner top buffer", LOG_LEVEL_INFO)
        exner_top_buffer(:,:) = um_output_file%fields(i_field)%rdata(:,:)
        l_conv_p_exner = .false.
      else if (stashcode == stashcode_p .and. level == n_um_levels) then
        call log_event("Creating p top buffer", LOG_LEVEL_INFO)
        p_top_buffer(:,:) = um_output_file%fields(i_field)%rdata(:,:)
        l_conv_p_exner = .true.
      end if

      !-------------------------------------------------------------------------
      ! Write to file
      !-------------------------------------------------------------------------
      call shumlib(routinename//'::write_field',  &
           um_output_file%write_field(i_field))

      !-------------------------------------------------------------------------
      ! Unload data from field
      !-------------------------------------------------------------------------
      call shumlib(routinename//'::unload_field', &
           um_output_file%unload_field(i_field))
    end if
  end do ! end loop over levels

  !---------------------------------------------------------------------------
  ! Add the additional upper level for the Exner pressure
  !---------------------------------------------------------------------------
  if (stashcode == stashcode_exner .or. stashcode == stashcode_p) then
    call log_event("Adding additional upper level for exner pressure", LOG_LEVEL_INFO)
    level = n_um_levels + 1
    if (local_rank == 0) then
      call lfricinp_add_um_field_to_file(um_output_file, stashcode, &
           level, um_grid, lfric2um_config%lbtim_list(i_stash),     &
           lfric2um_config%lbproc_list(i_stash))
      i_field = um_output_file%num_fields

      call log_event("Checking buffers", LOG_LEVEL_INFO)
      if (l_theta_top_buffer) then
        call log_event("theta_top_buffer exists", LOG_LEVEL_INFO)
      else
        call log_event("Error: theta_top_buffer not created", LOG_LEVEL_ERROR)
      end if
      if (l_q_top_buffer) then
        call log_event("q_top_buffer exists", LOG_LEVEL_INFO)
      else
        call log_event("Error: q_top_buffer not created", LOG_LEVEL_ERROR)
      end if

      if (l_conv_p_exner) then
        call log_event("Converting p to exner", LOG_LEVEL_INFO)
        call lfric2um_conv_p_exner(p_top_buffer)

        call log_event("Calculating exner top layer", LOG_LEVEL_INFO)
        call lfric2um_exner_above_top(theta_top_buffer, p_top_buffer, q_top_buffer, &
             um_output_file%fields(i_field)%rdata(:,:))

        call log_event("Converting exner to p", LOG_LEVEL_INFO)
        call lfric2um_conv_exner_p(um_output_file%fields(i_field)%rdata(:,:))
      else
        call log_event("Calculating exner top layer", LOG_LEVEL_INFO)
        call lfric2um_exner_above_top(theta_top_buffer, exner_top_buffer, q_top_buffer, &
             um_output_file%fields(i_field)%rdata(:,:))
      end if
      call shumlib(routinename//'::write_field',  &
           um_output_file%write_field(i_field))
      call shumlib(routinename//'::unload_field', &
           um_output_file%unload_field(i_field))
    end if
  end if

  !---------------------------------------------------------------------------
  ! Unload field data from memory
  !---------------------------------------------------------------------------
  call lfric_field%field_final()
end do  ! end loop over field stashcodes

if (local_rank == 0) then ! Only write UM file with rank 0
  !---------------------------------------------------------------------------
  ! Add the UM land-sea mask and land fraction, if a land fraction was
  ! provided
  !---------------------------------------------------------------------------
  call lfric2um_write_land_sea_mask(um_output_file)

  !---------------------------------------------------------------------------
  ! Write output header
  !---------------------------------------------------------------------------
  call shumlib(routinename//'::write_header', &
           um_output_file%write_header())
  !---------------------------------------------------------------------------
  ! Close file
  !---------------------------------------------------------------------------
  call shumlib(routinename//'::close_file', &
           um_output_file%close_file())

  deallocate( q_top_buffer )
  deallocate( theta_top_buffer )
  deallocate( exner_top_buffer )

end if

end subroutine lfric2um_main_loop

end module lfric2um_main_loop_mod
