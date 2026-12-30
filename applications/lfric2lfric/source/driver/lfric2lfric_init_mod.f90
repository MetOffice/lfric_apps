!-----------------------------------------------------------------------------
! (c) Crown copyright 2024 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------

!> @brief   Initialisation functionality for the lfric2lfric miniapp.

!> @details Handles initialisation of prognostic fields through the call to
!!          field_maker_mod.

module lfric2lfric_init_mod

  use constants_mod,              only: i_def, r_def, str_def, l_def
  use driver_modeldb_mod,         only: modeldb_type
  use field_mod,                  only: field_type
  use field_collection_mod,       only: field_collection_type
  use function_space_mod,         only: function_space_type
  use function_space_collection_mod, &
                                  only: function_space_collection
  use fs_continuity_mod,          only: W2
  use lfric_xios_context_mod,     only: lfric_xios_context_type
  use log_mod,                    only: log_event, &
                                        log_level_info
  use mesh_mod,                   only: mesh_type
  use netcdf,                     only: nf90_max_name
  use orography_config_mod,       only: orog_init_option,          &
                                        orog_init_option_analytic, &
                                        orog_init_option_ancil,    &
                                        orog_init_option_start_dump

  ! lfric2lfric mods
  use lfric2lfric_config_mod,     only: mode_ics, mode_lbc
  use lfric2lfric_field_init_mod, only: get_field_list, field_maker

  implicit none
  private
  public :: init_lfric2lfric

  contains

  !> @brief    Initialises the required fields for lfric2lfric miniapp.
  !> @details  Calls out to field_maker to initialise fields on given field
  !!           collection.
  !> @param [in,out]   modeldb                Holds model state
  !> @param [in]       context_src            The name of the XIOS context that
  !!                                          will hold the source file
  !> @param [in]       context_dst            The name of the XIOS context that
  !!                                          will hold the file to be written
  !> @param [in]       start_dump_filename    File to get field names from
  !> @param [in]       mode                   Process ics or lbcs
  !> @param [in]       origin_collection_name Holds the origin fields
  !> @param [in]       origin_mesh            Mesh to initialise 3D fields
  !> @param [in]       origin_twod_mesh       Mesh to initialise 2D fields
  !> @param [in]       interm_collection_name Holds the intermediate fields
  !> @param [in]       interm_mesh            Mesh for intermediate 3D fields
  !> @param [in]       interm_twod_mesh       Mesh for intermediate 2D fields
  !> @param [in]       target_collection_name Holds target fields
  !> @param [in]       target_mesh            Mesh for target 3D fields
  !> @param [in]       target_twod_mesh       Mesh for target 2D fields
  subroutine init_lfric2lfric( modeldb, context_src, context_dst,  &
                               start_dump_filename, mode,          &
                               origin_collection_name,             &
                               origin_mesh, origin_twod_mesh,      &
                               interm_collection_name,             &
                               interm_mesh, interm_twod_mesh,      &
                               target_collection_name,             &
                               target_mesh, target_twod_mesh  )

    implicit none

    type(modeldb_type), intent(inout)       :: modeldb
    character(len=*),   intent(in)          :: context_src
    character(len=*),   intent(in)          :: context_dst
    character(len=*),   intent(in)          :: start_dump_filename
    integer(i_def),     intent(in)          :: mode
    character(len=*),   intent(in)          :: origin_collection_name
    type(mesh_type),    intent(in), pointer :: origin_mesh
    type(mesh_type),    intent(in), pointer :: origin_twod_mesh
    character(len=*),   intent(in)          :: interm_collection_name
    type(mesh_type),    intent(in), pointer :: interm_mesh
    type(mesh_type),    intent(in), pointer :: interm_twod_mesh
    character(len=*),   intent(in)          :: target_collection_name
    type(mesh_type),    intent(in), pointer :: target_mesh
    type(mesh_type),    intent(in), pointer :: target_twod_mesh

    logical(l_def), pointer :: horizontal_change
    logical(l_def), pointer :: vertical_change
    logical(l_def)          :: use_physics 
    
    type(function_space_type), pointer  :: vector_space => null()
    type(field_type)                    :: field_s, field_t, field_i

    ! For field creation and storage
    type(field_collection_type), pointer :: field_collection

    ! For get_field_list returns
    integer(kind=i_def)                 :: num_fields
    character(len=str_def), allocatable :: config_list(:)
    character(len=nf90_max_name)        :: prefix

    ! Source context pointer and temporary context for setup
    type(lfric_xios_context_type), pointer :: io_context

    ! Looping variable
    integer(kind=i_def) :: i

    call log_event( 'lfric2lfric: Initialising miniapp ...', log_level_info )

    call modeldb%values%get_value("vertical_change", vertical_change)
    call modeldb%values%get_value("horizontal_change", horizontal_change)

    if (mode == mode_ics) then
      prefix = 'restart_'
    else if (mode == mode_lbc) then
      prefix = ''
    end if

    ! Get field names from filename and validate presence in iodef.xml
    call get_field_list( num_fields, config_list, start_dump_filename, prefix )

    !--------------------------------------------------------------------------
    ! Initialise Source Fields
    !--------------------------------------------------------------------------
    ! Initialise our field collection
    call modeldb%fields%add_empty_field_collection(origin_collection_name)
    field_collection => modeldb%fields%get_field_collection(origin_collection_name)

    ! Now need to loop over length of config_list make field for each
    do i = 1, num_fields
      call field_maker( field_collection, &
                        config_list(i),   &
                        origin_mesh,      &
                        origin_twod_mesh, &
                        prefix )
    end do
   
    ! Add u if required (to enable h_u and v_u to u). The field is only
    ! required internally and not required for, so the routine field_maker
    ! (used for creating other fields) is NOT used here.
    if (field_collection%field_exists('h_u')) then
      call log_event("Adding u to field collection " // &
                     field_collection%get_name(),       &
                     LOG_LEVEL_INFO)

      vector_space => function_space_collection%get_fs(origin_mesh, &
                                                       0, 0, W2)
      call field_s%initialise(vector_space=vector_space, &
           name='u')
      call field_collection%add_field(field_s)
    end if

    !--------------------------------------------------------------------------
    ! Initialise Target Fields
    !--------------------------------------------------------------------------
    call modeldb%fields%add_empty_field_collection(target_collection_name)
    field_collection => &
                    modeldb%fields%get_field_collection(target_collection_name)

    call modeldb%io_contexts%get_io_context(context_dst, io_context)
    call io_context%set_current()

    if (mode == mode_ics) then
      prefix = 'checkpoint_'
    else if (mode == mode_lbc) then
      prefix = 'lbc_'
    end if

    do i = 1, num_fields
      call field_maker( field_collection, &
                        config_list(i),   &
                        target_mesh,      &
                        target_twod_mesh, &
                        prefix )
    end do

    ! Add u if required (to enable h_u and v_u to u)
    if (field_collection%field_exists('h_u')) then
      call log_event("Adding u to field collection " // &
                     field_collection%get_name(),       &
                     LOG_LEVEL_INFO)

      vector_space => function_space_collection%get_fs(target_mesh, &
                                                       0, 0, W2)
      call field_t%initialise(vector_space=vector_space, &
           name='u')
      call field_collection%add_field(field_t)
    end if

    use_physics = modeldb%config%formulation%use_physics()
    if (use_physics) then
      call field_maker( field_collection, &
                        'u_in_w3',        &
                        target_mesh,      &
                        target_twod_mesh, &
                        prefix )
      call field_maker( field_collection, &
                        'v_in_w3',        &
                        target_mesh,      &
                        target_twod_mesh, &
                        prefix )
      call field_maker( field_collection, &
                        'w_in_w3',        &
                        target_mesh,      &
                        target_twod_mesh, &
                        prefix )      
    end if

    if ( orog_init_option == orog_init_option_analytic .or. &
         orog_init_option == orog_init_option_ancil .or.    &
         orog_init_option == orog_init_option_start_dump ) then
       if ( mode == mode_ics ) then

        call field_maker(field_collection, trim('surface_altitude'), &
             target_mesh, target_twod_mesh, prefix)

     end if
    end if

    !--------------------------------------------------------------------------
    ! Initialise Intermediate Fields
    !--------------------------------------------------------------------------
    if (horizontal_change .and. vertical_change) then
      call modeldb%fields%add_empty_field_collection(interm_collection_name)
      field_collection => &
                      modeldb%fields%get_field_collection(interm_collection_name)

      if (mode == mode_ics) then
        prefix = 'checkpoint_'
      else if (mode == mode_lbc) then
        prefix = 'lbc_'
      end if

      do i = 1, num_fields
        call field_maker( field_collection, &
                          config_list(i),   &
                          interm_mesh,      &
                          interm_twod_mesh, &
                          prefix )
      end do

      ! Add u if required (to enable h_u and v_u to u)
      if (field_collection%field_exists('h_u')) then
        call log_event("Adding u to field collection " // &
                       field_collection%get_name(),       &
                       LOG_LEVEL_INFO)

        vector_space => function_space_collection%get_fs(interm_mesh, &
                                                         0, 0, W2)
        call field_i%initialise(vector_space=vector_space, &
           name='u')
        call field_collection%add_field(field_i)
      end if
    end if

    call modeldb%io_contexts%get_io_context(context_src, io_context)
    call io_context%set_current()

    ! Now finished with config_list, deallocate
    deallocate(config_list)

    call log_event( 'lfric2lfric: Miniapp initialised', log_level_info )

  end subroutine init_lfric2lfric

end module lfric2lfric_init_mod
