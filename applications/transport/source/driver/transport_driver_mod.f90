!-----------------------------------------------------------------------------
! (c) Crown copyright 2018 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
! Some content in this file was generated or refactored with assistance from
! Met Office GitHub Copilot Enterprise [Claude Sonnet] (5.5); PR #1004.
!-----------------------------------------------------------------------------
!>
!> @brief Drives the execution of the transport miniapp.
!>
module transport_driver_mod

  use add_mesh_map_mod,                 only: assign_mesh_maps
  use sci_checksum_alg_mod,             only: checksum_alg
  use check_configuration_mod,          only: get_required_stencil_depth
  use config_loader_mod,                only: final_configuration
  use config_mod,                       only: config_type
  use constants_mod,                    only: i_def, l_def, r_def, r_second, &
                                              str_def, imdi
  use create_mesh_mod,                  only: create_mesh, create_extrusion
  use driver_fem_mod,                   only: init_fem
  use driver_io_mod,                    only: init_io, final_io
  use driver_mesh_mod,                  only: init_mesh
  use driver_modeldb_mod,               only: modeldb_type
  use derived_config_mod,               only: set_derived_config
  use diagnostics_io_mod,               only: write_scalar_diagnostic, &
                                              write_vector_diagnostic
  use divergence_alg_mod,               only: divergence_alg
  use extrusion_mod,                    only: extrusion_type,              &
                                              uniform_extrusion_type,      &
                                              shifted_extrusion_type,      &
                                              double_level_extrusion_type, &
                                              PRIME_EXTRUSION, TWOD,       &
                                              SHIFTED, DOUBLE_LEVEL
  use multigrid_mod,                    only: get_multigrid_tile_size
  use field_mod,                        only: field_type
  use fs_continuity_mod,                only: W3, Wtheta
  use sci_geometric_constants_mod,      only: get_chi_inventory,      &
                                              get_panel_id_inventory, &
                                              get_height_fe

  use inventory_by_mesh_mod,            only: inventory_by_mesh_type
  use lfric_xios_context_mod,           only: lfric_xios_context_type
  use lfric_xios_action_mod,            only: advance
  use log_mod,                          only: log_event,         &
                                              log_scratch_space, &
                                              LOG_LEVEL_ALWAYS,  &
                                              LOG_LEVEL_ERROR,   &
                                              LOG_LEVEL_INFO,    &
                                              LOG_LEVEL_TRACE
  use mass_conservation_alg_mod,        only: mass_conservation
  use mesh_mod,                         only: mesh_type
  use mesh_collection_mod,              only: mesh_collection
  use model_clock_mod,                  only: model_clock_type
  use mr_indices_mod,                   only: nummr
  use runtime_constants_mod,            only: create_runtime_constants
  use timing_mod,                       only: start_timing, stop_timing, &
                                              tik, LPROF
  use transport_init_fields_alg_mod,    only: transport_init_fields_alg
  use transport_control_alg_mod,        only: transport_prerun_setup,          &
                                              transport_init, transport_step,  &
                                              transport_final, use_w2_vector,  &
                                              use_aerosols

  !-------------------------------------------
  ! Configuration modules
  !-------------------------------------------
  use base_mesh_config_mod,      only: geometry,        &
                                       geometry_planar, &
                                       geometry_spherical
  use finite_element_config_mod, only: coord_system,    &
                                       element_order_h, &
                                       element_order_v
  use planet_config_mod,         only: scaled_radius

  implicit none

  private

  public :: initialise_transport, step_transport, finalise_transport

  ! Prognostic fields
  type(field_type) :: wind
  type(field_type) :: density
  type(field_type) :: theta
  type(field_type) :: tracer_con
  type(field_type) :: tracer_adv
  type(field_type) :: constant
  type(field_type) :: mr(nummr)
  type(field_type) :: w2_vector
  type(field_type) :: divergence
  type(field_type) :: w3_aerosol
  type(field_type) :: wt_aerosol
  type(field_type) :: aerosol_wind

  ! Number of moisutre species to transport
  integer(kind=i_def) :: nummr_to_transport

contains

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !> @brief Sets up required state in preparation for run.
  !> @param[in]      program_name  Identifier given to the model being run
  !> @param[inout]   modeldb       The modeldb object
  subroutine initialise_transport( program_name, modeldb )

    implicit none

    character(*),            intent(in)    :: program_name
    type(modeldb_type),      intent(inout) :: modeldb

    character(len=*),         parameter   :: xios_ctx = "transport"
    integer(kind=i_def)                   :: num_base_meshes
    type(mesh_type),              pointer :: mesh
    type(mesh_type),              pointer :: aerosol_mesh
    type(inventory_by_mesh_type), pointer :: chi_inventory
    type(inventory_by_mesh_type), pointer :: panel_id_inventory
    character(len=str_def),   allocatable :: base_mesh_names(:)
    character(len=str_def),   allocatable :: extra_io_mesh_names(:)
    type(field_type),             pointer :: height_w3
    type(field_type),             pointer :: height_wth

    type(lfric_xios_context_type),         pointer :: io_context
    class(extrusion_type),             allocatable :: extrusion
    type(uniform_extrusion_type),      allocatable :: extrusion_2d
    type(shifted_extrusion_type),      allocatable :: extrusion_shifted
    type(double_level_extrusion_type), allocatable :: extrusion_double

    character(len=str_def), allocatable :: meshes_to_shift(:)
    character(len=str_def), allocatable :: meshes_to_double(:)
    character(len=str_def), allocatable :: twod_names(:)
    character(len=str_def), allocatable :: shifted_names(:)
    character(len=str_def), allocatable :: double_names(:)
    character(len=str_def), allocatable :: chain_mesh_tags(:)
    character(len=str_def)              :: aerosol_mesh_name
    character(len=str_def)              :: prime_mesh_name
    integer(kind=i_def),    allocatable :: stencil_depths(:)

    logical :: use_multires_coupling
    logical :: l_multigrid
    logical :: prepartitioned
    logical :: inner_halo_tiles
    logical :: check_partitions

    integer(kind=i_def) :: geometry
    integer(kind=i_def) :: topology
    real(kind=r_def)    :: domain_bottom
    real(kind=r_def)    :: domain_height
    real(kind=r_def)    :: scaled_radius
    integer(kind=i_def) :: method
    integer(kind=i_def) :: number_of_layers
    integer(i_def)      :: tile_size_x
    integer(i_def)      :: tile_size_y

    logical :: nodal_output_on_w3
    logical :: write_diag
    logical :: use_xios_io

    integer(i_def), allocatable :: tile_size(:,:)
    integer(i_def), allocatable :: multigrid_tile_size(:,:)

    integer(i_def) :: i
    integer(i_def), parameter :: one_layer = 1_i_def

    !=======================================================================
    ! 0.0 Extract configuration variables
    !=======================================================================
    l_multigrid           = modeldb%config%formulation%l_multigrid()
    use_multires_coupling = modeldb%config%formulation%use_multires_coupling()

    if (use_multires_coupling) then
      aerosol_mesh_name = modeldb%config%multires_coupling%aerosol_mesh_name()
    end if

    if (l_multigrid) then
      chain_mesh_tags = modeldb%config%multigrid%chain_mesh_tags()
    end if

    prime_mesh_name    = modeldb%config%base_mesh%prime_mesh_name()
    geometry           = modeldb%config%base_mesh%geometry()
    topology           = modeldb%config%base_mesh%topology()
    prepartitioned     = modeldb%config%base_mesh%prepartitioned()
    method             = modeldb%config%extrusion%method()
    domain_height      = modeldb%config%extrusion%domain_height()
    number_of_layers   = modeldb%config%extrusion%number_of_layers()
    scaled_radius      = modeldb%config%planet%scaled_radius()
    nodal_output_on_w3 = modeldb%config%io%nodal_output_on_w3()
    write_diag         = modeldb%config%io%write_diag()
    use_xios_io        = modeldb%config%io%use_xios_io()

    if (prepartitioned) then
      tile_size_x = 1
      tile_size_y = 1
      inner_halo_tiles = .false.
    else
      tile_size_x = maxval([1,modeldb%config%partitioning%tile_size_x()])
      tile_size_y = maxval([1,modeldb%config%partitioning%tile_size_y()])
      inner_halo_tiles = modeldb%config%partitioning%inner_halo_tiles()
    end if

    !-----------------------------------------------------------------------
    ! Initialise infrastructure
    !-----------------------------------------------------------------------
    call set_derived_config( .true. )

    !=======================================================================
    ! 1.0 Mesh
    !=======================================================================

    !=======================================================================
    ! 1.1 Determine the required meshes
    !=======================================================================
    if ( use_multires_coupling ) then
      num_base_meshes = 2
    else
      num_base_meshes = 1
    end if

    ! 1.1a Meshes that require a prime/2d extrusion
    ! ---------------------------------------------------------
    allocate(base_mesh_names(num_base_meshes))
    base_mesh_names(1) = prime_mesh_name
    if ( use_multires_coupling ) then
      base_mesh_names(2) = aerosol_mesh_name
    end if

    ! 1.1b Meshes the require a shifted extrusion
    ! ---------------------------------------------------------
    allocate(meshes_to_shift,  source=base_mesh_names)

    ! 1.1c Meshes that require a double-level extrusion
    ! ---------------------------------------------------------
    allocate(meshes_to_double, source=base_mesh_names)


    !=======================================================================
    ! 1.2 Generate required extrusions
    !=======================================================================

    ! 1.2a Extrusions for prime/2d meshes
    ! ---------------------------------------------------------
    select case (geometry)
    case (geometry_planar)
      domain_bottom = 0.0_r_def
    case (geometry_spherical)
      domain_bottom = scaled_radius
    case default
      call log_event( "Invalid geometry for mesh initialisation", &
                      log_level_error )
    end select

    allocate( extrusion, source=create_extrusion( method,           &
                                                  domain_height,    &
                                                  domain_bottom,    &
                                                  number_of_layers, &
                                                  prime_extrusion ) )

    allocate( twod_names, source=base_mesh_names )
    do i=1, size(twod_names)
      twod_names(i) = trim(twod_names(i))//'_2d'
    end do
    extrusion_2d = uniform_extrusion_type( domain_bottom, &
                                           domain_bottom, &
                                           one_layer, TWOD )

    ! 1.2b Extrusions for shifted meshes
    ! ---------------------------------------------------------
    if ( allocated(meshes_to_shift) ) then
      if ( size(meshes_to_shift) > 0 ) then
        extrusion_shifted = shifted_extrusion_type(extrusion)
      end if
    end if

    ! 1.2c Extrusions for double-level meshes
    ! ---------------------------------------------------------
    if ( allocated(meshes_to_double) ) then
      if ( size(meshes_to_double) > 0 ) then
        extrusion_double = double_level_extrusion_type(extrusion)
      end if
    end if


    !=======================================================================
    ! 1.3 Initialise mesh objects and assign InterGrid maps
    !=======================================================================

    ! 1.3a Initialise prime/2d meshes
    ! ---------------------------------------------------------
    allocate(stencil_depths(num_base_meshes))
    call get_required_stencil_depth( stencil_depths,  &
                                     base_mesh_names, &
                                     modeldb%config )

    check_partitions = .false.
    if ( .not. prepartitioned .and. &
         ( l_multigrid .or. use_multires_coupling ) ) then
      check_partitions = .true.
    end if

    if (allocated(tile_size)) deallocate(tile_size)
    allocate(tile_size(2, size(base_mesh_names)))
    tile_size(1,:) = tile_size_x
    tile_size(2,:) = tile_size_y
    if (l_multigrid) then
      multigrid_tile_size = get_multigrid_tile_size( modeldb%config,  &
                                                     base_mesh_names, &
                                                     extrusion )
      where (multigrid_tile_size /= imdi) tile_size = multigrid_tile_size
    end if

    call init_mesh( modeldb%config,              &
                    modeldb%mpi%get_comm_rank(), &
                    modeldb%mpi%get_comm_size(), &
                    base_mesh_names, extrusion,  &
                    inner_halo_tiles, tile_size, &
                    stencil_depths, check_partitions )


    if (allocated(tile_size)) deallocate(tile_size)
    allocate(tile_size(2, size(base_mesh_names)))
    tile_size(1,:) = tile_size_x
    tile_size(2,:) = tile_size_y
    if (l_multigrid) then
      multigrid_tile_size = get_multigrid_tile_size( modeldb%config,  &
                                                     base_mesh_names, &
                                                     extrusion_2d )
      where (multigrid_tile_size /= imdi) tile_size = multigrid_tile_size
    end if
    call create_mesh( base_mesh_names, extrusion_2d, &
                      inner_halo_tiles, tile_size,   &
                      alt_name=twod_names )
    call assign_mesh_maps(twod_names)

    ! 1.3b Initialise shifted meshes
    ! ---------------------------------------------------------
    if (allocated(meshes_to_shift)) then
      if (size(meshes_to_shift) > 0) then

        allocate( shifted_names, source=meshes_to_shift )
        do i=1, size(shifted_names)
          shifted_names(i) = trim(shifted_names(i))//'_shifted'
        end do

        if (allocated(tile_size)) deallocate(tile_size)
        allocate(tile_size(2, size(meshes_to_shift)))
        tile_size(1,:) = tile_size_x
        tile_size(2,:) = tile_size_y
        if (l_multigrid) then
          multigrid_tile_size = get_multigrid_tile_size( modeldb%config,  &
                                                         meshes_to_shift, &
                                                         extrusion_shifted )
          where (multigrid_tile_size /= imdi) tile_size = multigrid_tile_size
        end if

        call create_mesh( meshes_to_shift,   &
                          extrusion_shifted, &
                          inner_halo_tiles,  &
                          tile_size,         &
                          alt_name=shifted_names )
        call assign_mesh_maps(shifted_names)

      end if
    end if

    ! 1.2c Extrusions for double-level meshes
    ! ---------------------------------------------------------
    if (allocated(meshes_to_double)) then
      if (size(meshes_to_double) > 0) then

        allocate( double_names, source=meshes_to_double )
        do i=1, size(double_names)
          double_names(i) = trim(double_names(i))//'_double'
        end do

        if (allocated(tile_size)) deallocate(tile_size)
        allocate(tile_size(2, size(meshes_to_shift)))
        tile_size(1,:) = tile_size_x
        tile_size(2,:) = tile_size_y
        if (l_multigrid) then
          multigrid_tile_size = get_multigrid_tile_size( modeldb%config,   &
                                                         meshes_to_double, &
                                                         extrusion_double )
          where (multigrid_tile_size /= imdi) tile_size = multigrid_tile_size
        end if

        call create_mesh( meshes_to_double, &
                          extrusion_double, &
                          inner_halo_tiles, &
                          tile_size,        &
                          alt_name=double_names )
        call assign_mesh_maps(double_names)

      end if
    end if

    !=======================================================================
    ! 2.0 Initialise FEM / Coordinates
    !=======================================================================
    ! FEM initialisation
    chi_inventory => get_chi_inventory()
    panel_id_inventory => get_panel_id_inventory()

    call init_fem( modeldb%config, chi_inventory, panel_id_inventory )

    call create_runtime_constants()

    ! Set up transport runtime collection type
    ! Transport on only one horizontal local mesh
    mesh => mesh_collection%get_mesh(prime_mesh_name)

    if ( use_multires_coupling ) then
      aerosol_mesh => mesh_collection%get_mesh(aerosol_mesh_name)
    else
      aerosol_mesh => mesh_collection%get_mesh(prime_mesh_name)
    end if

    ! Set transport metadata for primal mesh
    call transport_prerun_setup( modeldb%config, num_base_meshes )

    ! Initialise prognostic variables
    call transport_init_fields_alg( modeldb%config,             &
                                    mesh, wind, density, theta, &
                                    tracer_con, tracer_adv,     &
                                    constant, mr, w2_vector,    &
                                    aerosol_mesh, aerosol_wind, &
                                    w3_aerosol,  wt_aerosol,    &
                                    divergence )

    ! Initialise all transport-only control algorithm
    call transport_init( density, theta, tracer_con, tracer_adv,          &
                         constant, mr, w2_vector, w3_aerosol, wt_aerosol  )

    nummr_to_transport = 1_i_def

    ! I/O initialisation
    if (use_multires_coupling) then
      allocate(extra_io_mesh_names(1))
      extra_io_mesh_names(1) = aerosol_mesh%get_mesh_name()
      call init_io( xios_ctx,           &
                    prime_mesh_name,    &
                    modeldb,            &
                    chi_inventory,      &
                    panel_id_inventory, &
                    geometry, topology, &
                    alt_mesh_names=extra_io_mesh_names )
    else
      call init_io( xios_ctx,           &
                    prime_mesh_name,    &
                    modeldb,            &
                    chi_inventory,      &
                    panel_id_inventory, &
                    geometry, topology )
    end if

    ! Call clock initial step before initial conditions output
    ! This ensures that lfric_initial.nc will be written out
    if (modeldb%clock%is_initialisation() .and. use_xios_io) then
      call modeldb%io_contexts%get_io_context(xios_ctx, io_context)
      call advance(io_context, modeldb%clock)
    end if

    ! Output initial conditions
    if (modeldb%clock%is_initialisation() .and. write_diag) then

      call write_vector_diagnostic( modeldb%config, mesh, 'u', &
                                    wind, modeldb%clock,       &
                                    nodal_output_on_w3 )

      call write_scalar_diagnostic( modeldb%config, mesh, 'rho', &
                                    density, modeldb%clock,      &
                                    nodal_output_on_w3 )

      call write_scalar_diagnostic( modeldb%config, mesh, 'theta', &
                                    theta, modeldb%clock,          &
                                    nodal_output_on_w3 )

      call write_scalar_diagnostic( modeldb%config, mesh, 'tracer_con', &
                                    tracer_con, modeldb%clock,          &
                                    nodal_output_on_w3 )

      call write_scalar_diagnostic( modeldb%config, mesh, 'tracer_adv', &
                                    tracer_adv, modeldb%clock,          &
                                    nodal_output_on_w3 )

      call write_scalar_diagnostic( modeldb%config, mesh, 'constant', &
                                    constant, modeldb%clock,          &
                                    nodal_output_on_w3 )

      call write_scalar_diagnostic( modeldb%config, mesh, 'm_v', &
                                    mr(1), modeldb%clock,        &
                                    nodal_output_on_w3 )

      call write_scalar_diagnostic( modeldb%config, mesh, 'divergence', &
                                    divergence, modeldb%clock,          &
                                    nodal_output_on_w3 )
      if (use_w2_vector) then
        call write_vector_diagnostic( modeldb%config, mesh, 'w2_vector', &
                                      w2_vector, modeldb%clock,          &
                                      nodal_output_on_w3 )
      end if

      if (use_aerosols) then

        height_w3  => get_height_fe(modeldb%config, aerosol_mesh, W3)
        height_wth => get_height_fe(modeldb%config, aerosol_mesh, Wtheta)

        call write_scalar_diagnostic( modeldb%config, aerosol_mesh,   &
                                      'aerosol_height_w3', height_w3, &
                                      modeldb%clock, nodal_output_on_w3 )

        call write_scalar_diagnostic( modeldb%config, aerosol_mesh,     &
                                      'aerosol_height_wth', height_wth, &
                                      modeldb%clock, nodal_output_on_w3 )

        call write_vector_diagnostic( modeldb%config, aerosol_mesh, &
                                      'aerosol_wind', aerosol_wind, &
                                      modeldb%clock, nodal_output_on_w3 )

        call write_scalar_diagnostic( modeldb%config, aerosol_mesh, &
                                      'w3_aerosol', w3_aerosol,     &
                                      modeldb%clock, nodal_output_on_w3 )

        call write_scalar_diagnostic( modeldb%config, aerosol_mesh, &
                                      'wt_aerosol', wt_aerosol,     &
                                      modeldb%clock, nodal_output_on_w3 )
      end if

      height_w3  => get_height_fe(modeldb%config, mesh, W3)
      height_wth => get_height_fe(modeldb%config, mesh, Wtheta)

      call write_scalar_diagnostic( modeldb%config, mesh, 'height_w3', &
                                    height_w3, modeldb%clock,          &
                                    nodal_output_on_w3 )

      call write_scalar_diagnostic( modeldb%config, mesh, 'height_wth', &
                                    height_wth, modeldb%clock,          &
                                    nodal_output_on_w3 )

    end if

    if (allocated(base_mesh_names))     deallocate(base_mesh_names)
    if (allocated(meshes_to_shift))     deallocate(meshes_to_shift)
    if (allocated(meshes_to_double))    deallocate(meshes_to_double)
    if (allocated(twod_names))          deallocate(twod_names)
    if (allocated(shifted_names))       deallocate(shifted_names)
    if (allocated(double_names))        deallocate(double_names)
    if (allocated(extrusion))           deallocate(extrusion)
    if (allocated(extrusion_2d))        deallocate(extrusion_2d)
    if (allocated(extrusion_shifted))   deallocate(extrusion_shifted)
    if (allocated(extrusion_double))    deallocate(extrusion_double)
    if (allocated(chain_mesh_tags))     deallocate(chain_mesh_tags)
    if (allocated(stencil_depths))      deallocate(stencil_depths)
    if (allocated(extra_io_mesh_names)) deallocate(extra_io_mesh_names)

    nullify(chi_inventory, panel_id_inventory, mesh, aerosol_mesh)

  end subroutine initialise_transport

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !> @brief Performs a time step.
  !> @param[in]  config       Application configuration object
  !> @param[in]  model_clock  Model clock object
  !>
  subroutine step_transport( config, model_clock )

    use base_mesh_config_mod,   only: prime_mesh_name
    use formulation_config_mod, only: use_multires_coupling
    use io_config_mod,          only: diagnostic_frequency, &
                                      nodal_output_on_w3,   &
                                      write_diag
    use multires_coupling_config_mod, only: aerosol_mesh_name
    use sci_field_minmax_alg_mod,     only: log_field_minmax

    implicit none

    type(config_type),       intent(in) :: config
    class(model_clock_type), intent(in) :: model_clock

    type(mesh_type), pointer :: mesh
    type(mesh_type), pointer :: aerosol_mesh
    integer(tik)             :: id

    call log_event( 'Miniapp will run with default precision set as:', LOG_LEVEL_INFO )
    write(log_scratch_space, '(I1)') kind(1.0_r_def)
    call log_event( '        r_def kind = '//log_scratch_space , LOG_LEVEL_INFO )
    write(log_scratch_space, '(I1)') kind(1_i_def)
    call log_event( '        i_def kind = '//log_scratch_space , LOG_LEVEL_INFO )

    call mass_conservation( config, model_clock%get_step(), density, mr, &
                            w3_aerosol, wt_aerosol, use_aerosols )
    call log_field_minmax( LOG_LEVEL_INFO, 'rho', density )
    call log_field_minmax( LOG_LEVEL_INFO, 'theta', theta )
    call log_field_minmax( LOG_LEVEL_INFO, 'tracer_con', tracer_con )
    call log_field_minmax( LOG_LEVEL_INFO, 'tracer_adv', tracer_adv )
    call log_field_minmax( LOG_LEVEL_INFO, 'constant', constant )
    call log_field_minmax( LOG_LEVEL_INFO, 'm_v', mr(1) )

    mesh => mesh_collection%get_mesh(prime_mesh_name)
    if (use_multires_coupling) then
      aerosol_mesh => mesh_collection%get_mesh(aerosol_mesh_name)
    else
      aerosol_mesh => mesh_collection%get_mesh(prime_mesh_name)
    end if

    write(log_scratch_space, '("/", A, "\ ")') repeat('*', 76)
    call log_event( log_scratch_space, LOG_LEVEL_TRACE )
    write( log_scratch_space, '(A,I0)' ) &
      'Start of timestep ', model_clock%get_step()
    call log_event( log_scratch_space, LOG_LEVEL_INFO )

    if ( LPROF ) call start_timing( id, 'transport_step' )

    call transport_step( config, model_clock,                  &
                         wind, density, theta, tracer_con,     &
                         tracer_adv, constant, mr, w2_vector,  &
                         w3_aerosol, wt_aerosol, aerosol_wind, &
                         nummr_to_transport )

    if ( LPROF ) call stop_timing( id, 'transport_step' )

    ! Write out conservation diagnostics
    call mass_conservation( config, model_clock%get_step(), density, mr, &
                            w3_aerosol, wt_aerosol, use_aerosols )
    call log_field_minmax( LOG_LEVEL_INFO, 'rho', density )
    call log_field_minmax( LOG_LEVEL_INFO, 'theta', theta )
    call log_field_minmax( LOG_LEVEL_INFO, 'tracer_con', tracer_con )
    call log_field_minmax( LOG_LEVEL_INFO, 'tracer_adv', tracer_adv )
    call log_field_minmax( LOG_LEVEL_INFO, 'constant', constant )
    call log_field_minmax( LOG_LEVEL_INFO, 'm_v', mr(1) )
    if (use_aerosols) then
      call log_field_minmax( LOG_LEVEL_INFO, 'w3_aerosol', w3_aerosol )
      call log_field_minmax( LOG_LEVEL_INFO, 'wt_aerosol', wt_aerosol )
    end if

    write( log_scratch_space, &
           '(A,I0)' ) 'End of timestep ', model_clock%get_step()
    call log_event( log_scratch_space, LOG_LEVEL_INFO )
    write(log_scratch_space, '("\", A, "/ ")') repeat('*', 76)
    call log_event( log_scratch_space, LOG_LEVEL_INFO )

    ! Output wind and density values.
    if ( (mod( model_clock%get_step(), diagnostic_frequency ) == 0) &
         .and. write_diag ) then

      ! Compute divergence
      call divergence_alg( config, divergence, wind )

      call write_vector_diagnostic( config, mesh, 'u', wind,                &
                                    model_clock, nodal_output_on_w3 )

      call write_scalar_diagnostic( config, mesh, 'rho', density,           &
                                    model_clock, nodal_output_on_w3 )

      call write_scalar_diagnostic( config, mesh, 'theta', theta,           &
                                    model_clock, nodal_output_on_w3 )

      call write_scalar_diagnostic( config, mesh, 'tracer_con', tracer_con, &
                                    model_clock, nodal_output_on_w3 )

      call write_scalar_diagnostic( config, mesh, 'tracer_adv', tracer_adv, &
                                    model_clock, nodal_output_on_w3 )

      call write_scalar_diagnostic( config, mesh, 'constant', constant,     &
                                    model_clock, nodal_output_on_w3 )

      call write_scalar_diagnostic( config, mesh, 'm_v', mr(1),             &
                                    model_clock, nodal_output_on_w3 )

      call write_scalar_diagnostic( config, mesh, 'divergence', divergence, &
                                    model_clock, nodal_output_on_w3 )
      if (use_w2_vector) then
        call write_vector_diagnostic( config, mesh, 'w2_vector', w2_vector,   &
                                      model_clock, nodal_output_on_w3 )
      end if
      if (use_aerosols) then
        call write_vector_diagnostic( config, aerosol_mesh, 'aerosol_wind', &
                                      aerosol_wind, model_clock,            &
                                      nodal_output_on_w3 )
        call write_scalar_diagnostic( config, aerosol_mesh, 'w3_aerosol', &
                                      w3_aerosol, model_clock,            &
                                      nodal_output_on_w3 )
        call write_scalar_diagnostic( config, aerosol_mesh, 'wt_aerosol', &
                                      wt_aerosol, model_clock,            &
                                      nodal_output_on_w3 )
      end if
    end if

    nullify(mesh)

  end subroutine step_transport

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !> @brief Tidies up after a run.
  !>
  subroutine finalise_transport( program_name, modeldb )

    implicit none

    character(*),        intent(in)    :: program_name
    class(modeldb_type), intent(inout) :: modeldb

    call transport_final( modeldb%config, density, theta,       &
                          tracer_con, tracer_adv, constant, mr, &
                          w2_vector, w3_aerosol, wt_aerosol )

    !--------------------------------------------------------------------------
    ! Model finalise
    !--------------------------------------------------------------------------

    ! Write checksums to file
    call checksum_alg( program_name, density, 'rho',  wind, 'u',  &
                       theta, 'theta', tracer_adv, 'tracer',      &
                       field_bundle=mr, bundle_name='mr' )

    call final_io(modeldb)

  end subroutine finalise_transport

end module transport_driver_mod
