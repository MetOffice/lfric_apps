!-----------------------------------------------------------------------------
! (c) Crown copyright 2021 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
! Some content in this file was generated or refactored with assistance from
! Met Office GitHub Copilot Enterprise [Claude Sonnet] (5.5); PR #1004.
!-----------------------------------------------------------------------------
!
!>
!> @brief Holds and manages transport metadata objects created during a model run.
!>
!> @details A container which holds type definition of a collection of
!!          transport metadata objects. Provides functionality to return
!!          a metadata for a given field name.
!!          A registry of collections is also held at module level, with one
!!          collection per configuration object. Collections are paired with
!!          configuration objects through config%name(), so two configurations
!!          that are initialised with the same name share one collection.
module transport_metadata_collection_mod

  use config_mod,             only : config_type
  use constants_mod,          only : i_def, l_def, r_tran, str_def
  use transport_metadata_mod, only : transport_metadata_type
  use log_mod,                only : log_event, log_scratch_space,    &
                                     LOG_LEVEL_DEBUG, LOG_LEVEL_ERROR
  use linked_list_data_mod,   only : linked_list_data_type
  use linked_list_mod,        only : linked_list_type,                &
                                     linked_list_item_type

  implicit none

  private

  !-----------------------------------------------------------------------------
  ! Type which is is a collection of metadata objects held in a linked list
  !-----------------------------------------------------------------------------
  type, public :: transport_metadata_collection_type
    private
    type(linked_list_type) :: metadata_list

    ! Names of the fields (or field groups) that have metadata, and the name
    ! of the designated dry reference field. Only set when the collection is
    ! built from a config object.
    character(len=str_def), allocatable :: field_names(:)
    character(len=str_def)              :: dry_field_name = ''

    ! Quantities derived from the transport options. Computed on first use by
    ! split_transport_utils_mod and stored here so that they belong to this
    ! collection rather than being global.
    integer(kind=i_def), allocatable :: fraction_idxs(:)
    logical(kind=l_def), allocatable :: need_shifted_mesh

    !> An unused allocatable integer that prevents an intenal compiler error
    !> with the Gnu Fortran compiler. Adding an allocatable forces the compiler
    !> to accept that the object has a finaliser. It gets confused without it.
    !> This is a workaround for GCC bug id 61767 - when this bug is fixed, the
    !> integer can be removed.
    integer(i_def), allocatable :: dummy_for_gnu

  contains
    procedure, public :: get_transport_metadata => get_collection_metadata
    procedure, public :: set_transport_metadata
    procedure, public :: set_field_names
    procedure, public :: get_dry_config_index
    procedure, public :: get_fraction_idxs
    procedure, public :: set_fraction_idxs
    procedure, public :: get_need_shifted_mesh
    procedure, public :: set_need_shifted_mesh
    procedure, public :: clear
    final             :: transport_metadata_collection_destructor
  end type transport_metadata_collection_type
  !-----------------------------------------------------------------------------

  interface transport_metadata_collection_type
    module procedure transport_metadata_collection_constructor
  end interface

  !-----------------------------------------------------------------------------
  ! Registry of the transport metadata collections, one per config name
  !-----------------------------------------------------------------------------
  type(linked_list_type) :: registry_of_collections

  !-----------------------------------------------------------------------------
  ! Entry of the registry: a collection paired with the name of a config
  !-----------------------------------------------------------------------------
  type, extends(linked_list_data_type) :: transport_registry_entry_type
    character(len=str_def)                            :: config_name
    type(transport_metadata_collection_type), pointer :: collection => null()
  end type transport_registry_entry_type


  public :: init_transport_metadata_collection
  public :: get_transport_metadata_collection
  public :: get_transport_metadata
  public :: final_transport_metadata_collection

contains

  !-----------------------------------------------------------------------------
  ! Registry of collections, paired with configs by name
  !-----------------------------------------------------------------------------
  !> @brief Builds the transport metadata collection of a config object
  !> @details Creates a metadata object for each profile in the transport
  !!          namelist of the config. If a collection is already registered for
  !!          the name of the config, it is cleared and rebuilt.
  !> @param[in] config  Application namelist configuration object
  subroutine init_transport_metadata_collection(config)

    implicit none

    type(config_type), intent(in) :: config

    type(transport_registry_entry_type)               :: registry_entry
    type(transport_metadata_type)                     :: transport_metadata
    type(transport_metadata_collection_type), pointer :: collection
    type(linked_list_item_type),              pointer :: item

    integer(kind=i_def)                 :: i
    integer(kind=i_def)                 :: profile_size
    character(len=str_def), allocatable :: field_names(:)
    integer(kind=i_def),    allocatable :: equation_form(:)
    integer(kind=i_def),    allocatable :: splitting(:)
    integer(kind=i_def),    allocatable :: scheme(:)
    integer(kind=i_def),    allocatable :: horizontal_method(:)
    integer(kind=i_def),    allocatable :: vertical_method(:)
    integer(kind=i_def),    allocatable :: horizontal_monotone(:)
    integer(kind=i_def),    allocatable :: vertical_monotone(:)
    integer(kind=i_def),    allocatable :: vertical_monotone_order(:)
    integer(kind=i_def),    allocatable :: special_edges_monotone(:)
    logical(kind=l_def),    allocatable :: enforce_min_value(:)
    real(kind=r_tran),      allocatable :: min_value(:)
    logical(kind=l_def),    allocatable :: log_space(:)
    logical(kind=l_def),    allocatable :: reversible(:)
    integer(kind=i_def),    allocatable :: ffsl_splitting(:)
    integer(kind=i_def),    allocatable :: ffsl_vertical_order(:)

    ! Find or create this config's collection
    nullify(collection)
    item => find_registry_item(config%name())
    if (associated(item)) then
      select type(payload => item%payload)
      type is (transport_registry_entry_type)
        collection => payload%collection
      end select
      call collection%clear()
    else
      allocate(collection)
      collection = transport_metadata_collection_type()
      registry_entry%config_name = trim(config%name())
      registry_entry%collection => collection
      call registry_of_collections%insert_item(registry_entry)
    end if

    ! Extract transport metadata from the config
    profile_size            = config%transport%profile_size()
    field_names             = config%transport%field_names()
    equation_form           = config%transport%equation_form()
    splitting               = config%transport%splitting()
    scheme                  = config%transport%scheme()
    horizontal_method       = config%transport%horizontal_method()
    vertical_method         = config%transport%vertical_method()
    horizontal_monotone     = config%transport%horizontal_monotone()
    vertical_monotone       = config%transport%vertical_monotone()
    vertical_monotone_order = config%transport%vertical_monotone_order()
    special_edges_monotone  = config%transport%special_edges_monotone()
    enforce_min_value       = config%transport%enforce_min_value()
    min_value               = real(config%transport%min_value(), r_tran)
    log_space               = config%transport%log_space()
    reversible              = config%transport%reversible()
    ffsl_splitting          = config%transport%ffsl_splitting()
    ffsl_vertical_order     = config%transport%ffsl_vertical_order()

    ! Set the field names for the transport_metadata_collection
    call collection%set_field_names(field_names(1:profile_size),               &
                                    config%transport%dry_field_name())

    ! Loop over each field in the profile and set up its transport metadata
    do i = 1, profile_size

      write(log_scratch_space,'(3A)') 'Setting up ', trim(field_names(i)),     &
                                      ' transport metadata'
      call log_event(log_scratch_space, LOG_LEVEL_DEBUG)

      transport_metadata = transport_metadata_type( field_names(i),            &
                                                    equation_form(i),          &
                                                    splitting(i),              &
                                                    scheme(i),                 &
                                                    horizontal_method(i),      &
                                                    vertical_method(i),        &
                                                    horizontal_monotone(i),    &
                                                    vertical_monotone(i),      &
                                                    vertical_monotone_order(i),&
                                                    special_edges_monotone(i), &
                                                    enforce_min_value(i),      &
                                                    min_value(i),              &
                                                    log_space(i),              &
                                                    reversible(i),             &
                                                    ffsl_splitting(i),         &
                                                    ffsl_vertical_order(i) )

      call collection%set_transport_metadata(transport_metadata)

    end do

  end subroutine init_transport_metadata_collection

  !> @brief Returns the transport metadata collection of a config object
  !> @param[in] config  Application namelist configuration object
  !> @return    The collection that was built for the name of the config
  function get_transport_metadata_collection(config) result(collection)

    implicit none

    type(config_type), intent(in) :: config

    type(transport_metadata_collection_type), pointer :: collection
    type(linked_list_item_type),              pointer :: item

    nullify(collection)
    item => find_registry_item(config%name())

    if (.not. associated(item)) then
      write(log_scratch_space, '(3A)')                                         &
        'No transport metadata collection exists for config "',                &
        trim(config%name()), '"'
      call log_event(log_scratch_space, LOG_LEVEL_ERROR)
    end if

    select type(payload => item%payload)
    type is (transport_registry_entry_type)
      collection => payload%collection
    end select

  end function get_transport_metadata_collection

  !> @brief Returns the transport metadata of a field for a config object
  !> @param[in] config  Application namelist configuration object
  !> @param[in] fname   Name of field (or group of fields) to get
  function get_transport_metadata(config, fname) result(metadata)

    implicit none

    type(config_type), intent(in) :: config
    character(len=*),  intent(in) :: fname

    type(transport_metadata_type),            pointer :: metadata
    type(transport_metadata_collection_type), pointer :: collection

    collection => get_transport_metadata_collection(config)
    metadata => collection%get_transport_metadata(fname)

  end function get_transport_metadata

  !> @brief Removes the transport metadata collection of a config object
  !> @param[in] config  Application namelist configuration object
  subroutine final_transport_metadata_collection(config)

    implicit none

    type(config_type), intent(in) :: config

    type(linked_list_item_type), pointer :: item

    item => find_registry_item(config%name())

    if (associated(item)) then
      select type(payload => item%payload)
      type is (transport_registry_entry_type)
        call payload%collection%clear()
        deallocate(payload%collection)
      end select
      call registry_of_collections%remove_item(item)
    end if

  end subroutine final_transport_metadata_collection

  !> @brief Finds the registry item for a config name, null if not registered
  !> @param[in] config_name  Name of the config object
  function find_registry_item(config_name) result(found)

    implicit none

    character(len=*), intent(in) :: config_name

    type(linked_list_item_type), pointer :: found
    type(linked_list_item_type), pointer :: loop

    nullify(found)
    loop => registry_of_collections%get_head()

    do while (associated(loop))
      select type(payload => loop%payload)
      type is (transport_registry_entry_type)
        if (trim(payload%config_name) == trim(config_name)) then
          found => loop
          exit
        end if
      end select
      loop => loop%next
    end do

  end function find_registry_item

  !-----------------------------------------------------------------------------
  ! Construct the transport metadata collection
  !-----------------------------------------------------------------------------
  !> Function to construct a transport metadata collection

  function transport_metadata_collection_constructor() result(self)

    implicit none

    type(transport_metadata_collection_type) :: self

    self%metadata_list = linked_list_type()

  end function transport_metadata_collection_constructor


  !-----------------------------------------------------------------------------
  ! Get a metadata object
  !-----------------------------------------------------------------------------
  !> Function to get an instance of a transport_metadata from the linked list
  !> @param[in] fname Name of field (or group of fields) to get
  function get_collection_metadata( self,          &
                                    fname ) result(transport_metadata)

    implicit none

    class(transport_metadata_collection_type), intent(inout) :: self
    character(len=*),                          intent(in)    :: fname

    type(transport_metadata_type), pointer :: transport_metadata

    integer(i_def) :: i_name

    nullify(transport_metadata)

    if (allocated(self%field_names)) then
      if (.not.(any(trim(fname) == self%field_names))) then
        write(log_scratch_space, "(5A,*(A,:,', '))")                        &
        "Transport metadata (", trim(fname), ") is not defined in LFRic.",  &
        new_line("A"), "Available metadata types are: ",                    &
        (trim(self%field_names(i_name)), i_name = 1, size(self%field_names))
        call log_event(log_scratch_space, LOG_LEVEL_ERROR)
      end if
    end if

    transport_metadata => get_existing_metadata( self, fname )

  end function get_collection_metadata

  !-----------------------------------------------------------------------------
  ! Create a metadata object
  !-----------------------------------------------------------------------------
  !> Function to set an instance of a transport_metadata type in the linked list
  !> or create it if it doesn't exist
  !> @param[in] transport_metadata   Metadata object to store
  subroutine set_transport_metadata( self,  transport_metadata )

    implicit none

    class(transport_metadata_collection_type), intent(inout) :: self
    type(transport_metadata_type),             intent(in)    :: transport_metadata

    call self%metadata_list%insert_item(transport_metadata)

  end subroutine set_transport_metadata

  !> @brief Stores the field names and the dry reference field name
  !> @param[in,out] self           The transport metadata collection
  !> @param[in]     field_names    Names of the fields (or field groups)
  !> @param[in]     dry_field_name Name of the dry reference field
  subroutine set_field_names(self, field_names, dry_field_name)

    implicit none

    class(transport_metadata_collection_type), intent(inout) :: self
    character(len=*),                          intent(in)    :: field_names(:)
    character(len=*),                          intent(in)    :: dry_field_name

    if (allocated(self%field_names)) deallocate(self%field_names)
    allocate(self%field_names(size(field_names)))
    self%field_names = field_names
    self%dry_field_name = dry_field_name

  end subroutine set_field_names

  !> @brief Finds the index of the designated dry reference field
  !> @param[in] self  The transport metadata collection
  !> @return          Index of the dry field in the list of field names
  function get_dry_config_index(self) result(dry_config_index)

    implicit none

    class(transport_metadata_collection_type), intent(in) :: self

    integer(kind=i_def) :: dry_config_index
    integer(kind=i_def) :: i

    dry_config_index = 0
    if (allocated(self%field_names)) then
      do i = 1, size(self%field_names)
        if (trim(self%field_names(i)) == trim(self%dry_field_name)) then
          dry_config_index = i
          exit
        end if
      end do
    end if

    if (dry_config_index == 0) then
      write(log_scratch_space, '(2A)') &
        'transport_utils: Cannot find config for ', trim(self%dry_field_name)
      call log_event(log_scratch_space, LOG_LEVEL_ERROR)
    end if

  end function get_dry_config_index

  !> @brief Returns the stored indices of the unique split step fractions
  !> @param[in]  self           The transport metadata collection
  !> @param[out] fraction_idxs  The indices, unallocated if not yet stored
  subroutine get_fraction_idxs(self, fraction_idxs)

    implicit none

    class(transport_metadata_collection_type), intent(in)  :: self
    integer(kind=i_def), allocatable,          intent(out) :: fraction_idxs(:)

    if (allocated(self%fraction_idxs)) fraction_idxs = self%fraction_idxs

  end subroutine get_fraction_idxs

  !> @brief Stores the indices of the unique split step fractions
  !> @param[in,out] self           The transport metadata collection
  !> @param[in]     fraction_idxs  The indices to store
  subroutine set_fraction_idxs(self, fraction_idxs)

    implicit none

    class(transport_metadata_collection_type), intent(inout) :: self
    integer(kind=i_def),                       intent(in)    :: fraction_idxs(:)

    if (allocated(self%fraction_idxs)) deallocate(self%fraction_idxs)
    allocate(self%fraction_idxs, source=fraction_idxs)

  end subroutine set_fraction_idxs

  !> @brief Returns whether the shifted mesh is needed, if it has been stored
  !> @param[in]  self    The transport metadata collection
  !> @param[out] stored  Whether a value has been stored yet
  !> @return             Whether the shifted mesh is needed
  function get_need_shifted_mesh(self, stored) result(need_shifted_mesh)

    implicit none

    class(transport_metadata_collection_type), intent(in)  :: self
    logical(kind=l_def),                       intent(out) :: stored

    logical(kind=l_def) :: need_shifted_mesh

    stored = allocated(self%need_shifted_mesh)
    need_shifted_mesh = .false.
    if (stored) need_shifted_mesh = self%need_shifted_mesh

  end function get_need_shifted_mesh

  !> @brief Stores whether the shifted mesh is needed
  !> @param[in,out] self               The transport metadata collection
  !> @param[in]     need_shifted_mesh  Whether the shifted mesh is needed
  subroutine set_need_shifted_mesh(self, need_shifted_mesh)

    implicit none

    class(transport_metadata_collection_type), intent(inout) :: self
    logical(kind=l_def),                       intent(in)    :: need_shifted_mesh

    if (.not. allocated(self%need_shifted_mesh)) allocate(self%need_shifted_mesh)
    self%need_shifted_mesh = need_shifted_mesh

  end subroutine set_need_shifted_mesh

  !-----------------------------------------------------------------------------
  ! Clear the transport metadata collection
  !-----------------------------------------------------------------------------
  !> Function to clear all items from the transport metadata collection
  !> linked list
  subroutine clear(self)

    implicit none

    class(transport_metadata_collection_type), intent(inout) :: self

    call self%metadata_list%clear()
    if (allocated(self%field_names)) deallocate(self%field_names)
    if (allocated(self%fraction_idxs)) deallocate(self%fraction_idxs)
    if (allocated(self%need_shifted_mesh)) deallocate(self%need_shifted_mesh)
    self%dry_field_name = ''
    if (allocated(self%dummy_for_gnu)) deallocate(self%dummy_for_gnu)

  end subroutine clear


  !-----------------------------------------------------------------------------
  ! transport_metadata_collection destructor
  !-----------------------------------------------------------------------------

  subroutine transport_metadata_collection_destructor(self)

    implicit none

    type (transport_metadata_collection_type), intent(inout) :: self

    call self%clear()

  end subroutine transport_metadata_collection_destructor


  !------------------------------------------------------------------------------
  ! Private function (not accessible through the API - and only called from within
  ! this module) to scan the transport metadata collection for transport metadata with the
  ! given name and return a pointer to it. A null pointer is returned if the
  ! requested transport metadata does not exist.
  !
  ! param[in] fname Name of the field (or field group) to find
  ! return <pointer> Pointer to transport metadata object or null()
  function get_existing_metadata( self, &
                                  fname ) result(instance)

    implicit none

    class(transport_metadata_collection_type) :: self
    character(len=*),              intent(in) :: fname

    type(transport_metadata_type), pointer :: instance

    type(linked_list_item_type), pointer :: loop

    ! Point to head of the metadata linked list
    loop => self%metadata_list%get_head()

    ! Loop through the linked list
    do
      if ( .not. associated(loop) ) then
        ! Have reach the end of the list so either
        ! the list is empty or at the end of list.
        instance => null()

        loop => self%metadata_list%get_tail()
        call log_event('Unable to match metadata name', LOG_LEVEL_ERROR)
      end if

      ! Need to 'cast' the payload as the specific
      ! linked list data type, i.e. transport_metadata_type,
      ! before we can use it.
      select type(listmetadata => loop%payload)
      type is (transport_metadata_type)
        ! Check the properties of the payload in the current item
        ! to see if its the one being requested.
        if ( trim(fname) == trim(listmetadata%get_name()) ) then
          instance => listmetadata
          exit
        end if
      end select

      loop => loop%next
    end do

    nullify(loop)

  end function get_existing_metadata

end module transport_metadata_collection_mod
