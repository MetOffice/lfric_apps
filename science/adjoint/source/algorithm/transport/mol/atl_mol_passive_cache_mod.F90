!-----------------------------------------------------------------------------
! (c) Crown copyright 2026 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------

!> @brief EXPERIMENTAL: reuse of passive (linearisation-state) MoL fields
!>        across the reverse Runge-Kutta stages of one adjoint MoL call.
!> @details With transport_efficiency, every reverse stage and substep of an
!>          adjoint MoL call uses the same stored linearisation field, wind
!>          and direction, so the passive reconstructions and their larger-halo
!>          copies are identical at every stage. The adjoint_passive_cache
!>          namelist switch opts into reuse between atl_passive_cache_begin
!>          and atl_passive_cache_end. Reuse requires the same linearisation
!>          field, wind and direction. The first few reuses
!>          on each rank are checked against a fresh recomputation and any
!>          difference is a fatal error.
module atl_mol_passive_cache_mod

  use constants_mod, only: i_def, l_def, r_def
  use field_mod,     only: field_type, field_proxy_type
  use log_mod,       only: log_event, log_scratch_space, &
                           LOG_LEVEL_ERROR, LOG_LEVEL_INFO

  implicit none

  private

  !> Number of cache reuses per entry and rank checked by recomputation
  integer(kind=i_def), parameter :: max_checks = 20_i_def

  type, public :: atl_passive_cache_type
    logical(kind=l_def)                    :: valid      = .false.
    logical(kind=l_def)                    :: halo_valid = .false.
    real(kind=r_def),    pointer           :: key_field(:) => null()
    real(kind=r_def),    pointer           :: key_wind(:)  => null()
    integer(kind=i_def)                    :: key_direction = -1_i_def
    integer(kind=i_def)                    :: n_checked     = 0_i_def
    character(len=8)                       :: label = ''
    type(field_type)                       :: recon
    type(field_type)                       :: recon_big_halo
    type(field_type)                       :: wind_big_halo
    type(field_type)                       :: wind_h
    type(field_type)                       :: wind_v
  end type atl_passive_cache_type

  type(atl_passive_cache_type), public, target, save :: w3_passive_cache
  type(atl_passive_cache_type), public, target, save :: wt_passive_cache

  logical(kind=l_def), save :: enabled = .false.

  public :: atl_passive_cache_begin
  public :: atl_passive_cache_end
  public :: atl_passive_cache_lookup
  public :: atl_passive_cache_should_check
  public :: atl_passive_cache_check_identical

contains

  !> @brief Enable the cache for the reverse stage loop of one MoL call.
  subroutine atl_passive_cache_begin()
    implicit none
    w3_passive_cache%label = 'W3'
    wt_passive_cache%label = 'Wtheta'
    call invalidate( w3_passive_cache )
    call invalidate( wt_passive_cache )
    enabled = .true.
  end subroutine atl_passive_cache_begin

  !> @brief Disable and invalidate the cache at the end of one MoL call.
  subroutine atl_passive_cache_end()
    implicit none
    enabled = .false.
    call invalidate( w3_passive_cache )
    call invalidate( wt_passive_cache )
  end subroutine atl_passive_cache_end

  !> @brief Find whether a cache entry can be used and reused.
  !> @param[in,out] cache      Cache entry
  !> @param[in]     ls_field   Linearisation-state field the entry derives from
  !> @param[in]     ls_wind    Linearisation-state wind the entry derives from
  !> @param[in]     direction  Transport direction
  !> @param[in]     allowed    Whether the caller permits caching for this call
  !> @param[out]    use_cache  Whether to store the passive fields in the entry
  !> @param[out]    hit        Whether the entry already holds valid fields
  subroutine atl_passive_cache_lookup( cache, ls_field, ls_wind, direction, &
                                       allowed, use_cache, hit )
    implicit none
    type(atl_passive_cache_type), intent(inout) :: cache
    type(field_type),             intent(in)    :: ls_field
    type(field_type),             intent(in)    :: ls_wind
    integer(kind=i_def),          intent(in)    :: direction
    logical(kind=l_def),          intent(in)    :: allowed
    logical(kind=l_def),          intent(out)   :: use_cache
    logical(kind=l_def),          intent(out)   :: hit

    type(field_proxy_type) :: field_proxy, wind_proxy

    use_cache = ( enabled .and. allowed )
    hit = .false.
    if ( .not. use_cache ) then
      call invalidate( cache )
      return
    end if

    field_proxy = ls_field%get_proxy()
    wind_proxy  = ls_wind%get_proxy()

    if ( cache%valid ) then
      hit = ( associated(cache%key_field, field_proxy%data) .and. &
              associated(cache%key_wind, wind_proxy%data)   .and. &
              cache%key_direction == direction )
    end if

    if ( .not. hit ) then
      call invalidate( cache )
      cache%key_field => field_proxy%data
      cache%key_wind  => wind_proxy%data
      cache%key_direction = direction
    end if

  end subroutine atl_passive_cache_lookup

  !> @brief Whether this cache reuse should be checked by recomputation.
  !> @param[in,out] cache  Cache entry
  !> @return        check  True for the first max_checks reuses on this rank
  function atl_passive_cache_should_check( cache ) result( check )
    implicit none
    type(atl_passive_cache_type), intent(inout) :: cache
    logical(kind=l_def) :: check

    check = ( cache%n_checked < max_checks )
    if ( check ) cache%n_checked = cache%n_checked + 1_i_def
  end function atl_passive_cache_should_check

  !> @brief Abort unless two fields have bitwise-identical owned dofs.
  !> @param[in] cache     Cache entry being checked (for reporting)
  !> @param[in] cached    Field held in the cache
  !> @param[in] fresh     Freshly computed equivalent field
  !> @param[in] name      Name of the checked quantity (for reporting)
  subroutine atl_passive_cache_check_identical( cache, cached, fresh, name )
    implicit none
    type(atl_passive_cache_type), intent(in) :: cache
    type(field_type),             intent(in) :: cached
    type(field_type),             intent(in) :: fresh
    character(len=*),             intent(in) :: name

    type(field_proxy_type) :: cached_proxy, fresh_proxy
    integer(kind=i_def)    :: last_dof_owned
    real(kind=r_def)       :: max_diff

    cached_proxy = cached%get_proxy()
    fresh_proxy  = fresh%get_proxy()
    last_dof_owned = cached_proxy%vspace%get_last_dof_owned()

    if ( last_dof_owned /= fresh_proxy%vspace%get_last_dof_owned() ) then
      write( log_scratch_space, '(A)' ) 'ATL passive cache: ' //            &
          trim(cache%label) // ' ' // name // ' function spaces differ'
      call log_event( log_scratch_space, LOG_LEVEL_ERROR )
    end if

    if ( last_dof_owned > 0 ) then
      max_diff = maxval( abs( cached_proxy%data(1:last_dof_owned) -          &
                              fresh_proxy%data(1:last_dof_owned) ) )
    else
      max_diff = 0.0_r_def
    end if

    if ( max_diff /= 0.0_r_def ) then
      write( log_scratch_space, '(A,ES12.4)' ) 'ATL passive cache: ' //     &
          trim(cache%label) // ' ' // name //                               &
          ' differs from recomputation, max abs diff = ', max_diff
      call log_event( log_scratch_space, LOG_LEVEL_ERROR )
    end if

    if ( cache%n_checked == max_checks ) then
      write( log_scratch_space, '(A,I0,A)' ) 'ATL passive cache: ' //       &
          trim(cache%label) // ' ' // name // ' identical in ',             &
          max_checks, ' checked reuses'
      call log_event( log_scratch_space, LOG_LEVEL_INFO )
    end if

  end subroutine atl_passive_cache_check_identical

  subroutine invalidate( cache )
    implicit none
    type(atl_passive_cache_type), intent(inout) :: cache
    cache%valid      = .false.
    cache%halo_valid = .false.
    cache%key_direction = -1_i_def
    nullify( cache%key_field, cache%key_wind )
  end subroutine invalidate

end module atl_mol_passive_cache_mod
