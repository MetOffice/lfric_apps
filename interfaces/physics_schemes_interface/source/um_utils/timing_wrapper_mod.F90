!-----------------------------------------------------------------------------
! (C) Crown copyright Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
!> @brief Wrapper around the LFRic Core timing_mod initialisation and
!>        finalisation.
!> @details This module provides runtime-configurable per-component LPROF
!>          flags so dependency repositories (e.g. jules, casim, socrates,
!>          ukca) can switch their profiler calipers on and off in the same way
!>          as the UM. Support for further profilers can be added alongside
!>          VERNIER.
module timing_wrapper_mod

  use timing_mod, only: core_init_timing => init_timing, &
                        core_final_timing => final_timing
  use vernier_timing_mod, only: lprof_casim, lprof_jules, lprof_socrates, &
                                lprof_ukca, lprof_physics

  implicit none

  public :: init_timing, final_timing
  public :: lprof_physics, lprof_casim, lprof_jules, lprof_socrates, lprof_ukca

contains

  !> @brief Initialise timing_mod and then set the LPROF variant flags.
  !> @param[in] communicator        LFRic mpi communicator
  !> @param[in] lsubroutine_timers  Runtime logical controlling timer use
  !> @param[in] application_name    Name of the application, passed to timing_mod
  !> @param[in] timer_output_path   Timer output path, passed to timing_mod
  subroutine init_timing( communicator, lsubroutine_timers, &
                                application_name, timer_output_path )

    use lfric_mpi_mod, only: lfric_comm_type

    implicit none

    type( lfric_comm_type ), intent(in) :: communicator
    logical,                 intent(in) :: lsubroutine_timers
    character(*),            intent(in) :: application_name
    character(*),            intent(in) :: timer_output_path

    call core_init_timing( communicator, lsubroutine_timers, &
                           application_name, timer_output_path )

#ifdef VERNIER
    lprof_casim    = .false.
    lprof_jules    = .false.
    lprof_socrates = .false.
    lprof_ukca     = .false.
    lprof_physics  = .false.
#endif

  end subroutine init_timing

  !> @brief Turn off the LPROF variant flags and finalise timing_mod.
  !> @param[in] application_name  Name of the application, passed to timing_mod
  subroutine final_timing( application_name )

    implicit none

    character(*), intent(in) :: application_name

#ifdef VERNIER
    lprof_casim    = .false.
    lprof_jules    = .false.
    lprof_socrates = .false.
    lprof_ukca     = .false.
    lprof_physics  = .false.
#endif

    call core_final_timing( application_name )

  end subroutine final_timing

end module timing_wrapper_mod


