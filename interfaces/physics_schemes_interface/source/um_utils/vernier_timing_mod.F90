!-----------------------------------------------------------------------------
! (C) Crown copyright Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
!> @brief Per-component LPROF flags controlling which components are profiled.
!> @details With VERNIER defined the flags are runtime variables, set by
!>          timing_wrapper_mod. Otherwise they are constant .false.
module vernier_timing_mod

  implicit none

  public

#ifdef VERNIER
  ! Set at runtime by init_timing
  logical :: lprof_casim    = .false.
  logical :: lprof_jules    = .false.
  logical :: lprof_socrates = .false.
  logical :: lprof_ukca     = .false.
  logical :: lprof_physics  = .false.
#else
  logical, parameter :: lprof_casim = .false.
  logical, parameter :: lprof_jules = .false.
  logical, parameter :: lprof_socrates = .false.
  logical, parameter :: lprof_ukca = .false.
  logical, parameter :: lprof_physics = .false.
#endif

end module vernier_timing_mod
