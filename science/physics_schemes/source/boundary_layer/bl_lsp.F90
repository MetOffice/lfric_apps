! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************
!  Purpose: Convert temperature from liquid ice to liquid, and convert
!           the vapour+liquid+ice variable (Q) to vapour+liquid. This
!           subroutine is used if the mixed phase precipitation scheme
!           is selected and a full boundary layer treatment is not
!           performed.

!  Code Owner: Please refer to the UM file CodeOwners.txt
! This file belongs in section: boundary_layer

module bl_lsp_mod

use um_types, only: real_umphys

implicit none

character(len=*), parameter, private :: ModuleName = 'BL_LSP_MOD'
contains

subroutine bl_lsp( bl_levels,qcf,q,t,qcl,cpm )

use atm_fields_bounds_mod, only: tdims
use bl_cpm_mod, only: cpv_cpm, ci_cpm
use constants_mod, only: r_def
use bl_cpm_mod, only: L_sub_0
use yomhook, only: lhook, dr_hook
use parkind1, only: jprb, jpim
implicit none

integer, intent(in) ::                                                         &
  bl_levels             ! in   Number of boundary layer levels

real(kind=real_umphys), intent(in out) ::                                      &
  qcf(tdims%i_start:tdims%i_end,                                               &
      bl_levels),                                                              &
                                 ! INOUT Ice water content
  q(tdims%i_start:tdims%i_end,                                                 &
    bl_levels),                                                                &
                                 ! INOUT
!                                  in    Vapour+liquid+ice content
!                                  out   Vapour+liquid content
    t(tdims%i_start:tdims%i_end,                                               &
      bl_levels),                                                              &
!                                  in    Liquid ice temperature
!                                  out   Liquid temperature
    cpm(tdims%i_start:tdims%i_end,                                             &
        bl_levels)
!    Moist-air heat capacity at constant pressure (J/kg/K). Maintained
!    across the scheme and updated when moisture changes phase
real(kind=real_umphys), intent(in) ::                                          &
  qcl(tdims%i_start:tdims%i_end,                                               &
      bl_levels)
                                 ! IN Cloud liquid water content
! Temporary Space
integer ::                                                                     &
        i,                                                                     &
                               ! Counter over points
        k                ! Counter over boundary layer levels
real(kind=real_umphys) :: newqcf              ! Temporary variable for QCF
real(kind=real_umphys) :: cpm_dag             ! Moist heat capacity after phase change (qcf as vapour)

integer(kind=jpim), parameter :: zhook_in  = 0
integer(kind=jpim), parameter :: zhook_out = 1
real(kind=jprb)               :: zhook_handle

character(len=*), parameter :: RoutineName='BL_LSP'

if (lhook) call dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)
!$OMP PARALLEL do DEFAULT(none) SCHEDULE(STATIC)                               &
!$OMP          private(i,k,newqcf,cpm_dag)                                     &
!$OMP          SHARED(bl_levels,tdims,q,qcf,t,qcl,cpm,                         &
!$OMP                 cpv_cpm,ci_cpm,L_sub_0)
do k = 1, bl_levels
  do i = tdims%i_start, tdims%i_end
    ! cpm(i,k) on entry is the moist heat capacity BEFORE removing ice
    ! from q (q here = QW = qv + qcl + qcf, so cpv_cpm*q = cpv*(qv+qcl+qcf)).
    ! Convert Q (vapour+liquid+ice) to (vapour+liquid)
    q(i,k)=q(i,k)-qcf(i,k)
    ! Check that Q is not negative
    if (q(i,k)  <   0.0) then
      ! Evaporate ice to keep Q positive, but don't let ice go negative
      ! itself
      newqcf=max(qcf(i,k)+q(i,k),0.0)
      q(i,k)=q(i,k)+(qcf(i,k)-newqcf)
      qcf(i,k)=newqcf
    end if
    ! Since q+qcf is conserved by the above (ice moved between q and
    ! qcf only), and other species are unchanged by this routine, the
    ! moist heat capacity after removing ice from q can be derived as
    ! a delta from the maintained "before" value
    cpm_dag = cpm(i,k) + (ci_cpm - cpv_cpm) * qcf(i,k)
    ! Adjust T from T liquid ice to T liquid
    t(i,k) = t(i,k)                                                            &
             + real( real(L_sub_0, r_def) / real(cpm_dag, r_def),              &
                     real_umphys ) * qcf(i,k)                                  &
             + ((cpm(i,k) - cpm_dag)/cpm_dag) * t(i,k)
    ! Persist the updated moist heat capacity for downstream use
    cpm(i,k) = cpm_dag
  end do
end do
!$OMP end PARALLEL do
! End the subroutine
if (lhook) call dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)
return
end subroutine bl_lsp
end module bl_lsp_mod
