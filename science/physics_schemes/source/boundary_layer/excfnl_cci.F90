! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************
!  subroutine EXCFNL_CCI---------------------------------------------

!  Purpose: Compute Compressed Index

!  Code Description:
!    Language: FORTRAN 95
!    This code is written to UMDP3 programming standards.

!  Documentation: UMDP No.24

!  Code Owner: Please refer to the UM file CodeOwners.txt
! This file belongs in section: boundary_layer
!--------------------------------------------------------------------
module excfnl_cci_mod

use um_types, only: real_umphys

implicit none

character(len=*), parameter, private :: ModuleName = 'EXCFNL_CCI_MOD'
contains

subroutine excfnl_cci (                                                        &
 c_len, to_do, ind_todo                                                        &
 )

use atm_fields_bounds_mod, only: pdims
USE vernier_mod, ONLY: vernier_start, vernier_stop, vik
USE vernier_timing_mod, ONLY: lprof_physics
implicit none

integer, intent(in out) :: c_len
logical, intent(in out) :: to_do(pdims%i_end*pdims%j_end)
integer, intent(in out) :: ind_todo(pdims%i_end*pdims%j_end)

! local variables
integer                      :: n,m

INTEGER(KIND=vik) :: vnr_handle_1

character(len=*), parameter :: RoutineName='EXCFNL_CCI'

IF (lprof_physics) CALL vernier_start(vnr_handle_1, ModuleName//':'//RoutineName)
m = 0
!          Compress index for main loops
!CDIR Nodep
do n = 1, c_len
  if (to_do(n)) then
    m=m+1
    to_do(m)    = to_do(n)
    ind_todo(m) = ind_todo(n)
  end if
end do
c_len = m

IF (lprof_physics) CALL vernier_stop(vnr_handle_1)
return

end subroutine excfnl_cci
end module excfnl_cci_mod