#ifndef VERNIER
! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************

MODULE vernier_mod

USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_LONG
IMPLICIT NONE
PRIVATE

INTEGER, PARAMETER :: vik = C_LONG

PUBLIC :: vernier_start, vernier_stop, vik

CONTAINS

SUBROUTINE vernier_start(hash_in, region_name)

CHARACTER(LEN=*), INTENT(IN) :: region_name
INTEGER(KIND=vik), INTENT(IN) :: hash_in

RETURN
END SUBROUTINE vernier_start

SUBROUTINE vernier_stop(hash_in)
INTEGER(KIND=vik), INTENT(IN) :: hash_in

RETURN
END SUBROUTINE vernier_stop

END MODULE vernier_mod
#endif
