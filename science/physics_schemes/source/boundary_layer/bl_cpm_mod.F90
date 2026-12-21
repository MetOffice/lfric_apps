! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************

module bl_cpm_mod

use um_types,             only: real_umphys, r_bl
use, intrinsic :: iso_fortran_env, only: real32
use water_constants_mod,  only: hcapv, hcapw, hcapi, L_con_ref, L_fus_ref, tm
use planet_constants_mod, only: cpd => cp, cp_bl
use blayer_config_mod,    only: bl_cp_none,                        &
                                bl_cp_dry,                         &
                                bl_cp_moist

implicit none

! Coefficients at real_umphys precision (for buoy_tq 64b)
public :: cpv_cpm, cl_cpm, ci_cpm
! Coefficients at r_bl precision (for bdy_impl3, kmkhz_9c)
public :: cpv_cpm_bl, cl_cpm_bl, ci_cpm_bl
! Coefficients at real32 precision (for buoy_tq 32b)
public :: cpv_cpm_32b, cl_cpm_32b, ci_cpm_32b
! Latent heats extrapolated to 0 K, consistent with the heat capacities
public :: L_con_0, L_fus_0, L_sub_0
public :: L_con_0_bl, L_fus_0_bl, L_sub_0_bl
public :: L_con_0_32b, L_fus_0_32b, L_sub_0_32b
! Switch to include moisture loading (1+qt) in grcp_moist numerator
public :: bl_mload_switch
public :: set_bl_cp_coeffs

real(kind=real_umphys) :: cpv_cpm = 0.0_real_umphys
real(kind=real_umphys) :: cl_cpm  = 0.0_real_umphys
real(kind=real_umphys) :: ci_cpm  = 0.0_real_umphys

real(kind=r_bl) :: cpv_cpm_bl = 0.0_r_bl
real(kind=r_bl) :: cl_cpm_bl  = 0.0_r_bl
real(kind=r_bl) :: ci_cpm_bl  = 0.0_r_bl

real(real32) :: cpv_cpm_32b = 0.0
real(real32) :: cl_cpm_32b  = 0.0
real(real32) :: ci_cpm_32b  = 0.0

! Latent heats default to the 'none' values, as set_bl_cp_coeffs is only called
! when the UM boundary layer scheme is in use
real(kind=real_umphys) :: L_con_0 = L_con_ref
real(kind=real_umphys) :: L_fus_0 = L_fus_ref
real(kind=real_umphys) :: L_sub_0 = L_con_ref + L_fus_ref

real(kind=r_bl) :: L_con_0_bl = real(L_con_ref, r_bl)
real(kind=r_bl) :: L_fus_0_bl = real(L_fus_ref, r_bl)
real(kind=r_bl) :: L_sub_0_bl = real(L_con_ref + L_fus_ref, r_bl)

real(real32) :: L_con_0_32b = real(L_con_ref, real32)
real(real32) :: L_fus_0_32b = real(L_fus_ref, real32)
real(real32) :: L_sub_0_32b = real(L_con_ref + L_fus_ref, real32)

real(kind=r_bl) :: bl_mload_switch = 0.0_r_bl

contains

subroutine set_bl_cp_coeffs(bl_mode)

integer, intent(in) :: bl_mode

select case (bl_mode)
  case (bl_cp_none)
    cpv_cpm        = 0.0_real_umphys
    cl_cpm         = 0.0_real_umphys
    ci_cpm         = 0.0_real_umphys
    cpv_cpm_bl     = 0.0_r_bl
    cl_cpm_bl      = 0.0_r_bl
    ci_cpm_bl      = 0.0_r_bl
    cpv_cpm_32b    = 0.0
    cl_cpm_32b     = 0.0
    ci_cpm_32b     = 0.0
    bl_mload_switch = 0.0_r_bl
  case (bl_cp_dry)
    cpv_cpm        = cpd
    cl_cpm         = cpd
    ci_cpm         = cpd
    cpv_cpm_bl     = cp_bl
    cl_cpm_bl      = cp_bl
    ci_cpm_bl      = cp_bl
    cpv_cpm_32b    = real(cpd, real32)
    cl_cpm_32b     = real(cpd, real32)
    ci_cpm_32b     = real(cpd, real32)
    bl_mload_switch = 0.0_r_bl
  case (bl_cp_moist)
    cpv_cpm        = hcapv
    cl_cpm         = hcapw
    ci_cpm         = hcapi
    cpv_cpm_bl     = real(hcapv, r_bl)
    cl_cpm_bl      = real(hcapw, r_bl)
    ci_cpm_bl      = real(hcapi, r_bl)
    cpv_cpm_32b    = real(hcapv, real32)
    cl_cpm_32b     = real(hcapw, real32)
    ci_cpm_32b     = real(hcapi, real32)
    bl_mload_switch = 1.0_r_bl
  case default
    cpv_cpm        = 0.0_real_umphys
    cl_cpm         = 0.0_real_umphys
    ci_cpm         = 0.0_real_umphys
    cpv_cpm_bl     = 0.0_r_bl
    cl_cpm_bl      = 0.0_r_bl
    ci_cpm_bl      = 0.0_r_bl
    cpv_cpm_32b    = 0.0
    cl_cpm_32b     = 0.0
    ci_cpm_32b     = 0.0
    bl_mload_switch = 0.0_r_bl
end select

! L(T) = L_0 - (c_a - c_b) * T, with L_0 = L_ref + (c_a - c_b) * tm
L_con_0 = L_con_ref + (cl_cpm - cpv_cpm) * tm
L_fus_0 = L_fus_ref + (ci_cpm - cl_cpm) * tm
L_sub_0 = L_con_0 + L_fus_0

L_con_0_bl = real(L_con_0, r_bl)
L_fus_0_bl = real(L_fus_0, r_bl)
L_sub_0_bl = real(L_sub_0, r_bl)

L_con_0_32b = real(L_con_0, real32)
L_fus_0_32b = real(L_fus_0, real32)
L_sub_0_32b = real(L_sub_0, real32)

end subroutine set_bl_cp_coeffs

end module bl_cpm_mod
