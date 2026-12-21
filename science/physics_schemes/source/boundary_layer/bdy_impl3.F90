! *****************************COPYRIGHT******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! ******************************COPYRIGHT******************************
!  Subroutine BDY_IMPL3

!  Purpose: Calculate downward sweep of matrix for increments to
!           U, V, T and Q in the boundary layer for the
!           unconditionally stable and non-oscillatory numerical solver

!  Programming standard: UMDP3

!  Documentation: UMDP24

!  Code Owner: Please refer to the UM file CodeOwners.txt
! This file belongs in section: boundary_layer
!---------------------------------------------------------------------
module bdy_impl3_mod

use um_types, only: r_bl

implicit none

character(len=*), parameter, private :: ModuleName = 'BDY_IMPL3_MOD'
contains

subroutine bdy_impl3 (                                                         &
! in levels/switches
 bl_levels, l_correct,                                                         &
! in fields
 q,qcl,qcf,qrain,qgraupel,q_latest,qcl_latest,qcf_latest,                      &
 qrain_latest,qgraupel_latest,t,t_latest,                                      &
 dtrdz_charney_grid,rhokh,                                                     &
 rdz_charney_grid,gamma1,gamma2,gamma_in,                                      &
 r_theta_levels, r_rho_levels, k_blend_tq,                                     &
! INOUT fields
 fqw,ftl,dqw,dtl,                                                              &
! out fields
 dqw_nt,dtl_nt,qw,tl,ct_ctq,dqw1_1,dtl1_1,ctctq1_1                             &
 )

use atm_fields_bounds_mod, only: pdims, tdims, tdims_l
use bl_option_mod, only: one
use planet_constants_mod, only: cp_bl
use bl_cpm_mod, only: cpv_cpm_bl, cl_cpm_bl, ci_cpm_bl
use bl_cpm_mod, only: L_con_0_bl, L_sub_0_bl
use model_domain_mod, only: model_type, mt_single_column
use yomhook, only: lhook, dr_hook
use parkind1, only: jprb, jpim
!$ use omp_lib, only: omp_get_max_threads

implicit none

! in arrays
logical, intent(in) ::                                                         &
 l_correct

integer, intent(in) ::                                                         &
 bl_levels,                                                                    &
         ! in No. of atmospheric levels for
         !    which boundary layer fluxes are
         !    calculated.
 k_blend_tq(pdims%i_start:pdims%i_end)
                                   ! in Theta level for blending height.

real(kind=r_bl), intent(in) ::                                                 &
 gamma1(pdims%i_start:pdims%i_end),                                            &
 gamma2(pdims%i_start:pdims%i_end),                                            &
                               ! in new scheme weights.
 gamma_in(bl_levels)          ! in standard implicit scheme weights.

real(kind=r_bl), intent(in) ::                                                 &
 r_theta_levels(tdims_l%i_start:tdims_l%i_end,                                 &
                tdims_l%k_start:bl_levels),                                    &
 r_rho_levels(tdims_l%i_start:tdims_l%i_end,                                   &
              1:bl_levels),                                                    &
                                 ! in height of rho and theta levels
 q(tdims_l%i_start:tdims_l%i_end,                                              &
   tdims_l%k_start:bl_levels),                                                 &
                                 ! in specific humidity
 qcl(tdims_l%i_start:tdims_l%i_end,                                            &
     tdims_l%k_start:bl_levels),                                               &
                                 ! in Cloud liquid water
 qcf(tdims_l%i_start:tdims_l%i_end,                                            &
     tdims_l%k_start:bl_levels),                                               &
                                 ! in Cloud ice (kg per kg air)
 qrain(tdims_l%i_start:tdims_l%i_end,                                          &
       tdims_l%k_start:bl_levels),                                             &
                                 ! in Rain water content (kg per kg air)
 qgraupel(tdims_l%i_start:tdims_l%i_end,                                       &
          tdims_l%k_start:bl_levels),                                          &
                                 ! in Graupel content (kg per kg air)
 q_latest(tdims%i_start:tdims%i_end,                                           &
          bl_levels),                                                          &
                                 ! in specific humidity
 qcl_latest(tdims%i_start:tdims%i_end,                                         &
            bl_levels),                                                        &
                                 ! in Cloud liquid water
 qcf_latest(tdims%i_start:tdims%i_end,                                         &
            bl_levels),                                                        &
                                 ! in Cloud ice (kg per kg air)
 qrain_latest(tdims%i_start:tdims%i_end,                                           &
              bl_levels),                                                      &
                                 ! in Rain water content (kg per kg air)
 qgraupel_latest(tdims%i_start:tdims%i_end,                                    &
                 bl_levels),                                                   &
                                 ! in Graupel content (kg per kg air)
 t(tdims%i_start:tdims%i_end,bl_levels),                                       &
                                 ! in temperature
                                 !    Latest estimates to time
                                 !    level n+1 values
 t_latest(tdims%i_start:tdims%i_end,                                           &
          bl_levels),                                                          &
                                 ! in temperature
 dtrdz_charney_grid(tdims%i_start:tdims%i_end,bl_levels),                      &
                                 ! in dz for bottom BL_LEVELS
 rhokh(pdims%i_start:pdims%i_end,                                              &
       bl_levels),                                                             &
                                 ! in Exchange coeff for FTL above
                                 !    surface.
 rdz_charney_grid(tdims%i_start:tdims%i_end,                                   &
                  bl_levels)
                                 ! in RDZ(,1) is the reciprocal of the
                                 ! height of level 1, i.e. of the
                                 ! middle of layer 1.  For K > 1,
                                 ! RDZ(,K) is the reciprocal
                                 ! of the vertical distance
                                 ! from level K-1 to level K.

! INOUT arrays
real(kind=r_bl), intent(in out) ::                                             &
 fqw(tdims%i_start:tdims%i_end,bl_levels),                                     &
                                 ! INOUT Flux of QW (ie., for surface,
                                 !    total evaporation). Kg/sq m/s
 ftl(tdims%i_start:tdims%i_end,bl_levels),                                     &
                                 ! INOUT Flux of TL (ie., for surface,
                                 !    H/Cp where H is sensible heat
                                 !    in W per sq m).
 dqw(tdims%i_start:tdims%i_end,bl_levels),                                     &
                                 ! INOUT BL increment to q field
 dtl(tdims%i_start:tdims%i_end,bl_levels)
                                 ! INOUT BL increment to T field

! out arrays
real(kind=r_bl), intent(out) ::                                                &
 qw(tdims%i_start:tdims%i_end, bl_levels),                                     &
                                 ! out total water
 tl(tdims%i_start:tdims%i_end, bl_levels),                                     &
                                 ! out liquid water temperature
 ct_ctq(tdims%i_start:tdims%i_end,                                             &
        bl_levels),                                                            &
                                 ! out Coefficient in T and q
                                 !     tri-diagonal implicit matrix
 dqw_nt(tdims%i_start:tdims%i_end,                                             &
        bl_levels),                                                            &
                                       ! NT incr to q field
 dtl_nt(tdims%i_start:tdims%i_end,                                             &
        bl_levels),                                                            &
                                       ! NT incr to T field
 ctctq1_1(tdims%i_start:tdims%i_end),                                          &
                                 ! out Coefficient of H*, E*
                                 !     for implicit coupling
                                 !     at level k_blend_tq
 dqw1_1(tdims%i_start:tdims%i_end),                                            &
                                 ! out Coefficient needed
                                 !     for implicit coupling
                                 !     at level k_blend_tq
 dtl1_1(tdims%i_start:tdims%i_end)
                                 ! out Coefficient needed
                                 !     for implicit coupling
                                 !     at level k_blend_tq

! LOCAL arrays

! The three set of arrays below are needed by the uncond stable
! BL numerical solver
real(kind=r_bl) ::                                                             &
  dqw1(tdims%i_start:tdims%i_end,bl_levels),                                   &
  dtl1(tdims%i_start:tdims%i_end,bl_levels),                                   &
  ctctq1(tdims%i_start:tdims%i_end,bl_levels)

real(kind=r_bl) ::                                                             &
 ct_prod(tdims%i_start:tdims%i_end)
                ! Product of coefficients in T and q matrix needed to
                ! calculate the coefficients of surface fluxes for
                ! implicit coupling at level k_blend_tq

real(kind=r_bl) ::                                                             &
  temp(tdims%i_start:tdims%i_end)
                          ! temp for pressure grid vector division

!  Local scalars :-
real(kind=r_bl) ::                                                             &
 at,                                                                           &
              ! Matrix element in "T" row in eqn P244.79.
 rbt,                                                                          &
              ! Reciprocal of BT' (eqns P244.107, 110, 113).
 am,                                                                           &
              ! Matrix element in eqn P244.80.
 rbm,                                                                          &
              ! Reciprocal of BM(') (eqns P244.81, 85, 89).
 r_sq,                                                                         &
              ! square of height variables
 rr_sq    ! 1/square of height variables

integer ::                                                                     &
 blm1,                                                                         &
              ! BL_LEVELS minus 1.
 i,                                                                            &
              ! Loop counter (horizontal field index).
 k            ! Loop counter (vertical index).

integer(kind=jpim), parameter :: zhook_in  = 0
integer(kind=jpim), parameter :: zhook_out = 1
real(kind=jprb)               :: zhook_handle

! Local variables for temperature-dependent moist heat capacity
real(kind=r_bl) :: cpm, cpm_dag

character(len=*), parameter :: RoutineName='BDY_IMPL3'

if (lhook) call dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)


blm1 = bl_levels-1

!$OMP  PARALLEL DEFAULT(none) SHARED(l_correct,bl_levels,                      &
!$OMP  blm1,tdims, dqw_nt,dtl_nt,q_latest,qcl_latest,                          &
!$OMP  gamma1,q,qcl,qcf,t_latest,t,ftl,rhokh,dtl,rdz_charney_grid,dqw,         &
!$OMP  qcf_latest,                                                             &
!$OMP  qrain,qgraupel,qrain_latest,qgraupel_latest,                            &
!$OMP  qw,tl,r_theta_levels,r_rho_levels,fqw,                                  &
!$OMP  dtrdz_charney_grid,gamma2,ct_ctq,dqw1,dtl1,ctctq1,model_type,           &
!$OMP  dqw1_1,dtl1_1,ctctq1_1,                                                 &
!$OMP  ct_prod, k_blend_tq,                                                    &
!$OMP  gamma_in,temp,                                                          &
!$OMP  cp_bl,cpv_cpm_bl,cl_cpm_bl,ci_cpm_bl,L_con_0_bl,L_sub_0_bl)             &
!$OMP  private(k,i,r_sq,rbt,cpm,cpm_dag,                                       &
!$OMP  at,am,rbm,rr_sq)

if ( l_correct ) then

!$OMP do SCHEDULE(STATIC)
  do k = 1, bl_levels
    do i = tdims%i_start, tdims%i_end
      ! Don't use QW, TL here as these are no longer at time level n
      dqw_nt(i,k) = q_latest(i,k) + qcl_latest(i,k)                      &
                    + qcf_latest(i,k)                                        &
                    - q(i,k) - qcl(i,k) - qcf(i,k)

      ! Heat capacity at latest time level
      cpm = cp_bl + q_latest(i,k)*cpv_cpm_bl                                 &
                  + (qcl_latest(i,k)+qrain_latest(i,k))*cl_cpm_bl          &
                  + (qcf_latest(i,k)+qgraupel_latest(i,k))*ci_cpm_bl
      cpm_dag = cp_bl                                                          &
          + cpv_cpm_bl*(q_latest(i,k)+qcl_latest(i,k)+qcf_latest(i,k))   &
          + cl_cpm_bl*qrain_latest(i,k) + ci_cpm_bl*qgraupel_latest(i,k)

      ! For now store TL_latest in dtl_nt
      dtl_nt(i,k) = t_latest(i,k)                                          &
            - (L_con_0_bl/cpm_dag)*qcl_latest(i,k)                         &
            - (L_sub_0_bl/cpm_dag)*qcf_latest(i,k)                         &
            + ((cpm - cpm_dag)/cpm_dag)*t_latest(i,k)

      ! Heat capacity at old time level
      cpm = cp_bl + q(i,k)*cpv_cpm_bl                                        &
                  + (qcl(i,k)+qrain(i,k))*cl_cpm_bl                        &
                  + (qcf(i,k)+qgraupel(i,k))*ci_cpm_bl
      cpm_dag = cp_bl + cpv_cpm_bl*(q(i,k)+qcl(i,k)+qcf(i,k))            &
                      + cl_cpm_bl*qrain(i,k) + ci_cpm_bl*qgraupel(i,k)

      ! Now subtract original TL so that dtl_nt is the difference in TL
      dtl_nt(i,k) = dtl_nt(i,k)                                            &
            - ( t(i,k)                                                     &
            - (L_con_0_bl/cpm_dag)*qcl(i,k)                                &
            - (L_sub_0_bl/cpm_dag)*qcf(i,k)                                &
            + ((cpm - cpm_dag)/cpm_dag)*t(i,k) )
    end do
  end do
!$OMP end do NOWAIT

  ! Update explicit fluxes using predictor X* value as needed by the
  ! 2nd stage of the scheme. Note that: DTL=TL*-TL, DQW=QW*-QW etc

!$OMP do SCHEDULE(STATIC)
  do k = 2, bl_levels
    do i = tdims%i_start, tdims%i_end
      ftl(i,k) = ftl(i,k) - rhokh(i,k) *                                       &
        ( dtl(i,k) - dtl(i,k-1) ) * rdz_charney_grid(i,k)
      fqw(i,k) = fqw(i,k) - rhokh(i,k) *                                       &
        ( dqw(i,k) - dqw(i,k-1) ) * rdz_charney_grid(i,k)
    end do
  end do
!$OMP end do

else

!$OMP do SCHEDULE(STATIC)
  do k = 1, bl_levels
    do i = tdims%i_start, tdims%i_end
      qw(i,k) = q(i,k) + qcl(i,k) + qcf(i,k)
      ! Calculate heat capacities
      cpm = cp_bl + q(i,k)*cpv_cpm_bl                                        &
                  + (qcl(i,k)+qrain(i,k))*cl_cpm_bl                        &
                  + (qcf(i,k)+qgraupel(i,k))*ci_cpm_bl
      cpm_dag = cp_bl + cpv_cpm_bl*(q(i,k)+qcl(i,k)+qcf(i,k))            &
                      + cl_cpm_bl*qrain(i,k) + ci_cpm_bl*qgraupel(i,k)

      tl(i,k) = t(i,k)                                                     &
                - (L_con_0_bl/cpm_dag)*qcl(i,k)                            &
                - (L_sub_0_bl/cpm_dag)*qcf(i,k)                            &
                + ((cpm - cpm_dag)/cpm_dag)*t(i,k)
      dqw_nt(i,k) = q_latest(i,k) + qcl_latest(i,k)                      &
                      + qcf_latest(i,k) - qw(i,k)

      ! Calculate heat capacities at latest time level
      cpm = cp_bl + q_latest(i,k)*cpv_cpm_bl                                 &
                  + (qcl_latest(i,k)+qrain_latest(i,k))*cl_cpm_bl          &
                  + (qcf_latest(i,k)+qgraupel_latest(i,k))*ci_cpm_bl
      cpm_dag = cp_bl                                                          &
          + cpv_cpm_bl*(q_latest(i,k)+qcl_latest(i,k)+qcf_latest(i,k))   &
          + cl_cpm_bl*qrain_latest(i,k) + ci_cpm_bl*qgraupel_latest(i,k)

      dtl_nt(i,k) = t_latest(i,k)                                          &
                    - (L_con_0_bl/cpm_dag)*qcl_latest(i,k)                 &
                    - (L_sub_0_bl/cpm_dag)*qcf_latest(i,k)                 &
                    + ((cpm - cpm_dag)/cpm_dag)*t_latest(i,k)              &
                    - tl(i,k)
    end do
  end do
!$OMP end do

end if  ! l_correct

!-----------------------------------------------------------------------
!  1.0 Interpolate r_theta_levels to U,V columns
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
! 2.0 For simulations on a sphere we must use spherical geometry for
!     vertical flux-divergences.   Thus, leaving out rho for
!     simplicity, the standard cartesian flux-divergence:
!          dQ(K)/dt = -(FQ(K+1)-FQ(K))/DZ
!     becomes:
!          dQ(K)/dt = -(r_flux(K+1)^2*FQ(K+1)-r_flux(K)^2*FQ(K))
!                      / (r_full(K)^2 * DZ)
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
!  3.0 Calculate matrix elements
!-----------------------------------------------------------------------

!$OMP do SCHEDULE(STATIC)
do i = tdims%i_start, tdims%i_end
  ! Include non-turbulent increments.
  r_sq = r_rho_levels(i,bl_levels)*r_rho_levels(i,bl_levels)
  dqw(i,bl_levels) = ( dtrdz_charney_grid(i,bl_levels) *                       &
                  (r_sq * fqw(i,bl_levels)) +                                  &
                    dqw_nt(i,bl_levels) ) * gamma2(i)
  dtl(i,bl_levels) = ( dtrdz_charney_grid(i,bl_levels) *                       &
                  (r_sq * ftl(i,bl_levels)) + dtl_nt(i,bl_levels)              &
                        ) * gamma2(i)
  ct_ctq(i,bl_levels) = -dtrdz_charney_grid(i,bl_levels) *                     &
          gamma1(i)*(rhokh(i,bl_levels)*r_sq)*                                 &
          rdz_charney_grid(i,bl_levels)
  rbt = one / ( one - ct_ctq(i,bl_levels) )
  dqw(i,bl_levels) = rbt * dqw(i,bl_levels)
  dtl(i,bl_levels) = rbt * dtl(i,bl_levels)
  ct_ctq(i,bl_levels) = rbt * ct_ctq(i,bl_levels)
end do
!$OMP end do

do k = blm1, 2, -1
  !$OMP do SCHEDULE(STATIC)
  do i = tdims%i_start, tdims%i_end
    r_sq = r_rho_levels(i,k)*r_rho_levels(i,k)
    rr_sq = r_rho_levels(i,k+1)*r_rho_levels(i,k+1)
    dqw(i,k) = ( -dtrdz_charney_grid(i,k)*                                     &
          ((rr_sq*fqw(i,k+1))-(r_sq*fqw(i,k)))+dqw_nt(i,k) )                   &
            *gamma2(i)
    dtl(i,k) = ( -dtrdz_charney_grid(i,k)*                                     &
          ((rr_sq*ftl(i,k+1))-(r_sq*ftl(i,k)))+dtl_nt(i,k) )                   &
            *gamma2(i)
    at = -dtrdz_charney_grid(i,k) *                                            &
          gamma1(i)*(rr_sq*rhokh(i,k+1))*                                      &
          rdz_charney_grid(i,k+1)
    ct_ctq(i,k) = -dtrdz_charney_grid(i,k) *                                   &
          gamma1(i)*(r_sq*rhokh(i,k))*rdz_charney_grid(i,k)
    dqw(i,k) = (dqw(i,k) - at*dqw(i,k+1) )
    dtl(i,k) = (dtl(i,k) - at*dtl(i,k+1) )
    temp(i) = ( one - ct_ctq(i,k) -                                            &
          at*( one + ct_ctq(i,k+1) ) )
    !y(i) = 1/x(i)
  end do
  !$OMP end do nowait
  !$OMP do SCHEDULE(STATIC)
  do i = tdims%i_start, tdims%i_end
    temp(i) = ( one / temp(i) )
  end do
  !$OMP end do nowait
  !$OMP do SCHEDULE(STATIC)
  do i = tdims%i_start, tdims%i_end
    dqw(i,k) = temp(i) * dqw(i,k)
    dtl(i,k) = temp(i) * dtl(i,k)
    ct_ctq(i,k) = temp(i) * ct_ctq(i,k)
  end do
  !$OMP end do nowait

end do !blm1,2,-1
!-----------------------------------------------------------------------
!  Bottom model layer QW row of matrix equation.
!-----------------------------------------------------------------------

if ( .not. l_correct ) then

  !-----------------------------------------------------------------------
  ! The following calculations are only done on the 1st stage (predictor).
  ! Their purpose is to compute the surface scalar (T, Q) increments which
  ! are needed by the surface scheme to compute the implicit scalar fluxes.
  ! The same implicit scalar fluxes are used as a boundary condition for
  ! discrete equations of the 2nd stage.
  ! Due to the dependency to the surface scalar fluxes, the 1st stage
  ! downward sweep remains incomplete. It is completed at the
  ! beginning of bdy_impl4, since there the surface scalar fluxes
  ! have been fully updated. This is done by sf_impl2().
  ! NOTE: The standard scheme solver is used for this calculation.
  !       Incorporation of the new scheme for the scalar surface variables
  !       would have been a more preferable choice but currently not
  !       available.
  !-----------------------------------------------------------------------

!$OMP do SCHEDULE(STATIC)
  do i = tdims%i_start, tdims%i_end
    ! Include non-turbulent increments.
    r_sq = r_rho_levels(i,bl_levels)*r_rho_levels(i,bl_levels)
    dqw1(i,bl_levels) = dtrdz_charney_grid(i,bl_levels)*                       &
                      (r_sq*fqw(i,bl_levels)) +                                &
                      dqw_nt(i,bl_levels)
    dtl1(i,bl_levels) = dtrdz_charney_grid(i,bl_levels)*                       &
                      (r_sq*ftl(i,bl_levels)) +                                &
                      dtl_nt(i,bl_levels)
    ctctq1(i,bl_levels) = -dtrdz_charney_grid(i,bl_levels)*                    &
        gamma_in(bl_levels)*r_sq*rhokh(i,bl_levels)*                           &
        rdz_charney_grid(i,bl_levels)
    rbt = one / ( one - ctctq1(i,bl_levels) )
    dqw1(i,bl_levels) = rbt * dqw1(i,bl_levels)
    dtl1(i,bl_levels) = rbt * dtl1(i,bl_levels)
    ctctq1(i,bl_levels) = rbt * ctctq1(i,bl_levels)
  end do
!$OMP end do

  do k = blm1, 2, -1
    !$OMP do SCHEDULE(STATIC)
    do i = tdims%i_start, tdims%i_end
      r_sq = r_rho_levels(i,k)*r_rho_levels(i,k)
      rr_sq = r_rho_levels(i,k+1)*r_rho_levels(i,k+1)
      dqw1(i,k) = -dtrdz_charney_grid(i,k) *                                   &
        ((rr_sq*fqw(i,k+1)) - (r_sq*fqw(i,k))) + dqw_nt(i,k)
      dtl1(i,k) = -dtrdz_charney_grid(i,k) *                                   &
        ((rr_sq*ftl(i,k+1)) - (r_sq*ftl(i,k))) + dtl_nt(i,k)
      at = -dtrdz_charney_grid(i,k) *                                          &
        gamma_in(k+1)*(rr_sq*rhokh(i,k+1))*rdz_charney_grid(i,k+1)
      ctctq1(i,k) = -dtrdz_charney_grid(i,k) *                                 &
        gamma_in(k)*(r_sq*rhokh(i,k))*rdz_charney_grid(i,k)
      ! pack
      dqw1(i,k) =  (dqw1(i,k) - at*dqw1(i,k+1) )
      dtl1(i,k) =  (dtl1(i,k) - at*dtl1(i,k+1) )
      !y(i) = 1/x(i)
      temp(i) = ( one - ctctq1(i,k) -                                          &
            at*( one + ctctq1(i,k+1) ) )
    end do
    !$OMP end do nowait
    !$OMP do SCHEDULE(STATIC)
    do i = tdims%i_start, tdims%i_end
      temp(i) = ( one / temp(i) )
    end do
    !$OMP end do nowait
    !$OMP do SCHEDULE(STATIC)
    do i = tdims%i_start, tdims%i_end
      dqw1(i,k) = temp(i) * dqw1(i,k)
      dtl1(i,k) = temp(i) * dtl1(i,k)
      ctctq1(i,k) = temp(i) * ctctq1(i,k)
    end do
    !$OMP end do nowait
  end do !blm1,2,-1

!$OMP do SCHEDULE(STATIC)
  do i = tdims%i_start, tdims%i_end
    r_sq = r_rho_levels(i,2)*r_rho_levels(i,2)
    dqw1(i,1) = -dtrdz_charney_grid(i,1) * (r_sq*fqw(i,2)) +                   &
                  dqw_nt(i,1)
    dtl1(i,1) = -dtrdz_charney_grid(i,1) * (r_sq*ftl(i,2)) +                   &
                  dtl_nt(i,1)
    at = -dtrdz_charney_grid(i,1) *                                            &
                gamma_in(2)*(r_sq*rhokh(i,2))*rdz_charney_grid(i,2)
    rbt = one / ( one - at*( one + ctctq1(i,2) ) )
    dqw1(i,1) = rbt * (dqw1(i,1) - at*dqw1(i,2) )
    dtl1(i,1) = rbt * (dtl1(i,1) - at*dtl1(i,2) )

    ! Now set CT_CTQ(1) to be r^2 * BETA
    r_sq = r_theta_levels(i,0)*r_theta_levels(i,0)
    ctctq1(i,1) = - (r_sq * dtrdz_charney_grid(i,1)) * rbt
  end do
!$OMP end do

  !-----------------------------------------------------------------------
  !! Calculate the coefficients for calculation of implicit heat and
  !! moisture fluxes, i.e. Upward sweep of matrix (to k_blend)
  !! NOTE: Gives coeffs for coupling to the bottom model level
  !! when k_blend = 1 (i.e. when blend_height_opt switch set to blend_level1)
  !-----------------------------------------------------------------------

!$OMP do SCHEDULE(STATIC)
  do i = tdims%i_start,tdims%i_end

    dtl1_1(i) = dtl1(i,k_blend_tq(i))
    dqw1_1(i) = dqw1(i,k_blend_tq(i))
    ct_prod(i) = ctctq1(i,k_blend_tq(i))

    do k = k_blend_tq(i)-1, 1, -1

      dtl1_1(i) = dtl1_1(i) + ( (-1) ** (k_blend_tq(i)+k) ) *                  &
                    dtl1(i,k) * ct_prod(i)

      dqw1_1(i) = dqw1_1(i) + ( (-1) ** (k_blend_tq(i)+k) ) *                  &
                    dqw1(i,k) * ct_prod(i)

      ct_prod(i) = ct_prod(i) * ctctq1(i,k)

    end do

    ctctq1_1(i) = ( (-1) ** ( k_blend_tq(i) + 1 ) ) *                          &
                    ct_prod(i)
  end do
!$OMP end do

else
  !-----------------------------------------------------------------------
  ! The following calculations complete the downward sweep for  the surface
  ! scalar variables. They apply on the 2nd stage of the scheme.
  ! The equivalent calculations for the 1st stage are done at the
  ! beginning of bdy_impl4, since at this stage (bdy_impl3) the surface
  ! scalar fluxes are not fully updated. This will be done by sf_impl2().
  !-----------------------------------------------------------------------

!$OMP do SCHEDULE(STATIC)
  do i = tdims%i_start, tdims%i_end
    r_sq = r_rho_levels(i,1)*r_rho_levels(i,1)
    rr_sq = r_rho_levels(i,2)*r_rho_levels(i,2)
    dqw(i,1) = gamma2(i) * ( -dtrdz_charney_grid(i,1) *                        &
        ((rr_sq*fqw(i,2)) - (r_sq*fqw(i,1))) + dqw_nt(i,1) )
    dtl(i,1) = gamma2(i) * ( -dtrdz_charney_grid(i,1) *                        &
        ((rr_sq*ftl(i,2)) - (r_sq*ftl(i,1))) + dtl_nt(i,1) )
    at = -dtrdz_charney_grid(i,1) *                                            &
          gamma1(i)*(rr_sq*rhokh(i,2))*rdz_charney_grid(i,2)
    rbt = one / ( one - at*( one + ct_ctq(i,2) ) )
    dqw(i,1) = rbt * (dqw(i,1) - at*dqw(i,2) )
    dtl(i,1) = rbt * (dtl(i,1) - at*dtl(i,2) )

    ! Now set CT_CTQ(1) to be r^2 * BETA
    r_sq = r_theta_levels(i,0)*r_theta_levels(i,0)
    ct_ctq(i,1) = - (r_sq * dtrdz_charney_grid(i,1)) * rbt
  end do
!$OMP end do

end if
!-----------------------------------------------------------------------
! 4.0 Return fluxes back to their true value by dividing by r*r
!-----------------------------------------------------------------------

!$OMP end PARALLEL

if (lhook) call dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)
return
end subroutine bdy_impl3
end module bdy_impl3_mod
