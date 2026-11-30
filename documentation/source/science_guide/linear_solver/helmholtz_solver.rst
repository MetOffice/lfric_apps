.. -----------------------------------------------------------------------------
    (c) Crown copyright Met Office. All rights reserved.
    The file LICENCE, distributed with this code, contains details of the terms
    under which the code may be used.
    Some of the content of this file has been produced with the assistance of
    Met Office GitHub Copilot Enterprise.
   -----------------------------------------------------------------------------

.. _science_guide_linear_solver_helmholtz_solver:

Helmholtz Solver
================

Overview
--------

The preconditioner of the mixed solver
(:ref:`science_guide_linear_solver_iterative_solvers`) requires the solution of
the Helmholtz equation :eq:`eq:linear_solver_helmholtz_full` for
:math:`\Pi'`, which is derived in
:ref:`science_guide_linear_solver_solver_formulation`. It is solved
approximately by a Helmholtz solver, which is a preconditioned iterative
method. Moisture enters the Helmholtz operator through :math:`G^\theta` and
:math:`P_{2\theta}^{\Pi^*}`, which contain the moisture factor :math:`f^*`.

Iterative method
----------------

The Helmholtz solver can use any of the Krylov methods of the mixed solver
(BiCGStab, conjugate gradient, GCR, GMRES or FGMRES; see
:ref:`science_guide_linear_solver_iterative_solvers`), except for block GCR.
It can also use Jacobi iteration, or just apply the preconditioner once without
iterating. The stopping criteria are as for the mixed solver.

The Helmholtz matrix can optionally be normalised by its approximate
diagonal. This is only done when the tridiagonal preconditioner is used. With
the multigrid preconditioner the normalisation factor is set to one.

Preconditioners
---------------

The Helmholtz solver is preconditioned by one of the following.

None
   The identity.

Diagonal
   The inverse of the :math:`\mathbb{W}_3` mass matrix.

Tridiagonal
   The inverse of the vertical part of the Helmholtz operator, which is
   tridiagonal in each column. The vertical part of the operator, scaled by
   the inverse pressure mass matrix, is

   .. math::
      :label: eq:linear_solver_helmholtz_vertical

      H_z = 1 + M_3^{-1}\left(\omega_c^2 \Delta_h
            + \frac{\omega_c^2}{1+\omega_N^2}
              D_z M_{u,z}^{-1} D_z^T\right),

   where :math:`\Delta_h = \mathrm{diag}(D_h M_{u,h}^{-1} D_h^T)`. The
   subscripts :math:`h` and :math:`z` denote the horizontal and vertical
   parts of the divergence :math:`D`, and :math:`M_{u,h}^{-1}` and
   :math:`M_{u,z}^{-1}` are the lumped inverse :math:`\mathbb{W}_2` mass
   matrices. The quantities :math:`\omega_c` and :math:`\omega_N` are
   non-dimensional frequencies which are not defined here.

Multigrid
   A geometric multigrid V-cycle, described below.

Multigrid
---------

The multigrid preconditioner, which follows [Maynard2020]_, uses a hierarchy
of meshes, each coarser than the last. In one application, starting from the finest level :math:`\ell=1`:

1. *Pre-smooth*: apply a number of smoothing iterations to the solution on
   level :math:`\ell`.
2. Compute the residual :math:`r^{(\ell)}` on level :math:`\ell` and
   restrict it to the next coarser level,
   :math:`b^{(\ell+1)} = R\,r^{(\ell)}`.
3. Recursively apply the V-cycle on level :math:`\ell+1`.
4. Prolong the solution of the coarser level and add it to the solution on
   level :math:`\ell`.
5. *Post-smooth*: apply a number of smoothing iterations on level
   :math:`\ell`.

Each smoothing iteration is a Jacobi iteration preconditioned with the
tridiagonal preconditioner :math:`H_z^{-1}` of that level:

.. math::

   u^{(\ell)} \leftarrow u^{(\ell)}
   + \omega H_z^{-1}\left(b^{(\ell)} - H u^{(\ell)}\right),

where :math:`\omega` is a relaxation parameter. On the coarsest level the
solution is obtained by applying a separate number of smoothing iterations.
The Helmholtz operator :math:`H` and the tridiagonal preconditioner are
coarsened onto each level of the hierarchy. The moisture factor :math:`f^*` is
restricted to the coarser meshes together with the other reference fields.
In a limited-area configuration, masked restriction and prolongation are used.

The multigrid preconditioner can only be used if the multigrid formulation
is selected.

Standard configuration
----------------------

In the standard configuration (see
:ref:`science_guide_linear_solver_standard_configuration`):

* the Helmholtz solver only applies its preconditioner once, i.e. the
  Helmholtz equation is approximated by a single multigrid V-cycle;
* the multigrid hierarchy has three or four levels
* two smoothing iterations before and two after the coarse-grid correction
  on each level, with relaxation parameter 0.8;
* four smoothing iterations on the coarsest level;
* the coarse-grid operators and tridiagonal preconditioners are built from
  the Helmholtz operator on each level, which is stored as a stencil of
  coefficients (see :ref:`science_guide_linear_solver_data_structures`).
