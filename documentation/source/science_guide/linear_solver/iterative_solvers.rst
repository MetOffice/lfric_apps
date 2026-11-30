.. -----------------------------------------------------------------------------
    (c) Crown copyright Met Office. All rights reserved.
    The file LICENCE, distributed with this code, contains details of the terms
    under which the code may be used.
    Some of the content of this file has been produced with the assistance of
    Met Office GitHub Copilot Enterprise.
   -----------------------------------------------------------------------------

.. _science_guide_linear_solver_iterative_solvers:

Iterative Solvers
=================

Overview
--------

The mixed system for :math:`(\mathbf{u}',\Pi')` derived in
:ref:`science_guide_linear_solver_solver_formulation` is solved with a
preconditioned Krylov method. This page describes the method, its
preconditioner, and the settings of the standard configuration
(see :ref:`science_guide_linear_solver_standard_configuration`).
The preconditioner requires the solution of a Helmholtz equation, which is
described in :ref:`science_guide_linear_solver_helmholtz_solver`.

Krylov methods
--------------

The solvers share the same interface. The following methods are available:

* biconjugate gradient stabilised (BiCGStab);
* conjugate gradient;
* generalised conjugate residual (GCR), including a block form
  (see :ref:`science_guide_linear_solver_block_gcr`);
* generalised minimal residual (GMRES) and its flexible variant (FGMRES);
* Jacobi iteration;
* Chebyshev iteration, which is used for mass matrix solves and is being
  explored as an option for the mixed solver
  (see :ref:`science_guide_linear_solver_chebyshev_solver`);
* application of the preconditioner only, without iteration.

For GCR, GMRES and FGMRES the dimension of the Krylov subspace, i.e. the
number of residual vectors stored before the method restarts, can be chosen.
The block form of GCR is only available for the mixed solver.

The iteration stops when either the relative or the absolute tolerance on the
residual is met, or when the maximum number of iterations is reached.
Optionally, the solver can be set to fail if it reaches the maximum number of
iterations without meeting a tolerance.

Scaling
-------

The system is scaled before it is solved:

* the momentum residual is multiplied by the inverse of the lumped
  :math:`\mathbb{W}_2` mass matrix, and the corresponding scaling is included
  in the mixed operator;
* when the potential temperature is eliminated discretely, the lumped
  :math:`\mathbb{W}_\theta` mass matrix is applied inverted (see
  :ref:`science_guide_linear_solver_solver_formulation`).

The solver can be built in a lower precision than the rest of the model.

Preconditioner
--------------

The preconditioner of the mixed solver is either the identity, or an
approximate Schur complement preconditioner (see [Maynard2020]_), which
proceeds in three steps:

1. Form the right-hand side of the Helmholtz equation from the residuals
   of the mixed system, using the lumped operators
   :math:`\widetilde{H}^{-1}` and :math:`\widetilde{M}_\theta^{-1}`
   defined in :ref:`science_guide_linear_solver_solver_formulation`.
2. Approximately solve the Helmholtz equation for :math:`\Pi'`, starting from
   a zero initial guess, using the Helmholtz solver
   (:ref:`science_guide_linear_solver_helmholtz_solver`).
3. Recover :math:`\mathbf{u}'` by back substitution.

Moisture enters the preconditioner through the operators :math:`G^\theta` and
:math:`P_{2\theta}^{\Pi^*}`, which are the same operators as in the mixed
system, and so include the moisture factor :math:`f^*`.

Standard configuration
----------------------

The mixed solver in the standard configuration uses:

* block GCR (:ref:`science_guide_linear_solver_block_gcr`) with a Krylov
  subspace of dimension 4;
* a relative tolerance of 0.1 and an absolute tolerance of
  :math:`10^{-3}`;
* a maximum of 10 iterations, with failure if neither tolerance is reached;
* the approximate Schur complement preconditioner;
* the reference state, and the operators computed from it, refreshed every
  3600 seconds of simulated time.
