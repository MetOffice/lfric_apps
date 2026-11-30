.. -----------------------------------------------------------------------------
    (c) Crown copyright Met Office. All rights reserved.
    The file LICENCE, distributed with this code, contains details of the terms
    under which the code may be used.
    Some of the content of this file has been produced with the assistance of
    Met Office GitHub Copilot Enterprise.
   -----------------------------------------------------------------------------

.. _science_guide_linear_solver_chebyshev_solver:

Chebyshev Solver
================

Overview
--------

The Chebyshev method is a Chebyshev semi-iteration for solving
:math:`M\mathbf{x}=\mathbf{b}` when bounds on the eigenvalues of the
(preconditioned) matrix are known. It can be used for mass matrix solves or
for the mixed solver as an alternative to block GCR.

Unlike Krylov methods such as GCR, the Chebyshev method does not calculate
any inner products, and so needs no global reductions. Its cost per iteration
is one application of the operator and one of the preconditioner, and it needs
the eigenvalue bounds to be supplied.

Algorithm
---------

Let :math:`D^{-1}` be the preconditioner, and let :math:`\lambda_{min}` and
:math:`\lambda_{max}` be bounds on the smallest and largest eigenvalues of
:math:`D^{-1}M`. Define

.. math::

   a_1 = \frac{2}{\lambda_{max}-\lambda_{min}}, \qquad
   a_2 = \frac{\lambda_{max}+\lambda_{min}}{\lambda_{max}-\lambda_{min}}.

The solver starts from :math:`\mathbf{x}^{(0)}=\mathbf{x}^{(-1)}=0` and
:math:`w_0=1`. For each iteration :math:`n=1,2,\dots`:

1. Calculate the residual
   :math:`\mathbf{r}=\mathbf{b}-M\mathbf{x}^{(n-1)}`. On the first iteration
   :math:`\mathbf{x}^{(0)}=0`, so :math:`\mathbf{r}=\mathbf{b}` and the
   operator is not applied.
2. Precondition the residual, :math:`\mathbf{z}=D^{-1}\mathbf{r}`.
3. Update the weight and the solution:

   .. math::
      :label: eq:linear_solver_chebyshev

      w_n = \frac{1}{1 - w_{n-1}/(4a_2^2)}, \qquad
      \mathbf{x}^{(n)} = w_n\left(\mathbf{x}^{(n-1)}
        + \frac{a_1}{a_2}\mathbf{z}\right)
        + (1-w_n)\,\mathbf{x}^{(n-2)}.

Each iteration thus uses the previous two iterates in a three-term
recurrence. The iterates are written so that the residual polynomial is a
scaled Chebyshev polynomial in :math:`D^{-1}M`, which is small across
the interval :math:`[\lambda_{min},\lambda_{max}]`.

Eigenvalue bounds
-----------------

The bounds are not computed during the run. For mass matrix solves, they are
fixed values for each function space, which have been calculated offline
from the mass matrices on low-resolution meshes. They are almost independent of
the resolution, as they are close to those of the element matrices:

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Space
     - :math:`\lambda_{min}`
     - :math:`\lambda_{max}`
   * - :math:`\mathbb{W}_0`
     - 0.124
     - 3.377
   * - :math:`\mathbb{W}_1`
     - 0.249
     - 3.226
   * - :math:`\mathbb{W}_2` and :math:`\mathbb{W}_{2h}`
     - 0.498
     - 2.151
   * - :math:`\mathbb{W}_{2v}`
     - 0.500
     - 1.500
   * - :math:`\mathbb{W}_\theta`
     - 0.499
     - 1.501

There are no bounds for the other spaces, and the solver stops with an error
if the method is used on one of them.

The method is only valid if the bounds apply to the matrix as it is
preconditioned. The preconditioner of the mass matrix solver is either none
or the diagonal (lumped) matrix. These values are for mass matrices and are
not bounds for the mixed operator; determining appropriate bounds for the
mixed operator is an open question.

Stopping
--------

The method does a maximum number of iterations. If convergence is monitored,
after each iteration the true residual :math:`M\mathbf{x}-\mathbf{b}` is
calculated, which costs an extra application of the operator, and the method
stops early if the residual is below the tolerance. The tests are as for
block GCR (:ref:`science_guide_linear_solver_block_gcr`), except that the
initial norm is :math:`\max(1,\|\mathbf{b}\|)`, with the relative tolerance
:math:`\epsilon_r` or the absolute tolerance :math:`\epsilon_a`. If it does
not converge, the method fails with an error or continues, depending on
the settings.

If convergence is not monitored, the method always does the maximum number of
iterations, with no extra operator applications. A fixed number of iterations
makes the solve a fixed linear operator on :math:`\mathbf{b}`.

.. _science_guide_linear_solver_chebyshev_mixed:

Use for the mixed solver
------------------------

The solver is written for a general operator and field vector, so can be
applied to the mixed system for :math:`(\mathbf{u}_H',\Pi',\mathbf{u}_V')`
with the Schur complement preconditioner of
:ref:`science_guide_linear_solver_iterative_solvers` as :math:`D^{-1}`.
Compared to block GCR:

* there are no inner products, and so no global reductions, in the iteration,
  apart from the optional convergence test. Block GCR needs 30 inner products
  and between 16 and 24 norms per cycle of 4 steps
  (:ref:`science_guide_linear_solver_solve_summary`).
* each iteration applies the operator and the preconditioner once, as for a
  step of block GCR, but there is no orthogonalisation, and only
  three vectors are stored besides the right-hand side.
* the initial guess is zero, not the preconditioner applied to the
  right-hand side.
* the iteration is a fixed polynomial in the preconditioned operator if the
  convergence is not monitored, so it does not adapt to the residual.
* it needs bounds :math:`\lambda_{min}` and :math:`\lambda_{max}` on the
  eigenvalues of the preconditioned mixed operator.

Standard configuration of the mass matrix solver
------------------------------------------------

The mass matrix solver in the standard configuration uses:

* the Chebyshev method;
* the diagonal preconditioner;
* a maximum of 7 iterations;
* a relative tolerance of :math:`10^{-6}`;
* no monitoring of convergence, so exactly 7 iterations are always done.

Seven iterations need 6 applications of the operator (the first iteration
does not need one) and 7 of the preconditioner.
