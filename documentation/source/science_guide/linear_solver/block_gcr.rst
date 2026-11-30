.. -----------------------------------------------------------------------------
    (c) Crown copyright Met Office. All rights reserved.
    The file LICENCE, distributed with this code, contains details of the terms
    under which the code may be used.
    Some of the content of this file has been produced with the assistance of
    Met Office GitHub Copilot Enterprise.
   -----------------------------------------------------------------------------

.. _science_guide_linear_solver_block_gcr:

Block GCR
=========

Overview
--------

The mixed solver in the standard configuration uses a restarted, right
preconditioned generalised conjugate residual (GCR) method, which is referred
to as *block GCR*. This page describes the algorithm. It solves

.. math::

   A\mathbf{x} = \mathbf{b},

where :math:`A` is the mixed operator, :math:`\mathbf{b}` is the right-hand
side and :math:`\mathbf{x}=(\mathbf{u}_H',\Pi',\mathbf{u}_V')` is the vector
of unknowns (see :ref:`science_guide_linear_solver_iterative_solvers`). The
preconditioner :math:`M^{-1}` is the approximate Schur complement
preconditioner.

.. note::

   "Block" refers to how convergence is tested, and not to a block Krylov
   method. The search directions and the inner products are those of an
   ordinary GCR method acting on the whole vector :math:`\mathbf{x}`. The
   convergence of each of the three component fields of :math:`\mathbf{x}`
   is monitored separately (see below).

Algorithm
---------

Let :math:`k` be the dimension of the Krylov subspace (the restart length),
and :math:`(\cdot,\cdot)` be the Euclidean inner product of the degrees of
freedom of all of the fields in the vector. The norm :math:`\|\cdot\|` is the
corresponding norm.

**Initial guess**

Unlike the Helmholtz solver, the mixed solver does not start from a zero
guess. The initial guess is the preconditioner applied to the right-hand side,
and the initial residual is calculated from it:

.. math::

   \mathbf{x}_0 = M^{-1}\mathbf{b}, \qquad
   \mathbf{r}_0 = \mathbf{b} - A\mathbf{x}_0.

**Iteration**

The method proceeds in cycles, each of which has :math:`k` steps. In a cycle,
the steps :math:`i=1,\dots,k` are:

1. Precondition the current residual,
   :math:`\mathbf{p}_i = M^{-1}\mathbf{r}`.
2. Apply the operator, :math:`\mathbf{v}_i = A\mathbf{p}_i`.
3. Make :math:`\mathbf{v}_i` orthogonal to the previous vectors of this cycle,
   applying the same operations to :math:`\mathbf{p}_i`. For
   :math:`j=1,\dots,i-1`:

   .. math::

      \alpha_{ij} = (\mathbf{v}_i, \mathbf{v}_j), \qquad
      \mathbf{v}_i \leftarrow \mathbf{v}_i - \alpha_{ij}\mathbf{v}_j, \qquad
      \mathbf{p}_i \leftarrow \mathbf{p}_i - \alpha_{ij}\mathbf{p}_j.

4. Normalise both vectors by the same factor,

   .. math::

      \mathbf{v}_i \leftarrow \mathbf{v}_i / \|\mathbf{v}_i\|, \qquad
      \mathbf{p}_i \leftarrow \mathbf{p}_i / \|\mathbf{v}_i\|.

5. Update the solution and the residual,

   .. math::

      \beta_i = (\mathbf{r}, \mathbf{v}_i), \qquad
      \mathbf{x} \leftarrow \mathbf{x} + \beta_i\mathbf{p}_i, \qquad
      \mathbf{r} \leftarrow \mathbf{r} - \beta_i\mathbf{v}_i.

6. Test for convergence (see below).

After :math:`k` steps the stored vectors :math:`\mathbf{v}_i` and
:math:`\mathbf{p}_i` are discarded, in effect restarting the method. The
residual :math:`\mathbf{r}` is carried over to the next cycle and is not
recomputed from :math:`\mathbf{b}-A\mathbf{x}`.

Because the vectors :math:`\mathbf{p}_i`, which are products of the
preconditioner, are stored and used to update the solution, the method does
not need the preconditioner to be the same linear operator at every step.

The method requires :math:`2k` field vectors of storage in addition to
:math:`\mathbf{x}`, :math:`\mathbf{b}` and :math:`\mathbf{r}` (and one more
for the operator applied to the initial guess).

Convergence
-----------

The three fields in the solution vector are the horizontal wind
:math:`\mathbf{u}_H'`, the Exner pressure :math:`\Pi'` and the vertical wind
:math:`\mathbf{u}_V'`. Let :math:`\mathbf{b}_n` and :math:`\mathbf{r}_n` be
the :math:`n`-th fields of the right-hand side and residual, and
:math:`\|\cdot\|_n` be the Euclidean norm of the degrees of freedom of a field.
With relative tolerance :math:`\epsilon_r` and absolute tolerance
:math:`\epsilon_a`, field :math:`n` is converged if

.. math::
   :label: eq:linear_solver_block_gcr_convergence

   \frac{\|\mathbf{r}_n\|_n}{\max(\|\mathbf{b}_n\|_n,\ \epsilon_a\epsilon_r)}
   < \epsilon_r
   \quad\text{or}\quad
   \|\mathbf{r}_n\|_n < \epsilon_a.

The solver has converged when all three fields are converged. This is tested
after every step, rather than only after every cycle, so the iteration can
stop part way through a cycle. The fields are tested in reverse order (the
vertical wind, then the pressure, then the horizontal wind), and the test stops
at the first field that has not converged, because the convergence of the
vertical wind is usually the slowest.

The maximum :math:`\max(\cdot,\epsilon_a\epsilon_r)` in the denominator
stops a field with a tiny right-hand side from needing an impractically small
residual.

The method stops when it has converged or after a maximum number of cycles.
If the method does not converge, it either fails with an error, or continues
with the current solution, depending on the settings of the solver.
A solver that is not monitoring convergence does not carry out these tests,
and always performs the maximum number of cycles.

.. note::

   The norm used in the test is the unweighted Euclidean norm of the
   degrees of freedom, and is not scaled by the mass matrix or the number
   of degrees of freedom. As the momentum residual has been
   multiplied by the inverse of the lumped mass matrix (see
   :ref:`science_guide_linear_solver_iterative_solvers`), the
   norms of the fields are not directly comparable.

Standard configuration
----------------------

In the standard configuration (see
:ref:`science_guide_linear_solver_standard_configuration`) the restart length
is :math:`k=4`, the relative tolerance is :math:`\epsilon_r=0.1`, the absolute
tolerance is :math:`\epsilon_a=10^{-3}` and at most 10 cycles are allowed.
There are therefore at most 40 steps of the method. The solver fails with an
error if it has not converged after 10 cycles.

Cost
----

Each step of the method requires one application of the preconditioner
and one application of the operator. The initial guess requires one more of
each. A solve with :math:`s` steps therefore requires :math:`s+1`
applications of each, and the cost is dominated by the preconditioner.
The costs of these applications are listed in
:ref:`science_guide_linear_solver_solve_summary`.

The orthogonalisation of step :math:`i` of a cycle requires :math:`i-1`
inner products and :math:`2(i-1)` vector updates, so the cost of
the vector operations grows linearly with the number of steps in a cycle.
Each inner product and norm is a global sum, so requires a global
reduction for each field in the vector.
