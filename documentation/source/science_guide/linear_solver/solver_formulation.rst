.. -----------------------------------------------------------------------------
    (c) Crown copyright Met Office. All rights reserved.
    The file LICENCE, distributed with this code, contains details of the terms
    under which the code may be used.
    Some of the content of this file has been produced with the assistance of
    Met Office GitHub Copilot Enterprise.
   -----------------------------------------------------------------------------

.. _science_guide_linear_solver_solver_formulation:

GungHo Solver Formulation
=========================

Overview
--------

Each inner iteration of the semi-implicit quasi-Newton timestep
(see :ref:`science_guide_timestepping_semi_implicit`) requires the solution of
a linear system for the increments
:math:`(\mathbf{u}', \rho', \theta', \Pi')` of the wind, density, potential
temperature and Exner pressure. This page describes how that system is
discretised and solved. The solution strategy has four stages:

1. The coupled system is discretised with the mixed finite element method.
2. :math:`\rho'` and :math:`\theta'` are eliminated, giving a smaller
   *mixed system* for :math:`\mathbf{u}'` and :math:`\Pi'`.
3. The mixed system is solved with a preconditioned Krylov method
   (:ref:`science_guide_linear_solver_iterative_solvers`). The preconditioner
   approximately eliminates :math:`\mathbf{u}'` to give a
   *Helmholtz equation* for :math:`\Pi'`.
4. The Helmholtz equation is approximately solved
   (:ref:`science_guide_linear_solver_helmholtz_solver`). In the standard
   configuration this is a single multigrid V-cycle.

Once :math:`\Pi'` is known, the other increments are recovered by back
substitution and added to the model state. The formulation of the solver
follows [LSMelvin2019]_, [LSMelvin2024]_ and [Maynard2020]_, which should be
consulted for the original derivation.

Continuous Formulation
----------------------

The linear system is obtained by linearising the residuals about a reference
state. Using primes to denote increments and asterisks to denote reference
fields, the linear problem is:

.. math::
   :label: eq:linear_solver_continuous_u

   \mathbf{u}'
   + \Delta t\,\tau_u
     \left[
       \mu \hat{\mathbf{k}}
       (\hat{\mathbf{k}}\cdot\mathbf{u}')
       + 2\mathbf{\Omega}\times\mathbf{u}'
     \right]
   + \Delta t\,\tau_u\,c_p
     \left[
       f^*\theta' \nabla \Pi^*
       + f^*\theta^* \nabla \Pi'
     \right]
   = -R_u

.. math::
   :label: eq:linear_solver_continuous_rho

   \rho'
   + \Delta t\,\tau_\rho
     \nabla \cdot (\rho^* \mathbf{u}')
   = -R_\rho

.. math::
   :label: eq:linear_solver_continuous_theta

   \theta'
   + \Delta t\,\tau_\theta
     (\mathbf{u}'\cdot\nabla)\theta^*
   = -R_\theta

.. math::
   :label: eq:linear_solver_continuous_eos

   \frac{1-\kappa}{\kappa}
   \frac{\Pi'}{\Pi^*}
   - \frac{\rho'}{\rho^*}
   - \frac{\theta'}{\theta^*}
   = -R_\Pi

where:

* :math:`R_u`, :math:`R_\rho`, :math:`R_\theta` and :math:`R_\Pi` are the
  residuals of the momentum, continuity, thermodynamic and equation of state
  equations.
* :math:`\mu` is the damping-layer coefficient and :math:`\mathbf{\Omega}`
  is the planetary rotation vector.
* :math:`\tau_u`, :math:`\tau_\rho` and :math:`\tau_\theta` are the implicit
  weights for each equation. For the standard scheme,
  :math:`\tau_u=\alpha` (the off-centering parameter) and
  :math:`\tau_\rho=\tau_\theta=1`.
* :math:`c_p` is the specific heat capacity at constant pressure, and
  :math:`\kappa=R/c_p`.
* :math:`f^*` is the moisture factor of the reference state, which converts
  potential temperature into virtual potential temperature
  (see below).

**Moisture**

In the momentum equation the pressure gradient term is written in terms of the
virtual potential temperature :math:`\theta_v`, which accounts for the effect
of moisture on the gas law and for the mass of the moist species:

.. math::
   :label: eq:linear_solver_theta_v

   \theta_v = f\,\theta, \qquad
   f = \frac{1 + m_v/\varepsilon}{1 + \sum_x m_x},

where :math:`m_v` is the mixing ratio of water vapour, :math:`m_x` are the
mixing ratios of all moist species and :math:`\varepsilon` is the ratio of the
gas constants of dry air and water vapour.
Linearising :math:`c_p\theta_v\nabla\Pi` about the reference state, and
holding the moisture factor :math:`f^*` at its reference value, gives the
pressure gradient terms in Equation :eq:`eq:linear_solver_continuous_u`:
the perturbation :math:`\theta_v'=f^*\theta'` and the reference
:math:`\theta_v^*=f^*\theta^*`.

The mixing ratios are not unknowns of the linear solver. Moisture only enters
the solver through the factor :math:`f^*`, which is a field in the
:math:`\mathbb{W}_\theta` space computed from the reference state. The
density :math:`\rho` in the continuity equation is the dry density.
The inclusion of moisture in the pressure gradient is optional; if it is not
included then :math:`f^*=1` and the solver is a dry solver.
It is included in the standard configuration
(see :ref:`science_guide_linear_solver_standard_configuration`).

The reference state :math:`(\rho^*, \theta^*, \Pi^*, f^*)` is held fixed across
the linear solves between refreshes of the reference state. The operators
described below are recomputed whenever the reference state is updated.

Weak Form
---------

The increments are expanded in finite element spaces, using the
:math:`\mathbb{W}_2` (:math:`\mathbf{u}'`), :math:`\mathbb{W}_3`
(:math:`\rho'` and :math:`\Pi'`) and :math:`\mathbb{W}_\theta`
(:math:`\theta'`) spaces:

.. math::

   \mathbf{u}' = \sum_j u'_j \mathbf{v}_j, \quad
   \rho' = \sum_j \rho'_j \sigma_j, \quad
   \Pi' = \sum_j \Pi'_j \sigma_j, \quad
   \theta' = \sum_j \theta'_j w_j,

with basis functions :math:`\mathbf{v}_j \in \mathbb{W}_2`,
:math:`\sigma_j \in \mathbb{W}_3` and :math:`w_j \in \mathbb{W}_\theta`.
Each equation is multiplied by a test function from the same space as the
corresponding unknown, :math:`\mathbf{v}_i`, :math:`\sigma_i` or
:math:`w_i`, and integrated over the domain :math:`\Omega`. The integral over
the boundaries between cells is denoted :math:`\Gamma`, with :math:`n^+` the
outward-pointing normal.

The pressure gradient term is integrated by parts, and the divergence of the
mass flux and the temperature transport are left in a form that is
convenient for the discrete operators. The weak forms of the four equations
are:

Momentum:

.. math::
   :label: eq:linear_solver_weak_u

   \begin{aligned}
   &\left[
     \int_\Omega \mathbf{v}_i\cdot\mathbf{v}_j\,dV
     + \Delta t\,\tau_u
       \int_\Omega \mu(\mathbf{v}_i\cdot\hat{\mathbf{k}})
       (\hat{\mathbf{k}}\cdot\mathbf{v}_j)\,dV
     + 2\Delta t\,\tau_u
       \int_\Omega \mathbf{v}_i\cdot(\mathbf{\Omega}\times\mathbf{v}_j)\,dV
   \right] u'_j \\
   &\quad + \Delta t\,\tau_u
   \left[
     -\int_\Omega c_p\theta_v^*\,(\nabla\cdot\mathbf{v}_i)\,\sigma_j\,dV
     - \int_\Omega \sigma_j\,\mathbf{v}_i\cdot\nabla(c_p\theta_v^*)\,dV
     + \int_\Gamma \sigma_j\,c_p\theta_v^*\,\mathbf{v}_i\cdot n^+\,dS
   \right] \Pi'_j \\
   &\quad + \Delta t\,\tau_u
   \left[
     -\int_\Omega f^*\,\Pi^*\,(\nabla\cdot\mathbf{v}_i)\,w_j\,dV
     - \int_\Omega w_j\,\mathbf{v}_i\cdot\nabla(f^*\Pi^*)\,dV
     + \int_\Gamma f^*\,\Pi^*\,w_j\,\mathbf{v}_i\cdot n^+\,dS
   \right] \theta'_j
   = -\int_\Omega \mathbf{v}_i\cdot R_u\,dV
   \end{aligned}

Continuity:

.. math::
   :label: eq:linear_solver_weak_rho

   \int_\Omega \sigma_i\sigma_j\,dV\;\rho'_j
   + \Delta t\,\tau_\rho
     \int_\Omega \sigma_i\,\nabla\cdot(\rho^*\mathbf{v}_j)\,dV\;u'_j
   = -\int_\Omega \sigma_i R_\rho\,dV

Thermodynamic:

.. math::
   :label: eq:linear_solver_weak_theta

   \int_\Omega w_i w_j\,dV\;\theta'_j
   + \Delta t\,\tau_\theta
     \left[
       \int_\Gamma \theta^*\,w_i\,\mathbf{v}_j\cdot n^+\,dS
       - \int_\Omega \nabla\cdot(w_i\mathbf{v}_j)\,\theta^*\,dV
     \right] u'_j
   = -\int_\Omega w_i R_\theta\,dV

Equation of state:

.. math::
   :label: eq:linear_solver_weak_eos

   \frac{1-\kappa}{\kappa}
   \int_\Omega \frac{\sigma_i\sigma_j}{\Pi^*}\,dV\;\Pi'_j
   - \int_\Omega \frac{\sigma_i\sigma_j}{\rho^*}\,dV\;\rho'_j
   - \int_\Omega \frac{\sigma_i w_j}{\theta^*}\,dV\;\theta'_j
   = -\int_\Omega \sigma_i R_\Pi\,dV

Repeated indices :math:`j` are summed over.

Operator Definitions
--------------------

Each integral above defines a matrix. The following notation is used for
them. A superscript star, such as :math:`{}^{\rho^*}`, indicates that the
matrix depends on that reference field.

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Operator
     - Description
   * - :math:`M_2^{\mu,C}`
     - :math:`\mathbb{W}_2` mass matrix, plus the damping-layer and Coriolis
       terms of Equation :eq:`eq:linear_solver_weak_u`.
   * - :math:`M_3`
     - :math:`\mathbb{W}_3` mass matrix.
   * - :math:`M_\theta`
     - :math:`\mathbb{W}_\theta` mass matrix.
   * - :math:`D^{\rho^*}`
     - Divergence of the reference mass flux
       :math:`\Delta t\,\tau_\rho\nabla\cdot(\rho^*\mathbf{u}')`, mapping
       :math:`\mathbb{W}_2` to :math:`\mathbb{W}_3`.
   * - :math:`G^\theta`
     - Pressure gradient term acting on :math:`\Pi'`, weighted by
       :math:`\Delta t\,\tau_u c_p\theta_v^*`, mapping :math:`\mathbb{W}_3` to
       :math:`\mathbb{W}_2`. Moisture enters through :math:`\theta_v^*`.
   * - :math:`P_{2\theta}^{\Pi^*}`
     - Pressure gradient term acting on :math:`\theta'`, weighted by
       :math:`\Delta t\,\tau_u c_p f^*\Pi^*`, mapping :math:`\mathbb{W}_\theta`
       to :math:`\mathbb{W}_2`. Moisture enters through :math:`f^*`.
   * - :math:`P_{\theta2}^{\theta^*}`
     - Transport of the reference potential temperature by :math:`\mathbf{u}'`,
       weighted by :math:`\Delta t\,\tau_\theta`, mapping :math:`\mathbb{W}_2`
       to :math:`\mathbb{W}_\theta`.
   * - :math:`M_3^{\Pi^*}`
     - :math:`\mathbb{W}_3` mass matrix weighted by
       :math:`\frac{1-\kappa}{\kappa}\frac{1}{\Pi^*}`.
   * - :math:`M_3^{\rho^*}`
     - :math:`\mathbb{W}_3` mass matrix weighted by :math:`1/\rho^*`.
   * - :math:`P_{3\theta}^{\theta^*}`
     - Mass matrix between :math:`\mathbb{W}_\theta` and :math:`\mathbb{W}_3`,
       weighted by :math:`1/\theta^*`.

Discrete System
---------------

Collecting the operators gives the discrete system

.. math::
   :label: eq:linear_solver_discrete

   \begin{bmatrix}
   M_2^{\mu,C} & 0 & -P_{2\theta}^{\Pi^*} & -G^\theta \\
   D^{\rho^*} & M_3 & 0 & 0 \\
   P_{\theta2}^{\theta^*} & 0 & M_\theta & 0 \\
   0 & -M_3^{\rho^*} & -P_{3\theta}^{\theta^*} & M_3^{\Pi^*}
   \end{bmatrix}
   \begin{bmatrix}
   \mathbf{u}' \\ \rho' \\ \theta' \\ \Pi'
   \end{bmatrix}
   =
   -
   \begin{bmatrix}
   R_u \\ R_\rho \\ R_\theta \\ R_\Pi
   \end{bmatrix}

where the rows correspond to Equations :eq:`eq:linear_solver_weak_u` to
:eq:`eq:linear_solver_weak_eos`. The right-hand side vectors are the weak
forms of the residuals.

Modified System
---------------

Solving Equation :eq:`eq:linear_solver_discrete` directly is expensive, so the
system that is actually solved differs from it in the following ways.
Items 1 to 4 modify the mixed system, and so affect the operator that is
solved. Item 5 only affects the preconditioner.

1. **Lumped potential temperature mass matrix.** When :math:`\theta'` is
   eliminated discretely (see below), the :math:`\mathbb{W}_\theta` mass matrix
   is replaced by a diagonal (lumped) matrix, so that it can be inverted
   trivially:

   .. math::

      M_\theta \rightarrow \widetilde{M}_\theta.

2. **Vertical-only coupling.** Optionally, only the vertical part of the
   coupling between :math:`\mathbf{u}'` and :math:`\theta'` is retained in
   :math:`P_{2\theta}^{\Pi^*}` and :math:`P_{\theta2}^{\theta^*}`. These are
   then denoted :math:`P_{2\theta V}^{\Pi^*}` and
   :math:`P_{\theta2V}^{\theta^*}`.

3. **Lagged orography.** Optionally, the terms of the :math:`\mathbb{W}_2`
   mass matrix that couple the horizontal and vertical wind components, which
   arise from the terrain-following coordinate, are omitted from the matrix
   used in the solve. They are retained in the matrix used to form the
   right-hand side, so they are evaluated at the previous iteration rather
   than at the current one, i.e. they are *lagged*.

4. **Split wind.** Optionally, the wind is split into horizontal and vertical
   components, :math:`\mathbf{u}'\rightarrow(\mathbf{u}_H',\mathbf{u}_V')`,
   which are treated as separate fields by the solver.

5. **Lumped velocity mass matrix in the preconditioner.** In the
   preconditioner (see :ref:`science_guide_linear_solver_iterative_solvers`)
   the :math:`\mathbb{W}_2` operator is replaced by a lumped (diagonal)
   version, :math:`M_2\rightarrow\widetilde{M}_2`.

.. _science_guide_linear_solver_standard_configuration:

Standard configuration
~~~~~~~~~~~~~~~~~~~~~~

The standard configuration is the one used in the operational atmosphere
configuration of LFRic-Apps. It uses:

* lowest-order finite element spaces;
* discrete elimination of :math:`\theta'` (lumped :math:`M_\theta`);
* vertical-only coupling between :math:`\mathbf{u}'` and :math:`\theta'`;
* lagged orography;
* split horizontal and vertical wind;
* moisture included in the pressure gradient terms, through :math:`f^*`;
* implicit weights :math:`\tau_u=\alpha=0.55` and
  :math:`\tau_\rho=\tau_\theta=1`;
* a damping layer and rotation (Coriolis terms);
* a reference state that is refreshed every hour of simulated time;
* two outer and two inner iterations.

The solvers used in the standard configuration are described in
:ref:`science_guide_linear_solver_iterative_solvers` and
:ref:`science_guide_linear_solver_helmholtz_solver`.

Elimination of Density and Potential Temperature
-------------------------------------------------

The density and potential temperature increments are not solved for directly
by the mixed solver. Instead :math:`\rho'` and :math:`\theta'` are eliminated
from Equation :eq:`eq:linear_solver_discrete`, leaving a system for
:math:`\mathbf{u}'` and :math:`\Pi'` only.

The third row of Equation :eq:`eq:linear_solver_discrete` gives, with the
lumped mass matrix,

.. math::
   :label: eq:linear_solver_theta_elim

   \theta' = -\widetilde{M}_\theta^{-1}
             \left(R_\theta + P_{\theta2}^{\theta^*}\mathbf{u}'\right),

and the second row gives

.. math::
   :label: eq:linear_solver_rho_elim

   \rho' = -M_3^{-1}\left(R_\rho + D^{\rho^*}\mathbf{u}'\right).

Substituting these into the first and fourth rows gives the mixed system for
:math:`(\mathbf{u}',\Pi')`:

.. math::
   :label: eq:linear_solver_mixed

   \begin{aligned}
   \left(M_2^{\mu,C}
     + P_{2\theta}^{\Pi^*}\widetilde{M}_\theta^{-1}P_{\theta2}^{\theta^*}
   \right)\mathbf{u}'
   - G^\theta\,\Pi' &= -Q_u, \\
   \left(M_3^{\rho^*}M_3^{-1}D^{\rho^*}
     + P_{3\theta}^{\theta^*}\widetilde{M}_\theta^{-1}P_{\theta2}^{\theta^*}
   \right)\mathbf{u}'
   + M_3^{\Pi^*}\,\Pi' &= -Q_\Pi,
   \end{aligned}

where :math:`Q_u` and :math:`Q_\Pi` are the residuals :math:`R_u` and
:math:`R_\Pi` modified by the contributions from :math:`R_\rho` and
:math:`R_\theta`.

Two variants of this elimination are available.

Discrete elimination
   :math:`\theta'` is eliminated using the algebraic expression above. This is
   the variant given in Equation :eq:`eq:linear_solver_mixed`.

Analytic elimination
   :math:`\theta'` is eliminated in a way that retains the exact (unlumped)
   :math:`\mathbb{W}_\theta` mass matrix, using operators that combine the
   :math:`\mathbb{W}_\theta` mass matrix inverse with
   :math:`P_{2\theta}^{\Pi^*}`, :math:`P_{3\theta}^{\theta^*}` and
   :math:`P_{\theta2}^{\theta^*}`. In this case a
   :math:`\mathbb{W}_\theta` mass matrix solve is needed to form the
   right-hand side and to recover :math:`\theta'`. The detailed form of these
   operators is not documented here yet.

Since the density and potential temperature residuals are only non-zero on the
first inner iteration, the contributions of :math:`R_\rho` and
:math:`R_\theta` to :math:`Q_u` and :math:`Q_\Pi` are only added on the
first inner iteration.

Helmholtz Construction
----------------------

The preconditioner for the mixed system eliminates :math:`\mathbf{u}'` to
obtain an equation for :math:`\Pi'` alone. Define the lumped velocity operator

.. math::
   :label: eq:linear_solver_helmholtz_velocity

   \widetilde{H}
   \equiv
   M_2^{\mu,C}
   +
   P_{2\theta V}^{\Pi^*}
   \widetilde{M}_\theta^{-1}
   P_{\theta2V}^{\theta^*},

so that the first row of Equation :eq:`eq:linear_solver_mixed` becomes

.. math::

   \widetilde{H}\mathbf{u}' - G^\theta \Pi' = -Q_u
   \quad\Rightarrow\quad
   \mathbf{u}' = \widetilde{H}^{-1}\left(G^\theta\Pi' - Q_u\right).

Here :math:`M_2^{\mu,C}` is the :math:`\mathbb{W}_2` operator of the modified
system, and the lumping makes :math:`\widetilde{H}` straightforward to invert.

Define also the operators

.. math::

   A \equiv \widetilde{H}^{-1}G^\theta, \quad
   B \equiv \widetilde{M}_\theta^{-1}P_{\theta2V}^{\theta^*}, \quad
   C \equiv M_3^{-1}D^{\rho^*},

.. math::

   E \equiv -M_3^{-1}M_3^{\rho^*}, \quad
   F \equiv M_3^{-1}M_3^{\Pi^*}, \quad
   K \equiv -M_3^{-1}P_{3\theta}^{\theta^*}.

The fourth row of Equation :eq:`eq:linear_solver_discrete` is multiplied by
:math:`M_3^{-1}` and :math:`\rho'`, :math:`\theta'` and :math:`\mathbf{u}'`
are eliminated in turn. This gives the Helmholtz equation

.. math::
   :label: eq:linear_solver_helmholtz

   \left(F - (EC + KB)A\right)\Pi' = \mathrm{RHS},

where :math:`\mathrm{RHS}` collects the residual terms.

Full Helmholtz Operator
-----------------------

Expanding the operators gives the full Helmholtz operator

.. math::
   :label: eq:linear_solver_helmholtz_full

   H \equiv
   M_3^{-1}M_3^{\Pi^*}
   + M_3^{-1}M_3^{\rho^*}M_3^{-1}D^{\rho^*}\widetilde{H}^{-1}G^\theta
   + M_3^{-1}P_{3\theta}^{\theta^*}\widetilde{M}_\theta^{-1}
     P_{\theta2V}^{\theta^*}\widetilde{H}^{-1}G^\theta,

so that :math:`H\,\Pi' = \mathrm{RHS}`. The inverses of the lumped matrices
:math:`\widetilde{H}` and :math:`\widetilde{M}_\theta` are simple to apply, and
:math:`M_3^{-1}` is a local operation as the :math:`\mathbb{W}_3` space is
discontinuous. The Helmholtz operator can therefore be applied without solving
a global linear system.

Recovery of the Other Increments
--------------------------------

Given the solution of the Helmholtz equation, the other increments are
reconstructed in the order:

1. :math:`\mathbf{u}'` from the velocity equation, using
   :math:`\mathbf{u}' = \widetilde{H}^{-1}(G^\theta\Pi' - Q_u)`.
2. :math:`\theta'` from Equation :eq:`eq:linear_solver_theta_elim`.
3. :math:`\rho'` from Equation :eq:`eq:linear_solver_rho_elim`.

The mixed solver, whose unknowns are only :math:`\mathbf{u}'` and
:math:`\Pi'`, does not provide :math:`\rho'` or :math:`\theta'`. These are
computed from :math:`\mathbf{u}'` after the solver has finished.
The mass flux :math:`\rho^*\mathbf{u}'` is also used to update the dry mass
flux that is later used for transport. The linear solver does not update the
moisture mixing ratios.

Further Reading
---------------

* :ref:`science_guide_linear_solver_iterative_solvers` describes how the mixed
  system is solved.
* :ref:`science_guide_linear_solver_helmholtz_solver` describes how the
  Helmholtz equation is solved.
* :ref:`science_guide_timestepping_semi_implicit` describes the quasi-Newton
  timestepping scheme that this solver is part of.
* The formulation of the solver is described in [LSMelvin2019]_ and
  [LSMelvin2024]_. The Helmholtz construction and the multigrid
  preconditioner follow [Maynard2020]_.
