# TangentPlaneImplicitEuler

!syntax description /Executioner/TimeIntegrator/TangentPlaneImplicitEuler

## Overview

A time step of the Landau-Lifshitz-Gilbert (LLG) equation that keeps $|\mathbf{m}| = 1$ at every node without a
projection. The usual approach (an implicit Euler, BDF2 or Newmark step followed by a nodal renormalization) moves
$\mathbf{m}$ along a chord and then shortens it back onto the unit sphere every step. That removes energy, and the
loss adds up to an error of first order in $\Delta t$ in precession amplitudes and damping rates.

This integrator uses the implicit midpoint rule (d'Aquino et al., J. Comput. Phys. 209, 730 (2005)). The nonlinear
unknown is the midpoint

\begin{equation}
\mathbf{w} = \tfrac{1}{2}\left(\mathbf{m}^{n+1} + \mathbf{m}^{n}\right),
\end{equation}

and every LLG kernel evaluates its torque $\boldsymbol{\tau}$ at $\mathbf{w}$. For the `magnetization` variables the
integrator supplies $\dot{\mathbf{u}} = 2(\mathbf{w} - \mathbf{m}^n)/\Delta t$ and $\partial\dot{\mathbf{u}}/\partial
\mathbf{u} = 2/\Delta t$. The time term is [TangentPlaneMassLLG](TangentPlaneMassLLG.md): consistent mass in the tangent
plane of the nodal $\mathbf{w}_i$, lumped mass $L_i = \int\psi_i\,dV$ along it. After assembly the integrator removes
the component of the nodal torque residual along $\mathbf{n}_i = \mathbf{w}_i/|\mathbf{w}_i|$. The radial residual
equation at node $i$ is then exactly

\begin{equation}
\left(\mathbf{w}_i - \mathbf{m}^n_i\right)\cdot\mathbf{w}_i = 0
\quad\Longleftrightarrow\quad
|2\mathbf{w}_i - \mathbf{m}^n_i| = |\mathbf{m}^n_i|,
\end{equation}

so $\mathbf{m}^{n+1} = 2\mathbf{w} - \mathbf{m}^n$ has unit length when Newton converges. The two tangential equations
per node are the Galerkin LLG equations with the consistent mass matrix.

Each ingredient is needed:

- With a consistent-mass time term in all three directions, the radial equation couples neighboring nodes and the norm
  drifts (0.94 to 1.08 within 20 steps on the regression test).
- Without the torque projection, the radial part of the weak-form exchange residual changes the norm.
- A fully lumped time term (`MassLumpedTimeDerivative`, also accepted) preserves the norm but changes the dynamics of
  poorly resolved structures. On the muMAG SP5 vortex it delays the gyration by about 3 %.

Constrained (hanging-node) dofs are left alone. Their values are averages of their parents and keep a slightly short
norm.

The Jacobian of the torque projection is not assembled: the radial rows of the torque Jacobian are kept although the
corresponding residual part is removed. Newton therefore converges more slowly. On the muMAG SP5 vortex at 5 ps steps
it needs 5 instead of 3 iterations. The Jacobian of TangentPlaneMassLLG is exact.

## Input requirements

- `magnetization`: the three first-order nodal nonlinear variables holding $\mathbf{w}$, each with a
  `TangentPlaneMassLLG` kernel. Point the LLG kernels' `mag_x`, `mag_y` and `mag_z` at them.
- `magnetization_old`: three auxiliary variables holding $\mathbf{m}^n$, frozen during the solve (a `CopyValueAux` of
  the end-of-step magnetization executed on `timestep_begin`).
- The end-of-step magnetization $\mathbf{m}^{n+1} = 2\mathbf{w} - \mathbf{m}^n$ is an auxiliary update executed on
  `timestep_end` (a `ParsedAux`). A normalization can be kept there as a safety net, but it removes nothing beyond the
  solver tolerance.
- Keep $|\mathbf{w}| < 1$: it equals $\cos(\theta/2)$ for a rotation by $\theta$ per step. Never renormalize
  $\mathbf{w}$.
- Optional `torque_tag`: by default the whole non-time residual of the `magnetization` variables is projected (the
  time term is a TimeKernel and is not affected). To project only some kernels, put them in an extra vector tag and
  give its name here.

Variables without a time term, such as the magnetostatic potential, are unaffected.

## Example Input File Syntax

!listing test/tests/magnets/tangent_plane_llg.i block=Kernels Executioner

!syntax parameters /Executioner/TimeIntegrator/TangentPlaneImplicitEuler

!syntax inputs /Executioner/TimeIntegrator/TangentPlaneImplicitEuler

!syntax children /Executioner/TimeIntegrator/TangentPlaneImplicitEuler
