# TangentPlaneMassLLG

!syntax description /Kernels/TangentPlaneMassLLG

## Overview

The time term of the norm-preserving midpoint LLG step, used together with the time integrator
[TangentPlaneImplicitEuler](TangentPlaneImplicitEuler.md). The variables are the midpoint magnetization
$\mathbf{w} = (\mathbf{m}^{n+1} + \mathbf{m}^n)/2$, and $\dot{\mathbf{u}}_j = 2(\mathbf{w}_j - \mathbf{m}^n_j)/\Delta t$
at node $j$, with $2/\Delta t$ taken from the integrator. With $\mathbf{n}_i = \mathbf{w}_i/|\mathbf{w}_i|$ and
$\mathsf{P}_i = \mathsf{I} - \mathbf{n}_i\mathbf{n}_i^T$ the residual at node $i$ is

\begin{equation}
\mathbf{r}_i = \mathsf{P}_i \sum_j M_{ij}\,\dot{\mathbf{u}}_j + \mathbf{n}_i\left(\mathbf{n}_i\cdot L_i\dot{\mathbf{u}}_i\right),
\qquad M_{ij} = \int \psi_i\psi_j\,dV,\quad L_i = \sum_j M_{ij}.
\end{equation}

The tangential equations carry the consistent mass matrix. The radial equation is nodal, which is what lets the
integrator make $|\mathbf{m}^{n+1}_i| = 1$ exact. Because $\mathbf{n}_i$ is a nodal quantity, the element contributions
add up to exactly this nodal form. The Jacobian is exact, including the derivative of $\mathbf{n}_i$
(`-snes_test_jacobian`: relative difference 5e-8).

## Example Input File Syntax

!listing test/tests/magnets/tangent_plane_llg.i block=Kernels

!syntax parameters /Kernels/TangentPlaneMassLLG

!syntax inputs /Kernels/TangentPlaneMassLLG

!syntax children /Kernels/TangentPlaneMassLLG
