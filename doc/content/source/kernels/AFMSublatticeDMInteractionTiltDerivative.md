# AFMSublatticeDMInteractionTiltDerivative

!syntax description /Kernels/AFMSublatticeDMInteractionTiltDerivative

## Overview

Back-action of the sublattice Dzyaloshinskii-Moriya interaction on the antiphase tilt $\mathbf{A}$. For

\begin{equation}
  f_\mathrm{DM} = -8 D_0\, \mathbf{A} \cdot \left(\mathbf{m}_1 \times \mathbf{m}_2\right),
\end{equation}

the energy whose magnetic forces [AFMSublatticeDMInteraction](source/kernels/AFMSublatticeDMInteraction.md) applies
(and that [AFMSublatticeDMIEnergy](source/postprocessors/AFMSublatticeDMIEnergy.md) integrates), the kernel adds
$\left(\psi_h, \partial f_\mathrm{DM}/\partial A_k\right) = -8 D_0 \left(\psi_h, (\mathbf{m}_1 \times \mathbf{m}_2)_k\right)$
to the time-dependent Landau-Ginzburg equation of $\mathbf{A}$, with the same sign convention as the bulk tilt kernels.
The residual does not depend on $\mathbf{A}$, so the on-diagonal Jacobian is zero; the off-diagonal Jacobians with
respect to both sublattices are exact. $D_0$ must be in the same energy units as the lattice coefficients
(MJ/m$^3$ in the BFO inputs).

## Example Input File Syntax

!listing test/tests/bfo/bfo_cycloid_lattice.i block=Kernels

!syntax parameters /Kernels/AFMSublatticeDMInteractionTiltDerivative

!syntax inputs /Kernels/AFMSublatticeDMInteractionTiltDerivative

!syntax children /Kernels/AFMSublatticeDMInteractionTiltDerivative
