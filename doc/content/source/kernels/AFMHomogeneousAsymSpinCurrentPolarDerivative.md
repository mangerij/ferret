# AFMHomogeneousAsymSpinCurrentPolarDerivative

!syntax description /Kernels/AFMHomogeneousAsymSpinCurrentPolarDerivative

## Overview

Magnetic back-action of the Lifshitz invariant on the polarization. For the density
$f_\mathrm{L} = -\beta\, \hat{\mathbf{P}} \cdot [\mathbf{L} \times (\nabla \times \mathbf{L})]$ with
$\hat{\mathbf{P}} = \mathbf{P}/|\mathbf{P}|$, this kernel adds

\begin{equation}
  \mathcal{R}_{P_k} = \left(\psi_h, \frac{\partial f_\mathrm{L}}{\partial P_k}\right),
  \qquad \frac{\partial \hat{P}_i}{\partial P_k} = \frac{\delta_{ik} - \hat{P}_i \hat{P}_k}{|\mathbf{P}|},
\end{equation}

to the time-dependent Landau-Ginzburg equation of $\mathbf{P}$, with the same sign convention as
[BulkEnergyDerivativeEighth](source/kernels/BulkEnergyDerivativeEighth.md). Off-diagonal Jacobians with respect to both
sublattices (values and gradients) and the other polarization components are provided. Together with the polarization
block of [AFMHomogeneousAsymSpinCurrent](source/kernels/AFMHomogeneousAsymSpinCurrent.md) it closes the
polarization-magnetization coupling of the electromagnon.

## Example Input File Syntax

!listing test/tests/cycloid/bfo_cycloid_backaction.i block=Kernels

!syntax parameters /Kernels/AFMHomogeneousAsymSpinCurrentPolarDerivative

!syntax inputs /Kernels/AFMHomogeneousAsymSpinCurrentPolarDerivative

!syntax children /Kernels/AFMHomogeneousAsymSpinCurrentPolarDerivative
