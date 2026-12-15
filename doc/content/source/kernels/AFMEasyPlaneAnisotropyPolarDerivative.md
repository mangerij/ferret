# AFMEasyPlaneAnisotropyPolarDerivative

!syntax description /Kernels/AFMEasyPlaneAnisotropyPolarDerivative

## Overview

Magnetic back-action of the easy-plane anisotropy on the polarization. For

\begin{equation}
  f_\mathrm{ep} = -K_1 \sum_{\eta = 1,2} \left(\mathbf{m}_\eta \cdot \hat{\mathbf{P}}\right)^2,
  \qquad \hat{\mathbf{P}} = \mathbf{P}/|\mathbf{P}|,
\end{equation}

the kernel adds $\left(\psi_h, \partial f_\mathrm{ep}/\partial P_k\right)$ to the time-dependent Landau-Ginzburg equation of
$\mathbf{P}$, with the same sign convention as [BulkEnergyDerivativeEighth](source/kernels/BulkEnergyDerivativeEighth.md)
([TimeDerivativeScaled](source/kernels/TimeDerivativeScaled.md) supplies the relaxation term). Off-diagonal Jacobians
with respect to both sublattices and the other polarization components are provided. The magnetic side of the same
energy is [AFMEasyPlaneAnisotropy](source/kernels/AFMEasyPlaneAnisotropy.md).

## Example Input File Syntax

!listing test/tests/cycloid/bfo_cycloid_backaction.i block=Kernels

!syntax parameters /Kernels/AFMEasyPlaneAnisotropyPolarDerivative

!syntax inputs /Kernels/AFMEasyPlaneAnisotropyPolarDerivative

!syntax children /Kernels/AFMEasyPlaneAnisotropyPolarDerivative
