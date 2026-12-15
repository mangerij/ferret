# AFMHomogeneousAsymSpinCurrentSurface

!syntax description /BCs/AFMHomogeneousAsymSpinCurrentSurface

## Overview

[AFMHomogeneousAsymSpinCurrent](source/kernels/AFMHomogeneousAsymSpinCurrent.md) uses the Lifshitz density
$f_\mathrm{L} = -\beta\, \hat{\mathbf{P}} \cdot [\mathbf{L} \times (\nabla \times \mathbf{L})]$. Adding the surface density

\begin{equation}
  s = \frac{\beta}{2} \left[ \left(\hat{\mathbf{P}} \cdot \mathbf{n}\right) |\mathbf{L}|^2
  - \left(\hat{\mathbf{P}} \cdot \mathbf{L}\right) \left(\mathbf{L} \cdot \mathbf{n}\right) \right]
\end{equation}

on every free boundary (outward normal $\mathbf{n}$) turns the total into the textbook invariant
$-\frac{\beta}{2} \hat{\mathbf{P}} \cdot [\mathbf{L} (\nabla \cdot \mathbf{L}) - (\mathbf{L} \cdot \nabla) \mathbf{L}]$
for a uniform polarization. The boundary conjugate of $\mathbf{L}$ is

\begin{equation}
  \mathbf{g} = \frac{\beta}{2} \left[ \hat{\mathbf{P}} \left(\mathbf{L} \cdot \mathbf{n}\right) - \mathbf{n} \left(\hat{\mathbf{P}} \cdot \mathbf{L}\right) \right],
\end{equation}

so sublattice 1 sees the surface field $-\mathbf{g}$ and sublattice 2 sees $+\mathbf{g}$. The boundary residual has the
same LLG form and prefactor as the kernels,

\begin{equation}
  \mathcal{R}_{m_{k\eta}} = \frac{\gamma}{1+\alpha^2} \left\langle \psi_h, \left[\mathbf{m}_\eta \times \mathbf{h}_\eta
  + \alpha\, \mathbf{m}_\eta \times \left(\mathbf{m}_\eta \times \mathbf{h}_\eta\right)\right]_k \right\rangle_{\partial\Omega}.
\end{equation}

In a one-dimensional slab with the twist in the $(\mathbf{q}, \hat{\mathbf{P}})$ plane this is the free-surface
condition $\theta' = q_0$, the analogue of the Rohart-Thiaville condition for interfacial DMI. One object acts on one
component of one sublattice, so six are needed. The object uses automatic differentiation, so its Jacobian is exact.
The matching surface energy is [AFMHomogeneousAsymSpinCurrentSurfaceEnergy](source/postprocessors/AFMHomogeneousAsymSpinCurrentSurfaceEnergy.md).

## Example Input File Syntax

!listing test/tests/cycloid/bfo_cycloid_surface.i block=BCs

!syntax parameters /BCs/AFMHomogeneousAsymSpinCurrentSurface

!syntax inputs /BCs/AFMHomogeneousAsymSpinCurrentSurface

!syntax children /BCs/AFMHomogeneousAsymSpinCurrentSurface
