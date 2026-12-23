# CubicCrysFramePolarDerivative

!syntax description /Kernels/CubicCrysFramePolarDerivative

## Overview

Assembles the variation of the free energy with respect to the polarization component $P_i$ (`component`). The terms come from lab-frame derivatives declared by materials:

\begin{equation}
  \mathcal{R}_{P_i} = \left(\psi, \frac{\partial f_\mathrm{bulk}}{\partial P_i}\right)
  + \left(\nabla\psi, \frac{\partial f_\mathrm{grad}}{\partial (\nabla P_i)}\right)
  - \left(\psi, \sigma_{kl}\, \frac{\partial\varepsilon^0_{kl}}{\partial P_i}\right).
\end{equation}

Each term is on when its property name is given:

| Parameter | Term | Material properties read |
| - | - | - |
| `bulk_energy` | local energy $f_\mathrm{bulk}(\mathbf{P})$ | `<name>_dP`, `<name>_d2P` |
| `gradient_energy` | gradient energy $f_\mathrm{grad}(\nabla\mathbf{P})$ | `<name>_dgradP`, `<name>_d2gradP` |
| `eigenstrain_name` | elastic energy through the eigenstrain $\boldsymbol{\varepsilon}^0(\mathbf{P})$ | `stress`, `elasticity_tensor`, eigenstrain derivatives |

[ComputeCubicCrysFramePolarEnergy](ComputeCubicCrysFramePolarEnergy.md) provides the first two, and [ComputeCubicCrysFrameElectrostrictiveEigenstrain](ComputeCubicCrysFrameElectrostrictiveEigenstrain.md) provides the eigenstrain.

The Jacobian is exact:

- It covers the $\mathbf{P} \leftarrow \mathbf{P}$ block.
- When `displacements` are given together with `eigenstrain_name` (directly or through `GlobalParams`), it also covers the $\mathbf{P} \leftarrow \mathbf{u}$ block of the eigenstrain term. Without `eigenstrain_name` the displacements are ignored, so house-style inputs that set them in `GlobalParams` can use bulk-only or gradient-only blocks.
- It has no block for a scalar global strain; see [Current limits](theory/intro_polycrystal.md#current-limits).

## Example Input File Syntax

!listing test/tests/polycrystal/bicrystal.i block=Kernels/energy_x

!syntax parameters /Kernels/CubicCrysFramePolarDerivative

!syntax inputs /Kernels/CubicCrysFramePolarDerivative

!syntax children /Kernels/CubicCrysFramePolarDerivative
