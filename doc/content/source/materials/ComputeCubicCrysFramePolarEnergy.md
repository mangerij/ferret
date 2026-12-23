# ComputeCubicCrysFramePolarEnergy

!syntax description /Materials/ComputeCubicCrysFramePolarEnergy

## Overview

Computes the free-energy densities of the polarization of a cubic parent phase whose crystal axes are given by the crystal-to-lab rotation $\mathbf{R}$. By default $\mathbf{R}$ is the `crysrot` property of the stock `ComputeElasticityTensorCP`; see [orientations](theory/intro_polycrystal.md#orientations).

The eighth-order Landau energy is always computed:

\begin{equation}
  f_\mathrm{bulk}(\mathbf{P}) = f^c_\mathrm{bulk}(\mathbf{R}^T\mathbf{P}).
\end{equation}

Here $f^c_\mathrm{bulk}$ is the crystal-frame polynomial of [BulkEnergyDerivativeEighth](BulkEnergyDerivativeEighth.md), with the coefficients `alpha1` to `alpha1123` given as material properties. The material stores the energy `bulk_energy` and its lab-frame derivatives `bulk_energy_dP` (a vector) and `bulk_energy_d2P` (a matrix).

Setting `G11`, `G12` and `G44` also turns on the gradient energy:

\begin{equation}
  f_\mathrm{grad} = G_{110} \sum_{(a,b)} \left[ \tfrac{G_{11}}{2} D_{aa}^2 + G_{12} D_{aa} D_{bb} + \tfrac{G_{44}}{2} (D_{ab} + D_{ba})^2 + \tfrac{G_{44}'}{2} (D_{ab} - D_{ba})^2 \right].
\end{equation}

In this expression:

- $D_{ij} = \partial P^c_i/\partial x^c_j$ is the polarization gradient in the crystal frame, $\mathbf{D} = \mathbf{R}^T \nabla\mathbf{P}\, \mathbf{R}$.
- The sum runs over the cyclic pairs $(a,b) = (1,2), (2,3), (3,1)$.
- `G110` defaults to 1 and `G44P` to 0.

The material stores `wall_energy` and its derivatives `wall_energy_dgradP` and `wall_energy_d2gradP`. Its lab-frame tangent comes from the cubic-invariant split, so no rank-four tensor is rotated. With `G110 = 1` and `G44P = 0`, this is the energy of [WallEnergyDerivative](WallEnergyDerivative.md) (Wall1 form).

[CubicCrysFramePolarDerivative](CubicCrysFramePolarDerivative.md) turns these derivatives into the residual and Jacobian. To use more than one such energy, change `bulk_energy_name` and `gradient_energy_name`.

## Example Input File Syntax

!listing test/tests/polycrystal/bicrystal.i block=Materials/polar_energy

!syntax parameters /Materials/ComputeCubicCrysFramePolarEnergy

!syntax inputs /Materials/ComputeCubicCrysFramePolarEnergy

!syntax children /Materials/ComputeCubicCrysFramePolarEnergy
